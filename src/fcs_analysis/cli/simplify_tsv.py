#!/usr/bin/env python

import argparse
import sys
import csv
from pathlib import Path
from contextlib import redirect_stdout
from functools import partial
from collections import Counter, defaultdict
from operator import itemgetter
from itertools import batched

from dark.aaVars import CODONS, STOP_CODONS
from dark.dna import aaCompatible, compatibleAAs
from dark.utils import pct

from fcs_analysis import (
    ANIMALS,
    COUNTRY_CORRECTIONS,
    MA30_CODON3,
    MA30_NT,
    SARS2_CODON3,
    SARS2_NT,
)


def date_key(d):
    return (0, d) if d is None else (1, d)


def aas_key(d):
    return sum(d[1].values()), d[0]


def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="")

    parser.add_argument(
        "--strict-dates",
        action="store_true",
        help=(
            "Only accept fully-qualified dates. Otherwise, date corrections will be "
            "done. Corrections are either adding the day (e.g. using 2021-06-01 for "
            "2021-06) or using the GISAID submission date as the sampling date when "
            "the former matches what we know of the latter (e.g., if the submission "
            "date is 2021-06-19 and the sampling date is 2021-06 then we would use the "
            "submission date. Or if only the year of the sampling date matches the "
            "submission date, still use the submission date)."
        ),
    )

    parser.add_argument(
        "--assumed-day-of-month",
        default=1,
        type=int,
        help=(
            "The day to add to dates such a 2021-06 that are being corrected due "
            "to the use of --fix-year-month-dates. Values > 28 will be rejected as "
            "unsafe for simplicity."
        ),
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Produce verbose output showing corrections, etc.",
    )

    parser.add_argument(
        "--valine-ids-file",
        required=True,
        type=Path,
        help="The file to write valine sequence ids to.",
    )

    return parser.parse_args()


def main():
    """
    Read the unfiltered TSV (this is the pipeline output, in
    OUT/fcs-unfiltered.tsv.bz2) from standard input and make a simplified
    version containing information for only those sequences that have
    unambiguous nucleotide codes for the middle four AA of the six that
    were extracted in the pipeline.
    """
    args = get_args()
    fix_dates = not args.strict_dates
    assert 0 < args.assumed_day_of_month < 29
    assumed_day_of_month = f"-{args.assumed_day_of_month:02d}"
    verbose = args.verbose

    reader = csv.reader(sys.stdin, delimiter="\t")
    writerow = csv.writer(sys.stdout, delimiter="\t").writerow

    writerow(
        (
            "Species",
            "NT",
            "AA",
            "6-AA-OK",
            "4-AA-OK",
            "1-AA-OK",
            "Date",
            "Country",
            "ID",
        )
    )

    n_records_read = non_human_dated_count = non_human_undated_count = 0
    non_human_valine_count = 0
    ok_1_count = ok_4_count = ok_6_count = not_ok_1_count = valine_count = 0
    all_gap_count = all_n_count = exception_count = 0
    ambiguous_6_count = ambiguous_4_count = ambiguous_1_valine_compatible_count = 0
    valine_ambiguous_6_count = valine_ambiguous_4_count = 0
    unfixable_date_count = date_corrected_count = corrected_country_count = 0
    sequences_written = insertion_count = stop_codon_count = 0

    valine_ambiguous_6_dates = Counter()
    valine_ambiguous_4_dates = Counter()
    ambiguous_1_valine_compatible_dates = Counter()
    valine_compatible_codons = Counter()
    bad_date_years = Counter()
    # compatible_aas will have tuples of AAs that are all consistent with the ambiguous
    # codons that are found in the 3rd codon position.
    compatible_aas = defaultdict(lambda: Counter())

    # non_human_valine_species will be keyed by species. Values will
    # be Counters where the keys are dates.
    non_human_valine_species = defaultdict(lambda: Counter())

    ACGT = set("ACGT")
    VALINE_CODONS = set(CODONS["V"])

    ids_seen = set()
    duplicate_count = 0

    valine_ids_fp = open(args.valine_ids_file, "w")

    # In keeping track of counts below, I do the following:
    #
    # 1) If something is going to cause a record to be filtered out, then I do the
    # accounting on the spot and continue.
    #
    # 2) Otherwise, set a Boolean to indicate something about an aspect of the current
    # record and then, at bottom, once we have decided we're going to write out (i.e.,
    # keep) a record, increment the associated variables. This allows us to detect
    # multiple things that might invalidate a record and account for them all at the end
    # without skipping the record the first time we notice something wrong with it.

    for n_records_read, (status, nt, aa, id_) in enumerate(reader, start=1):
        if id_ in ids_seen:
            duplicate_count += 1
            continue

        ids_seen.add(id_)

        if status == "EXCEPT":
            # The sequence alignment failed.
            exception_count += 1
            continue

        if nt == "------------------":
            # There is no usable information in this subsequence. Ignore it.
            all_gap_count += 1
            continue

        if nt == "NNNNNNNNNNNNNNNNNN":
            # There is no usable information in this subsequence. Ignore it.
            all_n_count += 1
            continue

        if len(aa) != 6:
            assert aa in {"-RLFR*X", "-RMP-SX", "-RLFR*X"}
            insertion_count += 1
            continue

        assert len(nt) == 18

        if any(
            codon in STOP_CODONS
            for codon in ["".join(batch) for batch in batched(nt, 3)]
        ):
            stop_codon_count += 1
            continue

        # The 18 nucleotide field we have corresponds to six AA that, when translatable,
        # will look something like PRRARS. Our downstream processing will be interested
        # in the 'A', the 'RRAR', and the 'PRRARS' sub-sequences. Here we set Booleans
        # to indicate whether those are composed only of unambiguous nucleotide codes.
        #
        # We also make sure there are no gaps in any preceeding nucleotides. Any such
        # gap indicates a deletion of some sort and a naive translation of the
        # nucleotides at the standard locations is likely to result in a frame error.
        # There is only one occurrence of this in the current GISAID data set
        # (downloaded September 28, 2025) when considering the data through March 15,
        # 2020.
        ok_1 = not (set(nt[9:12]) - ACGT) and "-" not in nt[:9]
        ok_4 = not (set(nt[3:15]) - ACGT) and "-" not in nt[:3]
        ok_6 = not (set(nt) - ACGT)

        id_fields = list(map(str.strip, id_.rsplit("|", maxsplit=2)))
        date1, date2 = id_fields[1:]
        date = None
        date_corrected = False
        if date1.count("-") == 2:
            date = date1
        else:
            if verbose:
                print(f"BAD date: {date1}\t{id_}", file=sys.stderr)
            if date2.count("-") == 2 and date2.startswith(date1):
                # The submission date has Y-M-D and at least the same year (and maybe
                # month) as the collection date, so use it.
                date = date2
                date_corrected = True
                if verbose:
                    print(f"  Corrected to: {date}", file=sys.stderr)
            elif fix_dates and date1.count("-") == 1 and len(date1) == 7:
                date = date1 + assumed_day_of_month
                date_corrected = True
                if verbose:
                    print(f"  Corrected to: {date}", file=sys.stderr)
            else:
                # We can remember what happened here without losing accounting accuracy
                # since we already know this record will not be output (it has no date
                # we can use) and those things are given with percentages of the number
                # of records read (not the number written).
                unfixable_date_count += 1
                if date1 in ("2024-1", "2022-7"):
                    # Special case two date1 strings.
                    date1 = date1[:-2]
                bad_date_years[date1] += 1

        # We're interested in the third codon in the 4-AA FCS sequence. I.e., in the 'A'
        # in RRAR or the 'V' in RRVR. That corresponds to the 4th codon in the six-AA
        # sequence, which starts at offset 9.
        codon_3 = nt[9:12]
        has_valine = codon_3 in VALINE_CODONS

        is_valine_compatible = False
        if not ok_1 and "-" not in nt:
            aas = compatibleAAs(codon_3)
            if len(aas) == 1:
                # The ambiguous code is _only_ compatible with one AA, so we're ok
                # (i.e., not actually in an ambiguous situation). Make sure that what we
                # think must be the case is also what the BioPython translate function
                # came up with.
                compatible_aa = aas.pop()
                assert aa[3] == compatible_aa
                has_valine = compatible_aa == "V"
                ok_1 = True
            else:
                # We can account for what happened here, since ok_1 is False (and will
                # not change beyond this point), so we are therefore not going to be
                # writing out this record.
                if "V" in aas:
                    valine_compatible_codons[codon_3] += 1
                    ambiguous_1_valine_compatible_dates[date] += 1
                    ambiguous_1_valine_compatible_count += 1
                    compatible_aas["".join(sorted(aas))][codon_3] += 1
                    is_valine_compatible = True

        if not ok_6:
            # Sanity check on earlier processing.
            assert status != "GOOD"
            if date and ok_1:
                # This record will be written out.
                ambiguous_6_count += 1
            if has_valine:
                valine_ambiguous_6_count += 1
                valine_ambiguous_6_dates[date] += 1

        if not ok_4:
            # Sanity check on original (BIH pipeline) processing.
            assert status != "GOOD"
            if date and ok_1:
                # This record will be written out.
                ambiguous_4_count += 1
            if has_valine:
                valine_ambiguous_4_count += 1
                valine_ambiguous_4_dates[date] += 1

        if date is None and verbose:
            if has_valine:
                print(
                    f"Valine found for bad date with fields {id_fields[1:]}.",
                    file=sys.stderr,
                )
            elif is_valine_compatible:
                print(
                    "Ambiguous but valine-compatible found for bad date with "
                    f"fields {id_fields[1:]}.",
                    file=sys.stderr,
                )

        # Figure out the country and species.
        slash_fields = list(map(str.strip, id_.split("/")))
        country = slash_fields[1]

        if (species := country.lower()) in ANIMALS:
            if date:
                non_human_dated_count += 1
            else:
                non_human_undated_count += 1
            if has_valine:
                non_human_valine_count += 1
                non_human_valine_species[species][date] += 1
            continue

        species = "human"

        country = slash_fields[1]
        try:
            country = COUNTRY_CORRECTIONS[country]
        except KeyError:
            corrected_country = False
        else:
            corrected_country = True

        # We're done processing the record. Write it out for downstream processing if
        # we have both a date and an unambiguous 3rd FCS codon.
        if date:
            if ok_1:
                ok_1_count += ok_1
                ok_4_count += ok_4
                ok_6_count += ok_6
                date_corrected_count += date_corrected
                corrected_country_count += corrected_country

                if has_valine:
                    valine_count += 1
                    print(id_, file=valine_ids_fp)

                # Note that int(ok_1) will currently always be 1, but I still write it
                # out in case the logic here changes at some point.
                writerow(
                    (
                        species,
                        nt,
                        aa,
                        int(ok_6),
                        int(ok_4),
                        int(ok_1),
                        date,
                        country,
                        id_,
                    )
                )
                sequences_written += 1
            else:
                not_ok_1_count += 1

    valine_ids_fp.close()

    # Check that we found the expected number of insertions.
    assert insertion_count == 3

    # Logic sanity checks.
    assert ok_1_count == sequences_written

    # Make sure we have an accurate accounting of how many things were dropped and why.
    dropped_count = (
        duplicate_count
        + exception_count
        + all_gap_count
        + all_n_count
        + insertion_count
        + stop_codon_count
        # We only add the non_human_dated_count to the dropped count because the undated
        # non_human are already accounted fro because they are dropped due to having no
        # date.
        + non_human_dated_count
        + unfixable_date_count
        + not_ok_1_count
    )

    # Explicit checks on numbers mentioned in the paper.
    assert n_records_read == 17_231_704
    assert sequences_written == 16_532_772
    assert duplicate_count == 12987
    assert exception_count == 5968
    assert all_gap_count == 261969
    assert all_n_count == 71126
    assert insertion_count == 3
    assert stop_codon_count == 3
    assert unfixable_date_count == 24780
    assert not_ok_1_count == 302_087

    if discrepancy := n_records_read - (sequences_written + dropped_count):
        sys.exit(
            f"Read accounting failure! Read {n_records_read:,} records, but the "
            f"number written ({sequences_written:,}) + the number dropped "
            f"({dropped_count:,}) add to {sequences_written + dropped_count:,}, "
            f"a difference of {discrepancy:,}."
        )


    # Helper functions to print percentages, based either on the 'o'riginal (17.23M)
    # number of sequences read (this is used to report filtering percentages), or based
    # on the number of sequences that remained after 'f'iltering (16.53M).
    #
    # o = partial(pct, b=len(ids_seen), places=2, denom=False, commas=True)  # type: ignore
    o = partial(pct, b=len(ids_seen), places=2, denom=True, commas=True)  # type: ignore
    f = partial(pct, b=sequences_written, places=2, denom=False, commas=True)  # type: ignore

    with redirect_stdout(sys.stderr):
        print(f"MA30 nt {MA30_NT} with 3rd codon {MA30_CODON3}")
        print(f"Wuhan nt {SARS2_NT} with 3rd codon {SARS2_CODON3}")
        print(f"Sequences records read: {n_records_read:,}")
        print(f"Unique ID count: {len(ids_seen):,}")

        print("Dropped:")
        print(f"  Duplicate ID records: {o(duplicate_count)}")
        print(f"  Failed sequence alignments: {o(exception_count)}.")
        print(f"  The 18 nt are all gaps: {o(all_gap_count)}.")
        print(f"  The 18 nt are all N: {o(all_n_count)}.")
        print(f"  Insertions: {o(insertion_count)}.")
        print(f"  Stop codons: {o(stop_codon_count)}.")
        print(f"  Unfixable dates: {o(unfixable_date_count)}.")
        print(f"  Ambiguous 3rd codon (but with ok date) {o(not_ok_1_count)}.")
        print(f"  Non-human samples {o(non_human_dated_count + non_human_undated_count)}.")
        print(f"  TOTAL: {o(dropped_count)}.")

        print(f"Sequences (all human) written: {sequences_written:,}.")

        print(f"Non-human sequences with valine: {f(non_human_valine_count)}.")
        if non_human_valine_species:
            print("Non-human species with valine dates and counts:")
            for species, date_info in sorted(non_human_valine_species.items()):
                print(f"  {species} ({sum(date_info.values())})")
                for date in sorted(date_info, key=date_key):
                    print(f"    {date} ({date_info[date]})")

        print(f"Countries corrected: {corrected_country_count:,}.")
        print(f"Incomplete dates corrected: {f(date_corrected_count)}.")
        print(f"3rd codon valine: {f(valine_count)}.")

        print("Count of unambiguous and non-gapped records saved:")
        print(f"  3rd codon: {f(ok_1_count)}.")  # Note: the same as sequences_written
        print(f"  4 AA: {f(ok_4_count)}.")
        print(f"  6 AA: {f(ok_6_count)}.")

        print(f"Ambiguous 18 nt: {f(ambiguous_6_count)}.")
        print(f"Ambiguous 12 nt: {f(ambiguous_4_count)}.")
        print(f"Ambiguous 3 nt: {f(ambiguous_1_valine_compatible_count)}.")

        # Valine-compatible ambiguous codons.
        print("Valine-compatible ambiguous codons:")
        for codon, count in sorted(
            valine_compatible_codons.items(), key=itemgetter(1), reverse=True
        ):
            print(f"  {codon}: {count:,}")

        # Multi-AA sets that are also compatible with V-compatible ambiguous codes.
        print(
            "Multi-AA sets that are also compatible with V-compatible ambiguous codes:"
        )
        for aas, codon_counts in sorted(
            compatible_aas.items(), key=aas_key, reverse=True
        ):
            print(f"  {aas} (total: {f(sum(codon_counts.values()))})")
            for codon, count in sorted(
                codon_counts.items(), key=itemgetter(1), reverse=True
            ):
                print(f"    {codon}: {f(count)}")

        print(f"Valine present in ambiguous 18 nt: {f(valine_ambiguous_6_count)}.")
        print(f"Valine present in ambiguous 12 nt: {f(valine_ambiguous_4_count)}.")

        # Bad dates by year and their counts.
        assert unfixable_date_count == sum(bad_date_years.values())
        print(f"Bad date by year, with counts (total {f(unfixable_date_count)})")
        for year, count in sorted(bad_date_years.items()):
            print(f"  {year}: {count:,}")

        # Dates with ambiguous 18 nt and valine.
        print(
            f"The {len(valine_ambiguous_6_dates)} dates with ambiguous 18 nt and valine:"
        )
        for d in sorted(valine_ambiguous_6_dates, key=date_key):
            print(f"  {d}: {valine_ambiguous_6_dates[d]}")

        # Dates with ambiguous 12 nt and valine.
        print(
            f"The {len(valine_ambiguous_4_dates)} dates with ambiguous 12 nt and valine:"
        )
        for d in sorted(valine_ambiguous_4_dates, key=date_key):
            print(f"  {d}: {valine_ambiguous_4_dates[d]}")

        # Dates with ambiguous 3rd codon compatible with valine.
        print(
            f"The {len(ambiguous_1_valine_compatible_dates)} dates with an ambiguous "
            "but V-compatible FCS 3rd codon:"
        )
        for d in sorted(ambiguous_1_valine_compatible_dates, key=date_key):
            print(f"  {d}: {ambiguous_1_valine_compatible_dates[d]}")


if __name__ == "__main__":
    main()
