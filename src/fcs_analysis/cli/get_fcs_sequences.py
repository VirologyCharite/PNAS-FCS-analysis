import sys
import csv
import argparse
from collections import defaultdict

from dark.aaVars import CODONS
from dark.utils import pct

from fcs_analysis import VALINE_OFFSET


def get_args() -> argparse.Namespace:
    """
    Parse the command line.
    """
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=(
            "Read sequence ids and AA/NT sequences from the OUT/fcs.tsv file and write "
            "out the three nucleotides encoding the 4th FCS site as FASTA, either "
            "with short GISAID (EPI_*) ids or (where possible) their longer IDs with "
            "the two trailing dates (e.g., "
            "hCoV-19/India/RJ-SMS-ICMR-INSACOG-TS-13411/2022|2022-03-22|2022-04-28). "
            "Note that this gives you a 3-nt MSA that can be used for ancestral sequence "
            "reconstruction (if you use the GISAID tree and the '--ids short' option "
            "here)."
            ""
            "NOTE: The output of this program is currently not used in this project."
        ),
    )

    parser.add_argument(
        "--input-file",
        help="Input TSV file with columns: NT, AA, Date, Country, ID.",
        default="OUT/fcs.tsv",
    )

    parser.add_argument(
        "--valine-only",
        help="Only produce output for sequences that have a valine in the 4th FCS site",
        action="store_true",
    )

    parser.add_argument(
        "--ids",
        choices=("long", "short"),
        default="short",
        help=(
            "The kind of IDs you want. 'long' will get you GISAID hybrid IDs like "
            "hCoV-19/India/RJ-SMS-ICMR-INSACOG-TS-13411/2022|2022-03-22|2022-04-28 "
            "(with two trailing dates, as in the GISAID sequences.fasta file), "
            "while 'short' will get pure GISAID ids like EPI_ISL_12362109."
        ),
    )

    parser.add_argument(
        "--id-mapping-file",
        help="The file mapping long IDs to short pure GISAID IDs.",
        default="OUT/gisaid-tree-metadata-long-ids.csv",
    )

    return parser.parse_args()


def main() -> None:
    args = get_args()

    if args.ids == "long":

        def get_ids(long_: str) -> set[str]:
            # A long ID doesn't need converting.
            return {long_}
    else:
        # Read the IDs mapping file so we can go from long IDs to short GISAID ones.
        # Note that since the mapping from long IDs to pure-GISAID short IDs is not
        # one-to-one, we save all the pure-GISAID short IDs for each long name. Then
        # when we write out the FASTA well have an identical 3-nt codon for each of
        # these pure GISAID names. That seems like a good solution to this ambiguity for
        # our purposes.
        long_to_shorts = defaultdict(set)
        short_ids_seen = set()
        with open(args.id_mapping_file) as fp:
            reader = csv.reader(fp, delimiter=",")
            assert next(reader) == ["accession_id", "virus_name", "collection_date"]

            for accession_id, virus_name, _ in reader:
                # Sanity check that at least the pure GISAID short IDs are unique.
                assert accession_id not in short_ids_seen
                short_ids_seen.add(accession_id)
                long_to_shorts[virus_name].add(accession_id)

        def get_ids(long_: str) -> set[str]:
            return long_to_shorts[long_]

    valine_codons = set(CODONS["V"])
    written = {}
    count = conflict_count = duplicate_count = 0
    valine_only = args.valine_only

    with open(args.input_file) as fp:
        reader = csv.reader(fp, delimiter="\t")
        expected_header = [
            "Species",
            "NT",
            "AA",
            "6-AA-OK",
            "4-AA-OK",
            "1-AA-OK",
            "Date",
            "Country",
            "ID",
        ]
        header = next(reader)
        if header != expected_header:
            sys.exit(
                f"Did not find expected header {expected_header!r} in "
                f"{str(args.input_file)!r}, instead found {header!r}."
            )
        for count, (_, nt, aa, _, _, _, _, _, id_) in enumerate(reader, start=1):
            codon = nt[9:12]

            if valine_only:
                if aa[VALINE_OFFSET] != "V":
                    continue
                assert codon in valine_codons

            for this_id in get_ids(id_):
                try:
                    written_codon = written[this_id]
                except KeyError:
                    written[this_id] = codon
                    print(f">{this_id}\n{codon}")
                else:
                    if codon == written_codon:
                        # We've written out a codon for this ID already, but it was
                        # the same so other than the fact that the metadata is
                        # messy, there's no problem.
                        duplicate_count += 1
                    else:
                        # We already wrote a (different) codon for this ID. Let's
                        # just warn as there's nothing else we can (usefully) do. We
                        # could change the ID, but there's no code that will be
                        # looking for changed IDs.
                        print(
                            f"Codon {written_codon} was already written out for ID "
                            f"{this_id!r}. Ignoring.",
                            file=sys.stderr,
                        )
                        conflict_count += 1

        # There were no duplicates as of 2026-06-25.
        if duplicate_count:
            print(
                f"Found {pct(duplicate_count, count)} duplicate ID/codons (these are "
                "not a problem).",
                file=sys.stderr,
            )

        # The following was true on 2025-09-24.
        assert conflict_count == 0

        if conflict_count:
            sys.exit(
                f"Found {pct(conflict_count, count)} conflicting ID/codons. This is "
                "unexpected and is a problem!"
            )


if __name__ == "__main__":
    main()
