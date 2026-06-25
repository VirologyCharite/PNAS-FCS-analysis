import sys
import argparse
from time import time
import csv

from vsplit import chunk_from_env
from dark.aaVars import NAMES as AA_NAMES
from dark.fasta import FastaReads
from dark.reads import Read
from dark.utils import pct
from gb2seq.alignment import Gb2Alignment
from gb2seq.features import Features

FCS_NAME = "misc_feature 1"


def get_args() -> argparse.Namespace:
    """
    Parse the command line.
    """
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=(
            "Extract furin cleavage sites from SARS-CoV-2 sequences read "
            "from a chunk (as produced by vsplit) of a FASTA file."
        ),
    )

    parser.add_argument(
        "--max-sequences",
        type=int,
        help=(
            "The maximum number of sequences to process (useful for quickly testing "
            "the processing of a small number of large input chunks)."
        ),
    )

    return parser.parse_args()


def extract_genome_sequence(
    alignment: Gb2Alignment, what: str, read: Read
) -> None | str:
    func = alignment.aaSequences if what == "aa" else alignment.ntSequences

    try:
        # The first returned element is for the reference, which we don't want.
        _, genome_read = func(FCS_NAME)
    except BaseException as e:
        print(
            f"Exception when extracting FCS {what} for read {read.id!r}:\n{e}",
            file=sys.stderr,
        )
        return None
    else:
        return genome_read.sequence


def main() -> None:
    """
    Find the FCS for a bunch of SARS-CoV-2 sequences.
    """
    args = get_args()

    writerow = csv.writer(sys.stdout, delimiter="\t").writerow
    startTime = time()
    features = Features(sars2=True, alsoInclude={"misc_feature"})

    # There is only one misc feature in the SARS-2 GenBank file (the one that's in the
    # gb2seq/data directory) and it's the furin cleavage site.
    assert features[FCS_NAME]["note"] == "Furin cleavage site"

    NTs = set("ACGT")
    AAs = set(AA_NAMES)

    processed_count = good_count = undefined_count = exception_count = 0
    for read in FastaReads(chunk_from_env()):  # type: ignore

        alignment = Gb2Alignment(read, features, aligner="edlib")  # type: ignore
        nt = extract_genome_sequence(alignment, "nt", read)
        aa = extract_genome_sequence(alignment, "aa", read)

        if nt is None or aa is None:
            exception_count += 1
            status = "EXCEPT"
        else:
            # Make sure the nt and aa sequences are fully defined.
            if set(aa) - AAs or set(nt) - NTs:
                undefined_count += 1
                status = "BAD"
            else:
                good_count += 1
                status = "GOOD"

        writerow((status, nt, aa, read.id))

        processed_count += 1

        if args.max_sequences is not None and processed_count == args.max_sequences:
            break

    elapsed = time() - startTime

    if processed_count != good_count + undefined_count + exception_count:
        print(
            f"Sanity check failed: {processed_count} != "
            f"{good_count + undefined_count + exception_count}\n"
            f"{processed_count = } != {good_count = } + {undefined_count = } + "
            f"{exception_count = }",
            file=sys.stderr,
        )

    print(
        f"{processed_count:,} sequences processed in {int(elapsed)} seconds "
        f"at {processed_count / elapsed:.2f} sequences/s.\n"
        f"  Good: {pct(good_count, processed_count)}\n"
        f"  Insufficiently defined: {pct(undefined_count, processed_count)}\n"
        f"  Exceptions: {pct(exception_count, processed_count)}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
