import argparse
import sys
from hashlib import sha256
from typing import Iterable

from dark.reads import Read, addFASTACommandLineOptions, parseFASTACommandLineOptions
from dark.utils import pct


def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Read valine FCS ids and sequences from the (cleaned) GISAID sequences file "
            "and write out the full genome of the valine FCS sequences as FASTA."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        "--valine-ids-file",
        required=True,
        help="The file containing the Valine FCS sequence ids.",
    )

    addFASTACommandLineOptions(parser)

    return parser.parse_args()


def read_data(sequences: Iterable[Read]) -> tuple[int, dict[str, list]]:
    digests_and_lines = {}
    sequence_count = 0

    for sequence_count, read in enumerate(sequences, start=1):
        digest = sha256(read.sequence.encode()).digest()
        try:
            previous_digests, lines = digests_and_lines[read.id]
        except KeyError:
            digests_and_lines[read.id] = [{digest}, [sequence_count]]
            print(read.toString(), end="")
            continue

        if digest not in previous_digests:
            print(
                f"Sequence {read.id!r} duplicate (occurrence #{len(lines) + 1}, "
                f"input sequence #{sequence_count}) has a new sha256.",
                file=sys.stderr,
            )
            previous_digests.add(digest)

        lines.append(sequence_count)

    return sequence_count, digests_and_lines


def main() -> None:
    args = get_args()
    valine_ids = set()
    with open(args.valine_ids_file) as fp:
        for line in fp:
            id_ = line.strip()
            assert id_ not in valine_ids
            valine_ids.add(id_)

    n_ids_wanted = len(valine_ids)

    for read in parseFASTACommandLineOptions(args):
        if read.id in valine_ids:
            print(read.toString(), end="")
            valine_ids.remove(read.id)

    if valine_ids:
        print(
            f"Failed to find {pct(len(valine_ids), n_ids_wanted)} "
            f"Valine FCS sequence ids:",
            file=sys.stderr,
        )
        for id_ in valine_ids:
            print(f"  {id_}", file=sys.stderr)


if __name__ == "__main__":
    main()
