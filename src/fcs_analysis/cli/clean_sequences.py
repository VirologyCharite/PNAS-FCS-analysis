import argparse
import sys
from hashlib import sha256, md5
from typing import Iterable, Callable

from dark.reads import Read, addFASTACommandLineOptions, parseFASTACommandLineOptions


def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Look for duplicate ids and sequences in the GISAID sequences file.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        "--duplicate-ids-file",
        help="Where to save duplicate ids with identical sequences.",
    )

    parser.add_argument(
        "--ids-file",
        help="Where to save read ids.",
    )

    parser.add_argument(
        "--conflicting-ids-file",
        help="Where to save duplicate ids with non-identical sequences.",
    )

    parser.add_argument(
        "--hash-function",
        choices=("md5", "sha256"),
        default="sha256",
        help=(
            "The hash function to use. md5 ran in 29 mins on my MacBook "
            "Pro on 2025-09-22, while sha256 surprisingly took only 21 mins. "
            "So unless you have a specific reason to use md5, don't :-)"
        ),
    )

    addFASTACommandLineOptions(parser)

    return parser.parse_args()


def save_duplicate_ids(filename: str, digests_and_lines: dict[str, list]) -> None:
    "Write out the ids that occur more than once but always with the same sequence."
    count = 0
    with open(filename, "w") as fp:
        for id_, (digests, lines) in digests_and_lines.items():
            if len(lines) > 1 and len(digests) == 1:
                count += 1
                print(id_, file=fp)
    print(
        f"Wrote {count} duplicated sequence ids with identical sequences to "
        f"{filename!r}.",
        file=sys.stderr,
    )


def save_conflicting_ids(filename: str, digests_and_lines: dict[str, list]) -> None:
    "Write out the ids that occur more than once but with conflicting sequences."
    count = 0
    with open(filename, "w") as fp:
        for id_, (digests, _) in digests_and_lines.items():
            if len(digests) > 1:
                count += 1
                print(id_, file=fp)
    print(
        f"Wrote {count} duplicated sequence ids with conflicting sequences to "
        f"{filename!r}.",
        file=sys.stderr,
    )


def read_data(
    sequences: Iterable[Read], hash_function: Callable
) -> tuple[set[str], int, dict[str, list]]:
    read_ids = set()
    digests_and_lines = {}
    sequence_count = 0

    for sequence_count, read in enumerate(sequences, start=1):
        read_id = read.id
        digest = hash_function(read.sequence.encode()).digest()
        try:
            previous_digests, lines = digests_and_lines[read_id]
        except KeyError:
            digests_and_lines[read_id] = [{digest}, [sequence_count]]
            print(read.toString(), end="")
            read_ids.add(read_id)
            continue

        if digest not in previous_digests:
            print(
                f"Sequence {read_id!r} duplicate (occurrence #{len(lines) + 1}, "
                f"input sequence #{sequence_count}) has a new checksum.",
                file=sys.stderr,
            )
            previous_digests.add(digest)

        lines.append(sequence_count)

    return read_ids, sequence_count, digests_and_lines


def main() -> None:
    args = get_args()

    # Make sure the duplicate output file names are different in case both are given.
    if args.duplicate_ids_file and args.conflicting_ids_file:
        assert args.duplicate_ids_file != args.conflicting_ids_file

    read_ids, sequence_count, digests_and_lines = read_data(
        parseFASTACommandLineOptions(args),
        md5 if args.hash_function == "md5" else sha256,
    )

    print(
        f"Read {sequence_count} input sequences, {len(digests_and_lines)} unique.",
        file=sys.stderr,
    )

    if args.ids_file:
        with open(args.ids_file, "w") as fp:
            for read_id in read_ids:
                print(read_id, file=fp)

    if args.duplicate_ids_file:
        save_duplicate_ids(args.duplicate_ids_file, digests_and_lines)

    if args.conflicting_ids_file:
        save_conflicting_ids(args.conflicting_ids_file, digests_and_lines)


if __name__ == "__main__":
    main()
