#!/usr/bin/env python

import argparse
import sys
import csv

from dark.utils import pct


def get_args() -> argparse.Namespace:
    """
    Parse the command line.
    """
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=(
            "Read the GISAID tree metadata file and write a new version "
            "that (where possible) has GISAID long ids with two dates in them "
            "(as in the GISAID FASTA sequences file)."
        ),
    )

    parser.add_argument(
        "--metadata-file",
        required=True,
        help="The file with the GISAID tree metadata",
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Produce verbose output.",
    )

    return parser.parse_args()


def main():
    args = get_args()

    # Read standard input that has long ids. Get the short id from the long id and make
    # a dictionary to use to expand the short ids in the tree metadata file.
    short_to_long = {}

    count = ambiguous_count = unknown_count = 0

    for count, line in enumerate(sys.stdin, start=1):
        long_id = line.strip()
        id_fields = long_id.rsplit("|", maxsplit=2)
        assert len(id_fields) == 3
        short_id = id_fields[0]
        if short_id in short_to_long:
            if short_to_long[short_id] != long_id:
                ambiguous_count += 1
                if args.verbose:
                    print(
                        f"Short id {short_id!r} has long id {long_id!r} but we already "
                        f"have already seen long id {short_to_long[short_id]} for it. "
                        "Ignoring the new inconsistent long id.",
                        file=sys.stderr,
                    )
        else:
            short_to_long[short_id] = long_id

    print(f"Read {count} metadata lines.", file=sys.stderr)

    writerow = csv.writer(sys.stdout, delimiter=",").writerow
    writerow(("accession_id", "virus_name", "collection_date"))

    with open(args.metadata_file) as fp:
        reader = csv.reader(fp, delimiter=",")
        header = next(reader)
        assert header == ["accession_id", "virus_name", "collection_date"]
        count = 0
        for count, (gisaid_id, accession, date) in enumerate(reader, start=1):
            try:
                long_id = short_to_long[accession]
            except KeyError:
                unknown_count += 1
                long_id = accession
                if args.verbose:
                    print(
                        f"GISAID tree metadata id {accession!r} has no long ID! "
                        "Using the un-expanded ID.",
                        file=sys.stderr,
                    )
            writerow((gisaid_id, long_id, date))

    print(f"Found {pct(ambiguous_count, count)} ambiguous ids.", file=sys.stderr)
    print(
        f"Converted {count - ambiguous_count} ids to their longer GISAID form.",
        file=sys.stderr,
    )
    print(
        f"Found {pct(unknown_count, count)} unknown short GISAID tree ids.",
        file=sys.stderr,
    )
    print(f"Wrote {count} ids.", file=sys.stderr)


if __name__ == "__main__":
    main()
