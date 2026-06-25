#!/usr/bin/env python3
"""
Filter TSV metadata by country and date range, then extract matching FASTA sequences.

This script takes a TSV file with virus metadata and a FASTA file with sequences,
filters the metadata by country (from virus name) and collection date range,
then outputs the corresponding FASTA sequences.
"""

import argparse
import sys
from datetime import datetime
from typing import Set
import polars as pl
from Bio import SeqIO
from pathlib import Path


def parse_date(date_str: str) -> datetime:
    """Parse date string in YYYY-MM-DD format."""
    try:
        return datetime.strptime(date_str, "%Y-%m-%d")
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"Invalid date format: {date_str}. Use YYYY-MM-DD"
        )


def main():
    parser = argparse.ArgumentParser(
        description="Filter virus metadata by country and date, then extract FASTA sequences"
    )

    parser.add_argument("date1", type=parse_date, help="Start date (YYYY-MM-DD)")
    parser.add_argument("date2", type=parse_date, help="End date (YYYY-MM-DD)")
    parser.add_argument("country", type=str, help="Country name to filter by")
    parser.add_argument("tsv_file", type=Path, help="Path to TSV metadata file")
    parser.add_argument("fasta_file", type=Path, help="Path to FASTA sequence file")

    args = parser.parse_args()

    # Validate date range
    if args.date1 > args.date2:
        print("Error: date1 must be earlier than or equal to date2", file=sys.stderr)
        sys.exit(1)

    # Check if files exist
    if not args.tsv_file.exists():
        print(f"Error: TSV file not found: {args.tsv_file}", file=sys.stderr)
        sys.exit(1)

    if not args.fasta_file.exists():
        print(f"Error: FASTA file not found: {args.fasta_file}", file=sys.stderr)
        sys.exit(1)

    print(f"Reading TSV file: {args.tsv_file}", file=sys.stderr)
    df = pl.read_csv(
        args.tsv_file,
        separator="\t",
        truncate_ragged_lines=True,
        has_header=True,
        ignore_errors=True,
        try_parse_dates=True,
    )

    required_cols = ["Virus name", "Collection date"]
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        print(f"Error: Missing required columns: {missing_cols}", file=sys.stderr)
        sys.exit(1)

    print(f"Initial records: {len(df)}", file=sys.stderr)

    df = df.with_columns(
        [pl.col("Virus name").str.split("/").list.get(1).alias("country_field")]
    ).filter(pl.col("country_field") == args.country)

    print(
        f"Records after country filtering ({args.country}): {len(df)}",
        file=sys.stderr,
    )

    df = df.with_columns(
        [
            pl.col("Collection date")
            .str.to_date("%Y-%m-%d", strict=False)
            .alias("parsed_date")
        ]
    ).drop_nulls("parsed_date")

    print(f"Records after date parsing: {len(df)}", file=sys.stderr)

    start_date = args.date1.date()
    end_date = args.date2.date()

    df = df.filter(
        (pl.col("parsed_date") >= start_date) & (pl.col("parsed_date") <= end_date)
    )

    print(
        f"Records after date filtering ({start_date} to {end_date}): {len(df)}",
        file=sys.stderr,
    )

    if len(df) == 0:
        print("No records match the filtering criteria", file=sys.stderr)
        sys.exit(0)

    filtered_virus_names: Set[str] = set(df.select("Virus name").to_series())

    print(f"Filtered virus names: {len(filtered_virus_names)}", file=sys.stderr)

    print(f"Reading FASTA file: {args.fasta_file}", file=sys.stderr)

    sequences_found = 0
    sequences_output = 0

    with open(args.fasta_file, "r") as fasta_handle:
        for record in SeqIO.parse(fasta_handle, "fasta"):
            sequences_found += 1

            # Check if the sequence ID matches any of our filtered virus names
            if record.id.split("|", maxsplit=1)[0] in filtered_virus_names:
                sequences_output += 1
                print(f">{record.id}\n{record.seq}")

    print(f"Total sequences in FASTA: {sequences_found}", file=sys.stderr)
    print(f"Matching sequences output: {sequences_output}", file=sys.stderr)

    if sequences_output == 0:
        print(
            "Warning: No sequences found matching the filtered virus names",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
