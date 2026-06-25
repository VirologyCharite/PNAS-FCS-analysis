import sys
import polars as pl
from typing import Iterable, IO
from collections import defaultdict
import csv

from fcs_analysis import VALINE_OFFSET


def read_data(fp: IO[str], separator: str = "\t") -> pl.DataFrame:
    df = pl.read_csv(fp, separator=separator, has_header=True, try_parse_dates=True)

    required_cols = {"Species", "NT", "AA", "Country", "Date"}
    missing = required_cols - set(df.columns)
    if missing:
        sys.exit(
            f"Error: Missing required columns: {missing}\n"
            f"Available columns: {df.columns}"
        )

    return df


def read_gisaid_tree_metadata(fp: IO[str]) -> dict[str, set[str]]:
    """
    Get a dictionary mapping sequence IDs to GISAID IDs. Note that a sequence ID
    might have multiple GISAID IDs!
    """
    result = defaultdict(set)
    gisaid_ids = set()
    reader = csv.reader(fp)
    header = next(reader)
    assert header == ["accession_id", "virus_name", "collection_date"]
    for row in reader:
        sequence_id, gisaid_id = row[1], row[0]
        assert gisaid_id not in gisaid_ids
        gisaid_ids.add(gisaid_id)
        result[sequence_id].add(gisaid_id)

    return result


def get_countries(df: pl.DataFrame) -> list[str]:
    return sorted(df.select("Country").unique().to_series().to_list(), key=str.lower)


def get_country_counts(
    df: pl.DataFrame, all_countries: Iterable[str]
) -> dict[str, int]:
    counts = {}

    for country in all_countries:
        count = df.filter(pl.col("Country") == country).height
        counts[country] = count

    return counts


def get_frequent_aas(
    df: pl.DataFrame, countries, min_frequency: int = 0, valine_only: bool = False
) -> dict[str, int]:
    country_df = df.filter(pl.col("Country").is_in(countries))

    if valine_only:
        country_df = country_df.filter(pl.col("AA").str.slice(VALINE_OFFSET, 1) == "V")

    aa_counts = (
        country_df.group_by("AA")
        .agg(pl.len().alias("total_count"))
        .sort("total_count", descending=True)
    )

    frequent_aas = dict(
        aa_counts.filter(pl.col("total_count") >= min_frequency)
        .select(["AA", "total_count"])
        .rows()
    )

    return frequent_aas


def make_time_counts(
    df: pl.DataFrame,
    globally_frequent_aas: set[str],
    time_bin: str = "month",
    time_bin_column_name: str = "time_bin",
    aa_group_column_name: str = "aa_group",
    count_column_name: str = "count",
    frequency_column_name: str = "frequency",
    add_other: bool = True,
    other_category_name: str = "Other",
    valine_only: bool = False,
    normalize: bool = False,
) -> pl.DataFrame:
    # Create time bins
    truncate = {
        "month": "1mo",
        "quarter": "1q",
        "year": "1y",
    }[time_bin]

    df = df.with_columns(
        pl.col("Date").dt.truncate(truncate).alias(time_bin_column_name)
    )

    # print("AA totals before any filtering")
    # x = df.group_by("AA").agg(pl.len().alias("total_count"))
    # print_entire_df(x, rows=100)

    # Count total occurrences of each AA sequence
    if add_other:
        # Create "Other" category for infrequent sequences.
        df = df.with_columns(
            pl.when(pl.col("AA").is_in(globally_frequent_aas))
            .then(pl.col("AA"))
            .otherwise(pl.lit(other_category_name))
            .alias(aa_group_column_name)
        )
    else:
        # Only show frequent sequences, discard infrequent ones
        df = df.filter(pl.col("AA").is_in(globally_frequent_aas))
        df = df.with_columns(pl.col("AA").alias(aa_group_column_name))

    # print("df after grouping")
    # print(df)

    # Group by time bin and AA sequence, count occurrences
    time_counts = (
        df.group_by([time_bin_column_name, aa_group_column_name])
        .agg(pl.len().alias(count_column_name))
        .sort([time_bin_column_name, aa_group_column_name])
    )

    # print("time_counts")
    # print_entire_df(time_counts, rows=100)

    if normalize:
        time_counts = (
            time_counts.with_columns(
                pl.col(count_column_name)
                .sum()
                .over(time_bin_column_name)
                .alias("total_per_date")
            )
            .with_columns(
                (pl.col(count_column_name) / pl.col("total_per_date") * 100.0).alias(
                    frequency_column_name
                )
            )
            .drop("total_per_date")
        )
        # print("After normalizing")
        # print_entire_df(time_counts, rows=100)

    if valine_only:
        time_counts = time_counts.filter(
            pl.col(aa_group_column_name).str.slice(VALINE_OFFSET, 1) == "V"
        )
        # print("After filtering on valine")
        # print_entire_df(time_counts, rows=100)

    return time_counts
