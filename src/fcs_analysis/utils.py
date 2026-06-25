import sys
import polars as pl
from typing import TextIO
import datetime

from dark.aaVars import CODONS, REVERSE_CODONS
from dark.dna import AMBIGUOUS

from fcs_analysis import UNKNOWN


def count_key(item: tuple[None | str, int]) -> tuple[int, str]:
    "Swap the order of a (string, count) tuple to use as a sort key."
    key, value = item
    if key is None or key == UNKNOWN:
        key = "~"  # ~ sorts at the end of the ASCII range.
    return value, key


def print_entire_df(
    df: pl.DataFrame,
    rows: int | None = -1,
    cols: int | None = -1,
    width: int | None = None,
    str_lengths: int = 400,
    hide_types: bool = True,
    fp: TextIO = sys.stdout,
) -> None:
    """
    Print the entire width of a data frame. Pass -1 for rows/cols
    to see all rows/cols or None for the polars default.
    """
    with pl.Config() as cfg:
        if rows is not None:
            cfg.set_tbl_rows(rows)
        if cols is not None:
            cfg.set_tbl_cols(cols)
        if width is not None:
            cfg.set_tbl_width_chars(width)
        cfg.set_tbl_hide_column_data_types(hide_types)
        cfg.set_fmt_str_lengths(str_lengths)
        print(df, file=fp)


def convert_date(date: str) -> datetime.date:
    """
    Convert a YYYY-MM-DD date string into a datetime.date
    """
    return datetime.date(*map(int, date.split("-")))


def report(s: str, flush: bool = False, end: str = "\n") -> None:
    print(s, file=sys.stderr, end=end, flush=flush)


def xxxxxx_valine_compatible(s: str) -> bool:
    """
    Might the nucleotide string in s translate to Valine, taking into account
    ambiguous codes?
    """
    assert len(s) == 3
    if REVERSE_CODONS.get(s) == "V":
        return True

    consistent = set(CODONS["V"])

    while consistent:
        still_consistent = set()
        for codon in consistent:
            for nt_code, nt in zip(s, codon):
                if nt not in AMBIGUOUS[nt_code]:
                    break
            else:
                still_consistent.add(codon)

        consistent = still_consistent

    return bool(consistent)
