import numpy as np
from collections import defaultdict
from ete4 import Tree
import polars as pl
from typing import TextIO

from dark.utils import pct

from fcs_analysis import UNKNOWN, VALINE_OFFSET
from fcs_analysis.utils import count_key


class Valine_Clade:
    def __init__(self, node: Tree) -> None:
        self.node = node

    def analyze(self, node: Tree) -> pl.DataFrame:
        species = []
        aas = []
        dates = []
        countries = []

        for leaf in node.leaves():
            species.append(leaf.get_prop("species"))

            aa = leaf.get_prop("aa")
            aa = None if aa == UNKNOWN else aa
            aas.append(aa)

            date = leaf.get_prop("date")
            date = None if date == UNKNOWN else date
            dates.append(date)

            country = leaf.get_prop("country")
            country = None if country == UNKNOWN else country
            countries.append(country)

        # Sanity check.
        if len(species) != node.get_prop("tip_count"):
            n = node.get_prop("tip_count")
            raise ValueError(
                f"Node has tip count annotation {n}, which is not the "
                f"length ({len(species)}) of the species list."
            )

        return pl.DataFrame(
            {
                "Species": species,
                "AA": aas,
                "Date": dates,
                "Country": countries,
            }
        )

    def _summarize_helper(
        self,
        df: pl.DataFrame,
        valine_fcs_count: int,
        overall_tip_count_in_valine_period: None | int = None,
    ) -> dict:
        min_date = df["Date"].min()
        max_date = df["Date"].max()
        days = (max_date - min_date).days + 1
        tip_count = len(df)

        result = {
            # The %F strftime format produces a YMD string, like "2025-04-25".
            "min-date": min_date.strftime("%F"),
            "max-date": max_date.strftime("%F"),
            "tip-count": tip_count,
            "days": days,
            "species": dict(df["Species"].value_counts().rows()),
            "aas": dict(df["AA"].value_counts().rows()),
            "countries": dict(df["Country"].value_counts().rows()),
        }

        if overall_tip_count_in_valine_period is not None:
            # We are computing results for the valine subset of a clade. So the valine
            # FCS fraction is the number of valine FCS divided by the overall number of
            # tips in the clade during the period the valine FCS were around.
            valine_fcs_frac = valine_fcs_count / overall_tip_count_in_valine_period
            result["overall-tip-count-in-valine-period"] = (
                overall_tip_count_in_valine_period
            )
        else:
            # This is the fraction of valine FCS tips in the entire clade.
            valine_fcs_frac = valine_fcs_count / tip_count

        assert valine_fcs_frac <= 1.0
        result["valine-fcs-frac"] = valine_fcs_frac

        return result

    def summarize(
        self,
        clade_number: int,
        is_parent: bool = False,
        add_parent: bool = True,
    ) -> dict:
        analysis_df = self.analyze(self.node)
        valine_df = analysis_df.filter(pl.col("AA").str.slice(VALINE_OFFSET, 1) == "V")
        valine_fcs_count = self.node.get_prop("valine_fcs_count")

        min_valine_date = valine_df["Date"].min()
        max_valine_date = valine_df["Date"].max()
        overall_tip_count_in_valine_period = len(
            analysis_df.filter(
                pl.col("Date").is_between(min_valine_date, max_valine_date)
            )
        )

        result = {
            "valine-fcs-count": valine_fcs_count,
            "overall": self._summarize_helper(analysis_df, valine_fcs_count),
            "valine": self._summarize_helper(
                valine_df, valine_fcs_count, overall_tip_count_in_valine_period
            ),
        }

        if not is_parent:
            result["clade-number"] = clade_number

        if add_parent and (parent := self.node.up):
            result["parent"] = Valine_Clade(parent).summarize(
                clade_number=clade_number, is_parent=True, add_parent=False
            )

        return result


def _print_summary_helper(
    summary, what: str, valine_fcs_count: int, fp: TextIO, indent: str
) -> None:
    min_date = summary["min-date"]
    max_date = summary["max-date"]
    days = summary["days"]
    valine_frac = pct(valine_fcs_count, summary["tip-count"])

    print(
        f"{indent}{what} date range {min_date} to {max_date} "
        f"({days} day{'' if days == 1 else 's'}).",
        file=fp,
    )
    print(f"{indent}Valine FCS tip count {valine_frac}", file=fp)

    species = summary["species"]
    if set(species) - {"human"}:
        print(
            f"{indent}{what} species: "
            + ", ".join(
                f"{s}:{count}"
                for s, count in sorted(species.items(), key=count_key, reverse=True)
            ),
            file=fp,
        )

    aas = summary["aas"]
    print(
        f"{indent}{what} AAs: "
        + ", ".join(
            f"{aa}:{count}"
            for aa, count in sorted(aas.items(), key=count_key, reverse=True)
        ),
        file=fp,
    )

    countries = summary["countries"]
    print(
        f"{indent}{what} countries: "
        + ", ".join(
            f"{country}:{count}"
            for country, count in sorted(countries.items(), key=count_key, reverse=True)
        ),
        file=fp,
    )


def print_summary(
    summary: dict,
    count: int,
    fp: TextIO,
    is_parent: bool = False,
    indent: str = "",
) -> None:
    print(f"{indent}{'Parent of clade' if is_parent else 'Clade'} {count}: ", file=fp)

    valine_fcs_count = summary["valine-fcs-count"]

    _print_summary_helper(
        summary["overall"], "Overall", valine_fcs_count, fp, indent=indent + "  "
    )
    _print_summary_helper(
        summary["valine"], "Valine", valine_fcs_count, fp, indent=indent + "  "
    )

    if "parent" in summary:
        print_summary(
            summary["parent"], count, fp, is_parent=True, indent=indent + "  "
        )


def print_summaries(summaries: list[dict], fp: TextIO) -> None:
    for count, summary in enumerate(summaries, start=1):
        print_summary(summary, count, fp)
        print(file=fp)

    day_counts = []
    countries = defaultdict(int)

    for summary in summaries:
        valine = summary["valine"]
        day_counts.append(valine["days"])
        countries.update(valine["countries"])

    print(f"\nSUMMARY\n\nA total of {len(summaries)} clades were seen.", file=fp)
    print(f"  Median days per S:684V period: {np.median(day_counts):.2f}", file=fp)
    print(f"  Mean days per S:684V period: {np.mean(day_counts):.2f}", file=fp)
    print(f"  SD days per S:684V period: {np.std(day_counts):.2f}", file=fp)
    print(f"  Number of regions with S:684V periods: {len(countries)}", file=fp)
