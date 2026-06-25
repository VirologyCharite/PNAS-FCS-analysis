import sys
import argparse
from json import load
from time import time
from typing import Iterable
import datetime
import numpy as np
from collections import defaultdict
import plotly.io as pio
import plotly.graph_objs as go

from dark.utils import pct

from fcs_analysis import VALINE_OFFSET
from fcs_analysis.plotting import add_sars2_variants, AXIS_TITLE_FONTSIZE, TICK_FONTSIZE
from fcs_analysis.utils import count_key, convert_date, report

CLADE_LINE_WIDTH = 2.5
VALINE_PERIOD_LINE_WIDTH = 2.5

TOP_GAP = 3.0


# Only two colors (A and V) are needed for the plot filtering criteria
# currently used.  But I've added a couple of others (S and T) that do
# occur over 1,000 times and which might pop up as the surrounding
# context of a V "outbreak".
#
# Colors taken from https://colorbrewer2.org/#type=qualitative&scheme=Paired&n=5
AA_COLOR = {
    "A": "#60A5FA",  # Light blue.
    "S": "#b2df8a",
    "T": "#33a02c",
    "V": "#F3AC0A",  # Orange
    "?": "#999",
}

# The color to use for notable outbreaks.
NOTABLE_COLOR = "#CC5500"  # Darker red/orange.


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
        "--valine-subtree-json",
        required=True,
        help="The JSON file containing information about valine subtrees.",
    )

    parser.add_argument(
        "--plot-file",
        required=True,
        help="The file to write the plot to.",
    )

    parser.add_argument(
        "--plot-parents",
        action="store_true",
        help="Also plot the time span of the parent nodes (looks very busy/ugly).",
    )

    parser.add_argument(
        "--monochrome-variants",
        action="store_true",
        help="Plot the variant background using grey instead of colours.",
    )

    parser.add_argument(
        "--no-title",
        action="store_false",
        dest="add_title",
        help="Do not add a title to the plot.",
    )

    parser.add_argument(
        "--image-width",
        type=int,
        default=800,
        help="The width of the image to create (if the output format is an image).",
    )

    parser.add_argument(
        "--image-height",
        type=int,
        default=500,
        help="The height of the image to create (if the output format is an image).",
    )

    parser.add_argument(
        "--margin-top",
        type=int,
        default=150,
        help="The number of pixels to leave at the top margin of the figure.",
    )

    return parser.parse_args()


class Summary:
    DELTA = datetime.timedelta(days=4)

    def __init__(self, summary: dict) -> None:
        self._convert_dates(summary)
        self.summary = summary
        self.valine_fcs_count = summary["valine-fcs-count"]

    def _convert_dates(self, summary) -> None:
        nodes = [summary]
        try:
            nodes.append(summary["parent"])
        except KeyError:
            # This doesn't occur in our data (as of 2025-09-27), but the check is left
            # in for future-proofing. We could also just let a KeyError happen.
            sys.exit("No 'parent' key found!")

        for node in nodes:
            for what in "overall", "valine":
                for date in "min-date", "max-date":
                    node[what][date] = convert_date(node[what][date])

    def overlaps(self, other: "Summary", parent: bool = False) -> bool:
        if parent:
            a = self.summary["parent"]["overall"]
            b = other.summary["parent"]["overall"]
        else:
            a = self.summary["overall"]
            b = other.summary["overall"]

        # Two ranges A and B are separate if A comes before B (the end of A is before
        # the start of B) or A comes after B (the start of A is after the end of B).
        # The DELTA value ensures some horizontal spacing.
        separate = a["max-date"] < (b["min-date"] - self.DELTA) or a["min-date"] > (
            b["max-date"] + self.DELTA
        )
        return not separate

    def overall_exceeds_valine(self) -> bool:
        """
        Does the overall period of the clade exceed the period of the valine FCSs
        within it?
        """
        valine = self.summary["valine"]
        overall = self.summary["overall"]
        return (
            overall["min-date"] < valine["min-date"]
            or overall["max-date"] > valine["max-date"]
        )

    def tip_count(self, what: str, parent: bool = False) -> int:
        node = self.summary["parent"] if parent else self.summary
        return node[what][
            "overall-tip-count-in-valine-period" if what == "valine" else "tip-count"
        ]

    def dates(
        self, what: str, parent: bool = False
    ) -> tuple[datetime.date, datetime.date]:
        node = self.summary["parent"] if parent else self.summary
        return node[what]["min-date"], node[what]["max-date"]

    def days(self, what: str, parent: bool = False) -> int:
        node = self.summary["parent"] if parent else self.summary
        return node[what]["days"]

    def countries(self, what: str, parent: bool = False) -> list[str]:
        node = self.summary["parent"] if parent else self.summary
        return node[what]["countries"]

    def valine_fcs_frac(self, what: str, parent: bool = False) -> int:
        node = self.summary["parent"] if parent else self.summary
        return node[what]["valine-fcs-frac"]

    def majority_aa(
        self, what: str, parent: bool = False, limit: int = 3
    ) -> tuple[str, int, bool]:
        """
        Return the FCS AAs that are most common.
        """
        node = self.summary["parent"] if parent else self.summary
        aa_counts = defaultdict(int)
        for aa, count in node[what]["aas"].items():
            # json.dump uses the string "null" for a key when you dump a dict with
            # keys that are None. We have None as the AA when it can't be
            # determined.
            aa_counts["?" if aa == "null" else aa[VALINE_OFFSET]] += count

        # Note that ties are broken by alphabetical order of key (aa).
        top = sorted(aa_counts.items(), reverse=True, key=count_key)[:limit]
        return (
            ", ".join(f"{aa}:{count}" for aa, count in top),
            len(top),
            len(top) == len(aa_counts),
        )

    def majority_country(
        self, what: str, parent: bool = False, limit: int = 3
    ) -> tuple[str, int, bool]:
        """
        Return the countries that are the most common.
        """
        node = self.summary["parent"] if parent else self.summary

        country_counts = defaultdict(int)
        for country, count in node[what]["countries"].items():
            # json.dump uses the string "null" for a key when you dump a dict with
            # keys that are None. We have None as the AA when it can't be
            # determined.
            country_counts["?" if country == "null" else country] += count

        # Note that ties are broken by alphabetical order of key (country).
        top = sorted(country_counts.items(), reverse=True, key=count_key)[:limit]
        return (
            ", ".join(f"{country}:{count}" for country, count in top),
            len(top),
            len(top) == len(country_counts),
        )

    def hovertemplate(self, what, parent: bool = False) -> str:
        tip_count = self.tip_count(what, parent)
        min_date, max_date = self.dates(what, parent)
        days = self.days(what, parent)
        day_plural = "" if days == 1 else "s"
        frac = pct(self.valine_fcs_count, tip_count)

        country, n, _all = self.majority_country(what, parent)
        plural = "y" if n == 1 else "ies"
        country_prefix = f"Countr{plural}" if _all else f"Majority countr{plural}"

        aa, n, _all = self.majority_aa(what, parent)
        plural = "" if n == 1 else "s"
        aa_prefix = f"Amino acid{plural}" if _all else f"Majority amino acid{plural}"

        return (
            f"{aa_prefix}: <b>{aa}</b><br>"
            f"Period: {min_date} to {max_date} ({days} day{day_plural})<br>"
            f"Valine tips: {frac}<br>"
            f"{country_prefix}: {country}<br>"
            f"Clade number: {self.summary['clade-number']}"
            "<extra></extra>"
        )

    def include_in_plot(self):
        """
        Is this outbreak worth showing in the plot?
        """
        return (
            self.valine_fcs_frac("overall") > 0.03 and self.valine_fcs_count > 4
            # and self.days("valine") > 1
        )

    def notable(self):
        """
        Is this a notable outbreak?
        """
        return self.valine_fcs_count > 50 and self.days("valine") >= 14


def make_plot(
    json_summaries: Iterable[dict],
    figure: go.Figure,
    plot_parents: bool = False,
    add_title: bool = True,
    margin_top: int = 150,
    monochrome_variants: bool = False,
) -> None:
    summaries = [Summary(summary) for summary in json_summaries]

    summaries_to_plot = []
    level_data = defaultdict(list)

    def key(summary):
        """
        Summaries will be sorted using the outbreak length.
        """
        return summary.days("overall", parent=plot_parents)

    all_dates = set()
    summaries_included = notable_summaries = 0
    country_counts = []

    for summary in sorted(summaries, key=key, reverse=True):
        country_counts.append(len(summary.countries("valine")))

        if summary.include_in_plot():
            summaries_included += 1
            # Find the y axis level at which this summary doesn't overlap anything.
            y = 1
            while True:
                for added_summary in level_data[y]:
                    if summary.overlaps(added_summary, parent=plot_parents):
                        y += 1
                        break
                else:
                    break

            level_data[y].append(summary)
            summaries_to_plot.append((summary, y))
            all_dates.update(summary.dates("overall"))

    min_date = min(all_dates)
    max_date = max(all_dates)

    add_sars2_variants(
        figure,
        y_min=0.0,
        y_max=len(level_data) + TOP_GAP,
        normalize=False,
        opacity=1.0,
        min_date=min_date,
        max_date=max_date,
        monochrome=monochrome_variants,
    )

    if plot_parents:
        for summary, y in summaries_to_plot:
            # Showing the parent makes the plot way too busy/long because the temporal
            # extent of the parents is often extreme.
            #
            figure.add_trace(
                go.Scatter(
                    x=summary.dates("overall", parent=True),
                    y=[y, y],
                    showlegend=False,
                    marker=dict(color="#DDD"),
                    mode="lines",
                    # line=dict(dash="dash"),
                )
            )

    for summary, y in summaries_to_plot:
        # Only plot the overall indicator if its period exceeds that of the valine
        # period.
        if summary.overall_exceeds_valine():
            overall_exceeds_valine = True
            what = "overall"
            figure.add_trace(
                go.Scatter(
                    x=summary.dates(what),
                    y=[y, y],
                    showlegend=False,
                    marker=dict(color=AA_COLOR[summary.majority_aa(what)[0][0]]),
                    line=dict(width=CLADE_LINE_WIDTH),
                    mode="lines",
                    hovertemplate=summary.hovertemplate(what),
                )
            )
        else:
            overall_exceeds_valine = False

        # The valine-FCS region will have color AA_COLOR[summary.majority_aa("valine")].
        # This could result in a non-valine color because the valine-FCS period may not
        # be dominated by valine (it currently only needs to be 0.1 of the AA in the
        # clade).  So in theory it's possible to get a valine-FCS region that is the
        # same color as the outer "overall" region (normally with AA "A"), which would
        # then not be visible in the plot. It can (and does) instead happen that valine
        # has the highest frequency with the "overall" clade, in which case the outer
        # "overall" region will have the valine color.
        #
        # This is currently made visually clear by using different line widths for the
        # two regions. But if you want to do something different, you'd have a test like
        # this:
        if summary.majority_aa("overall") == summary.majority_aa("valine"):
            # The two regions will have the same color.
            pass

        # Some extra text to add to the valine-FCS hover region information if it
        # occupies the full time span of the overall clade.
        hovertitle_extra = (
            ""
            if overall_exceeds_valine
            else "<br>Valine-FCS span the entire clade period."
        )

        notable = summary.notable()
        # if notable:
        #     print(
        #         f"Clade {summary.summary['clade-number']} is notable "
        #         f"with {summary.valine_fcs_count} valine FCS."
        #     )

        notable_summaries += notable

        what = "valine"
        figure.add_trace(
            go.Scatter(
                x=summary.dates(what),
                y=[y, y],
                showlegend=False,
                marker=dict(
                    color=NOTABLE_COLOR
                    if notable
                    else AA_COLOR[summary.majority_aa(what)[0][0]]
                ),
                line=dict(width=VALINE_PERIOD_LINE_WIDTH),
                mode="lines",
                hovertemplate=summary.hovertemplate(what) + hovertitle_extra,
            )
        )

    report(f"Plot overall date range: {min_date} to {max_date}.")
    report("S:684V")
    report(f"    country counts mean: {np.mean(country_counts)}")
    report(f"    country counts median: {np.median(country_counts)}")
    report(f"    periods included: {pct(summaries_included, len(summaries))}")
    report(f"    notable periods: {pct(notable_summaries, len(summaries))}")

    if add_title:
        figure.update_layout(
            title={
                "text": (
                    "Global valine-FCS occurrence over time<br>"
                    '<span style="font-size: 18px; color: gray;">'
                    "Dark blue: within-clade valine FCS occurrence. "
                    "Light blue: the containing phylogenetic clade."
                    "</span>"
                ),
                "x": 0.5,
                "xanchor": "center",
                "font": {
                    "size": 28,
                    "color": "#1f77b4",
                },
            },
        )

    figure.update_layout(
        plot_bgcolor="white",
        paper_bgcolor="white",
        margin=dict(l=50, r=50, t=margin_top, b=50, pad=0),
        xaxis=dict(
            showgrid=False,
            # gridwidth=1.5,
            # gridcolor="#BBB",
            # griddash="dot",
            showline=True,
            linewidth=1,
            linecolor="black",
            mirror=True,
            title="Date",
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
        ),
        yaxis=dict(
            rangemode="tozero",
            showgrid=False,
            showticklabels=False,
            showline=True,
            linewidth=1,
            linecolor="black",
            mirror=True,
        ),
    )


def main() -> None:
    """
    Read the valine subtree JSON and make a plot of it.
    """
    args = get_args()
    start = time()
    report("Loading JSON.")
    with open(args.valine_subtree_json) as fp:
        json_summaries = load(fp)
    elapsed = time() - start
    report(f"Read {len(json_summaries)} summary subtrees in {elapsed:.2f} seconds.")

    figure = go.Figure()

    make_plot(
        json_summaries,
        figure,
        plot_parents=args.plot_parents,
        add_title=args.add_title,
        margin_top=args.margin_top,
        monochrome_variants=args.monochrome_variants,
    )

    if args.plot_file.endswith(".html"):
        pio.write_html(figure, args.plot_file)
    else:
        pio.write_image(
            figure,
            args.plot_file,
            width=args.image_width,
            height=args.image_height,
        )


if __name__ == "__main__":
    main()
