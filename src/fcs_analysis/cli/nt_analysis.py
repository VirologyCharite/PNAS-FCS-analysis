import sys
import argparse

from pathlib import Path
import polars as pl
from datetime import date
from functools import partial
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import numpy as np
from collections import Counter
from Bio.Seq import translate

from fcs_analysis import MA30_NT, SARS2_NT, MA30_CODON3, SARS2_CODON3
from fcs_analysis.colors import ALANINE_BLUE as SARS2_COLOR, VALINE_ORANGE as MA30_COLOR
from fcs_analysis.data import read_data
from fcs_analysis.plotting import (
    TICK_FONTSIZE,
    AXIS_TITLE_FONTSIZE,
    LEGEND_ITEM_FONTSIZE,
    LEGEND_TITLE_FONTSIZE,
)
from fcs_analysis.utils import print_entire_df


# Polars DataFrame column names.
MA30_DIST_COL = "Distance to MA30"
SARS2_DIST_COL = "Distance to SARS-2"
MA30_CODON3_DIST_COL = "Distance to MA30 3rd codon"
SARS2_CODON3_DIST_COL = "Distance to SARS-2 3rd codon"
AA_COL = "AA"
NT_COL = "NT"
AA_3_COL = "3rd AA"
NT_CODON3_COL = "NT 3rd codon"
DATE_COL = "Date"
JITTERED_DATE_COL = "Jittered date"

DOT_SIZE = 7
DISTANCE_JITTER = 0.15
DAY_JITTER = 0  # In hours.


def get_args() -> argparse.Namespace:
    """
    Parse the command line.
    """
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=("Read furin cleavage site NT sequences and analyse them."),
    )

    parser.add_argument(
        "--input-file",
        default="OUT/fcs.tsv",
        help="Input TSV file with columns: NT, AA, Date, Country, ID.",
    )

    parser.add_argument(
        "--output-file-12",
        type=Path,
        help="The file to save the 12 nt output plot to.",
    )

    parser.add_argument(
        "--output-file-3",
        type=Path,
        help="The file to save the 3rd codon output plot to.",
    )

    parser.add_argument(
        "--output-file-scatter-1",
        type=Path,
        help="The file to save the single scatter output plot to.",
    )

    parser.add_argument(
        "--output-file-scatter-2",
        type=Path,
        help="The file to save the doubled scatter output plot to.",
    )

    parser.add_argument(
        "--nt-distance-summary-file",
        type=Path,
        help="The file to save an Excel summary of nucleotide distances to.",
    )

    parser.add_argument(
        "--until",
        default="2020-03-01",
        help="The YYYY-MM-DD date until which data will be included.",
    )

    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite the pre-existing output file.",
    )

    parser.add_argument(
        "--dna",
        dest="rna",
        action="store_false",
        help="Use DNA nt codes not RNA in the nucleotide summary table",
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
        default=300,
        help="The height of the image to create (if the output format is an image).",
    )

    parser.add_argument(
        "--margin-top",
        type=int,
        default=150,
        help="The number of pixels to leave at the top margin of the figure.",
    )

    return parser.parse_args()


def add_dots_3(fig: go.Figure, df: pl.DataFrame) -> None:
    valine_count = (df["Color"] == MA30_COLOR).sum()
    alanine_count = (df["Color"] == SARS2_COLOR).sum()

    fig.add_trace(
        go.Scatter(
            x=df[DATE_COL],
            y=df[MA30_CODON3_DIST_COL],
            mode="markers",
            showlegend=False,
            marker=dict(color=df["Color"]),
            customdata=df.select(
                [AA_3_COL, NT_CODON3_COL, SARS2_CODON3_DIST_COL]
            ).to_numpy(),
            hovertemplate=(
                "Date: %{x}<br>"
                "Distance to MA30 3rd codon: %{y:.0f}<br>"
                "Distance to SARS-2 3rd codon: %{customdata[2]:.0f}<br>"
                "3rd AA: %{customdata[0]}<br>"
                "Codon: %{customdata[1]}<extra></extra>"
            ),
        )
    )

    # Add invisible traces for the legend.
    for name, color, count in (
        ("Alanine", SARS2_COLOR, alanine_count),
        ("Valine", MA30_COLOR, valine_count),
    ):
        fig.add_trace(
            go.Scatter(
                x=[None],
                y=[None],
                mode="markers",
                name=f"{name} ({count:,})",
                marker=dict(color=color, size=DOT_SIZE),
                showlegend=True,
            )
        )

    # Invisible trace on the secondary y-axis to make it appear
    fig.add_trace(
        go.Scatter(
            x=[None],
            y=[None],
            yaxis="y2",
            showlegend=False,
        )
    )

    fig.update_layout(yaxis_title="FCS nt distance to MA30 3rd codon")


def add_dots_12(fig: go.Figure, df: pl.DataFrame) -> None:
    valine_count = (df["Color"] == MA30_COLOR).sum()
    alanine_count = (df["Color"] == SARS2_COLOR).sum()

    fig.add_trace(
        go.Scatter(
            x=df[DATE_COL],
            y=df[MA30_DIST_COL],
            mode="markers",
            showlegend=False,
            marker=dict(color=df["Color"]),
            customdata=df.select([AA_COL, NT_COL, SARS2_DIST_COL]).to_numpy(),
            hovertemplate=(
                "Date: %{x}<br>"
                "Distance to MA30: %{y:.0f}<br>"
                "Distance to SARS-2: %{customdata[2]:.0f}<br>"
                "AA: %{customdata[0]}<br>"
                "NT: %{customdata[1]}<extra></extra>"
            ),
        )
    )

    # Add invisible traces for the legend.
    for name, color, count in (
        ("Alanine", SARS2_COLOR, alanine_count),
        ("Valine", MA30_COLOR, valine_count),
    ):
        fig.add_trace(
            go.Scatter(
                x=[None],
                y=[None],
                mode="markers",
                name=f"{name} ({count:,})",
                marker=dict(color=color, size=DOT_SIZE),
                showlegend=True,
            )
        )

    # Invisible trace on the secondary y-axis to make it appear
    fig.add_trace(
        go.Scatter(
            x=[None],
            y=[None],
            yaxis="y2",
            showlegend=False,
        )
    )

    fig.update_layout(yaxis_title="FCS nt distance to MA30")


def add_dots_scatter_1(fig: go.Figure, df: pl.DataFrame) -> None:
    valine_count = (df["Color"] == MA30_COLOR).sum()
    alanine_count = (df["Color"] == SARS2_COLOR).sum()

    fig.add_trace(
        go.Scatter(
            x=df[SARS2_DIST_COL],
            y=df[MA30_DIST_COL],
            mode="markers",
            showlegend=False,
            marker=dict(color=df["Color"], size=DOT_SIZE / 2),
            customdata=df.select([AA_COL, NT_COL, SARS2_DIST_COL]).to_numpy(),
            hovertemplate=(
                "Date: %{x}<br>"
                "Distance to MA30: %{y:.0f}<br>"
                "Distance to SARS-2: %{customdata[2]:.0f}<br>"
                "AA: %{customdata[0]}<br>"
                "NT: %{customdata[1]}<extra></extra>"
            ),
        )
    )

    # Add invisible traces for the legend.
    for name, color, count in (
        ("Alanine", SARS2_COLOR, alanine_count),
        ("Valine", MA30_COLOR, valine_count),
    ):
        fig.add_trace(
            go.Scatter(
                x=[None],
                y=[None],
                mode="markers",
                name=f"{name} ({count:,})",
                marker=dict(color=color, size=DOT_SIZE),
                showlegend=True,
            )
        )


def add_dots_scatter_2(
    fig: go.Figure,
    df: pl.DataFrame,
    y_column: str,
    row: int = 1,
    col: int = 1,
    add_legend: bool = True,
) -> None:
    valine_count = (df["Color"] == MA30_COLOR).sum()
    alanine_count = (df["Color"] == SARS2_COLOR).sum()

    fig.add_trace(
        go.Scatter(
            x=df[DATE_COL],
            y=df[y_column],
            mode="markers",
            showlegend=False,
            marker=dict(color=df["Color"], size=DOT_SIZE / 2),
            customdata=df.select([AA_COL, NT_COL, SARS2_DIST_COL]).to_numpy(),
            hovertemplate=(
                "Date: %{x}<br>"
                "Distance to MA30: %{y:.0f}<br>"
                "Distance to SARS-2: %{customdata[2]:.0f}<br>"
                "AA: %{customdata[0]}<br>"
                "NT: %{customdata[1]}<extra></extra>"
            ),
        ),
        row=row,
        col=col,
    )

    if add_legend:
        # Add invisible traces for the legend.
        for name, color, count in (
            ("Alanine", SARS2_COLOR, alanine_count),
            ("Valine", MA30_COLOR, valine_count),
        ):
            fig.add_trace(
                go.Scatter(
                    x=[None],
                    y=[None],
                    mode="markers",
                    name=f"{name} ({count:,})",
                    marker=dict(color=color, size=DOT_SIZE),
                    showlegend=True,
                ),
                row=row,
                col=col,
            )


def plot_3(
    df: pl.DataFrame,
    output_filename: Path,
    image_width: int,
    image_height: int,
    margin_top: int,
) -> None:
    fig = go.Figure()

    add_dots_3(fig, df)

    fig.update_layout(
        xaxis_title="Date",
        hovermode="closest",
        legend=dict(
            orientation="v",
            yanchor="top",
            y=1,
            xanchor="left",
            x=1.02,
            font=dict(size=LEGEND_ITEM_FONTSIZE),
            title=dict(
                text="FCS third AA (count)",
                font=dict(
                    size=AXIS_TITLE_FONTSIZE,
                ),
            ),
        ),
        margin=dict(l=50, r=50, t=margin_top, b=50, pad=0),
        plot_bgcolor="white",
        paper_bgcolor="white",
        xaxis=dict(
            # rangemode='tozero',
            # range=[0, None],
            # range=[min_date, max_date],
            # gridwidth=1.5,
            # gridcolor="#BBB",
            # griddash="dot",
            showgrid=False,
            showline=True,
            linewidth=1,
            linecolor="black",
            mirror=True,
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
        ),
        yaxis=dict(
            # range=[0, None],
            # mirror=True,
            showgrid=True,
            gridcolor="#DDD",
            dtick=1,
            showline=True,
            linewidth=1,
            linecolor="black",
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
        ),
        yaxis2=dict(
            title="FCS nt distance to<br>Wuhan 3rd codon",
            overlaying="y",
            side="right",
            tickmode="array",
            range=(0, 1),
            matches="y",
            tickvals=[1, 2],
            ticktext=["1", "0"],
            showgrid=False,
            linewidth=1,
            linecolor="black",
            showticklabels=True,
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
        ),
    )

    if fig.layout.yaxis.range:
        fig.update_layout(yaxis2_range=fig.layout.yaxis.range)

    if output_filename.name.endswith(".html"):
        fig.write_html(output_filename)
    else:
        fig.write_image(output_filename, width=image_width, height=image_height)

    print(f"Wrote plot to {str(output_filename)!r}.", file=sys.stderr)


def plot_12(
    df: pl.DataFrame,
    output_filename: Path,
    image_width: int,
    image_height: int,
    margin_top: int,
) -> None:
    fig = go.Figure()

    add_dots_12(fig, df)

    fig.update_layout(
        xaxis_title="Date",
        hovermode="closest",
        legend=dict(
            orientation="v",
            yanchor="top",
            y=1,
            xanchor="left",
            x=1.02,
            font=dict(size=LEGEND_ITEM_FONTSIZE),
            title=dict(
                text="FCS third AA (count)",
                font=dict(
                    size=LEGEND_TITLE_FONTSIZE,
                ),
            ),
        ),
        margin=dict(l=50, r=50, t=margin_top, b=50, pad=0),
        plot_bgcolor="white",
        paper_bgcolor="white",
        xaxis=dict(
            # rangemode='tozero',
            # range=[0, None],
            # range=[min_date, max_date],
            # gridwidth=1.5,
            # gridcolor="#BBB",
            # griddash="dot",
            showgrid=False,
            showline=True,
            linewidth=1,
            linecolor="black",
            mirror=True,
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
        ),
        yaxis=dict(
            # range=[0, None],
            # mirror=True,
            showgrid=True,
            gridcolor="#DDD",
            dtick=1,
            showline=True,
            linewidth=1,
            linecolor="black",
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
        ),
        yaxis2=dict(
            title="FCS nt<br>distance<br>to Wuhan",
            overlaying="y",
            side="right",
            tickmode="array",
            range=(4, 6),
            matches="y",
            tickvals=[4, 5, 6],
            ticktext=["1", "0", "1"],
            showgrid=False,
            linewidth=1,
            linecolor="black",
            showticklabels=True,
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
        ),
    )

    if fig.layout.yaxis.range:
        fig.update_layout(yaxis2_range=fig.layout.yaxis.range)

    if output_filename.name.endswith(".html"):
        fig.write_html(output_filename)
    else:
        fig.write_image(output_filename, width=image_width, height=image_height)

    print(f"Wrote plot to {str(output_filename)!r}.", file=sys.stderr)


def plot_scatter_1(
    df: pl.DataFrame,
    output_filename: Path,
    image_width: int,
    image_height: int,
    margin_top: int,
) -> None:
    fig = go.Figure()

    add_dots_scatter_1(fig, df)

    fig.update_layout(
        yaxis_title="FCS nt distance to MA30",
        xaxis_title="FCS nt distance to Wuhan",
        hovermode="closest",
        legend=dict(
            orientation="v",
            yanchor="top",
            y=1,
            xanchor="left",
            x=1.02,
            font=dict(size=LEGEND_ITEM_FONTSIZE),
            title=dict(
                text="S:684 (count)",
                font=dict(
                    size=LEGEND_TITLE_FONTSIZE,
                ),
            ),
        ),
        margin=dict(l=50, r=50, t=margin_top, b=50, pad=0),
        plot_bgcolor="white",
        paper_bgcolor="white",
        xaxis=dict(
            # rangemode='tozero',
            # range=[0, None],
            # range=[min_date, max_date],
            # gridwidth=1.5,
            # gridcolor="#BBB",
            # griddash="dot",
            showgrid=False,
            showline=True,
            linewidth=1,
            linecolor="black",
            mirror=True,
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
            tickvals=(0.0, 1.0),
        ),
        yaxis=dict(
            range=[0, 6.5],
            showgrid=True,
            gridcolor="#DDD",
            dtick=1,
            showline=True,
            linewidth=1,
            linecolor="black",
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
        ),
    )

    if output_filename.name.endswith(".html"):
        fig.write_html(output_filename)
    else:
        fig.write_image(output_filename, width=image_width, height=image_height)

    print(f"Wrote scatter plot to {str(output_filename)!r}.", file=sys.stderr)


def plot_scatter_2(
    df: pl.DataFrame,
    output_filename: Path,
    image_width: int,
    image_height: int,
    margin_top: int,
) -> None:
    fig = make_subplots(rows=1, cols=2)

    add_dots_scatter_2(fig, df, SARS2_DIST_COL, col=1)
    add_dots_scatter_2(fig, df, MA30_DIST_COL, col=2, add_legend=False)

    for col in 1, 2:
        fig.update_xaxes(
            title="Date",
            row=1,
            col=col,
            # rangemode='tozero',
            # range=[0, None],
            # range=[min_date, max_date],
            # gridwidth=1.5,
            # gridcolor="#BBB",
            # griddash="dot",
            showgrid=False,
            showline=True,
            linewidth=1,
            linecolor="black",
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
        )

    for col, what in ((1, "Wuhan"), (2, "MA30")):
        fig.update_yaxes(
            title=f"FCS nt distance to {what}",
            row=1,
            col=col,
            zeroline=True,
            zerolinecolor="#DDD",
            zerolinewidth=1,
            range=[-0.5, 6.5],
            showgrid=True,
            gridcolor="#DDD",
            dtick=1,
            showline=True,
            linewidth=1,
            linecolor="black",
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
        )

    fig.update_layout(
        hovermode="closest",
        legend=dict(
            orientation="v",
            yanchor="top",
            y=1,
            xanchor="left",
            x=1.02,
            font=dict(size=LEGEND_ITEM_FONTSIZE),
            title=dict(
                text="S:684 (count)",
                font=dict(
                    size=LEGEND_TITLE_FONTSIZE,
                ),
            ),
        ),
        margin=dict(l=50, r=50, t=margin_top, b=50, pad=0),
        plot_bgcolor="white",
        paper_bgcolor="white",
    )

    if output_filename.name.endswith(".html"):
        fig.write_html(output_filename)
    else:
        fig.write_image(output_filename, width=image_width, height=image_height)

    print(f"Wrote scatter plot to {str(output_filename)!r}.", file=sys.stderr)


def jitter_date(df: pl.DataFrame) -> pl.DataFrame:
    random_hours = np.random.uniform(-DAY_JITTER, DAY_JITTER, size=len(df))

    return df.with_columns(
        (
            pl.col(DATE_COL).cast(pl.Datetime) + pl.duration(hours=pl.lit(random_hours))
        ).alias(JITTERED_DATE_COL)
    )


def jitter_distance_12(df) -> pl.DataFrame:
    """
    Add distance jitter. Note that we only add it to the MA30 distance column, since
    it's the MA30 distance that we plot on the Y axis on the plot.
    """
    jitter = np.random.uniform(-DISTANCE_JITTER, DISTANCE_JITTER, len(df))

    df = df.with_columns(
        pl.when(pl.col(MA30_DIST_COL) > 4)
        .then(pl.col(MA30_DIST_COL).cast(pl.Float64) + pl.lit(jitter))
        .otherwise(pl.col(MA30_DIST_COL).cast(pl.Float64))
        .alias(MA30_DIST_COL)
    )

    df = df.with_columns(
        pl.when(pl.col(MA30_CODON3_DIST_COL) > 1)
        .then(pl.col(MA30_CODON3_DIST_COL).cast(pl.Float64) + pl.lit(jitter))
        .otherwise(pl.col(MA30_CODON3_DIST_COL).cast(pl.Float64))
        .alias(MA30_CODON3_DIST_COL)
    )

    return df


def jitter_distance_scatter_1(df) -> pl.DataFrame:
    """
    Add (different) distance jitter to both MA30_DIST_COL and SARS2_DIST_COL.
    """
    jitter = np.random.uniform(-3.0 * DISTANCE_JITTER, 3.0 * DISTANCE_JITTER, len(df))

    df = df.with_columns(
        pl.when(pl.col(MA30_DIST_COL) > 4)
        .then(pl.col(MA30_DIST_COL).cast(pl.Float64) + pl.lit(jitter))
        .otherwise(pl.col(MA30_DIST_COL).cast(pl.Float64))
        .alias(MA30_DIST_COL)
    )

    jitter = np.random.uniform(0.0, 5 * DISTANCE_JITTER, len(df))

    df = df.with_columns(
        pl.col(SARS2_DIST_COL).cast(pl.Float64) + pl.lit(jitter).alias(SARS2_DIST_COL)
    )

    return df


def jitter_distance_scatter_2(df) -> pl.DataFrame:
    """
    Add (identical) distance jitter to both MA30_DIST_COL and SARS2_DIST_COL.
    """
    jitter = np.random.uniform(-1.5 * DISTANCE_JITTER, 1.5 * DISTANCE_JITTER, len(df))

    df = df.with_columns(
        pl.col(MA30_DIST_COL).cast(pl.Float64) + pl.lit(jitter).alias(MA30_DIST_COL)
    )

    df = df.with_columns(
        pl.col(SARS2_DIST_COL).cast(pl.Float64) + pl.lit(jitter).alias(SARS2_DIST_COL)
    )

    return df


def dist(a: str, b: str) -> int:
    if len(a) != len(b):
        raise ValueError(f"WTF!? len({a!r}) != len({b!r})")
    return sum(x != y for x, y in zip(a, b, strict=True))


def summarize_sequences(df: pl.DataFrame, rna: bool = True) -> pl.DataFrame:
    rows = []
    sequence_counts = Counter(df[NT_COL])
    for sequence, count in sequence_counts.items():
        ma30_dist = dist(sequence, MA30_NT)
        sars2_dist = dist(sequence, SARS2_NT)
        codon_3 = sequence[6:9]
        ma30_codon_dist = dist(codon_3, MA30_CODON3)
        sars2_codon_dist = dist(codon_3, SARS2_CODON3)
        aa = translate(sequence)
        rows.append(
            (
                sequence.replace("T", "U") if rna else sequence,
                aa,
                count,
                ma30_dist,
                sars2_dist,
                # MA30_CODON3,
                # SARS2_CODON3,
                codon_3.replace("T", "U"),
                ma30_codon_dist,
                sars2_codon_dist,
            )
        )

    return pl.DataFrame(
        rows,
        schema=(
            "NT",
            "AA",
            "Count",
            "MA30 dist",
            "Wuhan dist",
            # "MA30 3rd codon",
            # "SARS-2 3rd codon",
            "3rd codon",
            "MA30 3rd codon dist",
            "Wuhan 3rd codon dist",
        ),
        orient="row",
    )


def distance_table_3(df: pl.DataFrame) -> pl.DataFrame:
    ma30_distances = []
    sars2_distances = []
    counts = []

    print(f"MA30   codon = {MA30_CODON3} ({translate(MA30_CODON3)})")
    print(f"SARS-2 codon = {SARS2_CODON3} ({translate(SARS2_CODON3)})")
    print(f"Distance between them = {dist(MA30_CODON3, SARS2_CODON3)}")

    for ma30_distance in sorted(df[MA30_CODON3_DIST_COL].unique()):
        for sars2_distance in sorted(df[SARS2_CODON3_DIST_COL].unique()):
            filtered = df.filter(
                (pl.col(MA30_CODON3_DIST_COL) == ma30_distance)
                & (pl.col(SARS2_CODON3_DIST_COL) == sars2_distance)
            )

            ma30_distances.append(ma30_distance)
            sars2_distances.append(sars2_distance)
            counts.append(len(filtered))

            valines = filtered.filter(pl.col(AA_3_COL) == "V")
            if len(valines):
                print(
                    f"Found {len(valines)} valine sequences at distance "
                    f"{ma30_distance} from MA30 3rd codon and {sars2_distance} from "
                    "SARS-2 3rd codon:"
                )
                for i, row in enumerate(valines.iter_rows(named=True), start=1):
                    print(f"  Valine sequence {i}:")
                    print(f"    ID: {row['ID']}")
                    print(f"    Date: {row['Date']}")
                    print(f"    Country: {row['Country']}")
                    print(f"    12 nt FCS: {row[NT_COL]}")
                    print(
                        f"    3rd codon: {row[NT_CODON3_COL]} "
                        f"({translate(row[NT_CODON3_COL])})"
                    )

    result = pl.DataFrame(
        {
            MA30_CODON3_DIST_COL: ma30_distances,
            SARS2_CODON3_DIST_COL: sars2_distances,
            "Count": counts,
        }
    )

    return result.pivot(
        values="Count", index=MA30_CODON3_DIST_COL, columns=SARS2_CODON3_DIST_COL
    )


def distance_table_12(df: pl.DataFrame) -> pl.DataFrame:
    ma30_distances = []
    sars2_distances = []
    counts = []

    for ma30_distance in sorted(df[MA30_DIST_COL].unique()):
        for sars2_distance in sorted(df[SARS2_DIST_COL].unique()):
            count = len(
                df.filter(
                    (pl.col(MA30_DIST_COL) == ma30_distance)
                    & (pl.col(SARS2_DIST_COL) == sars2_distance)
                )
            )
            ma30_distances.append(ma30_distance)
            sars2_distances.append(sars2_distance)
            counts.append(count)

    result = pl.DataFrame(
        {
            MA30_DIST_COL: ma30_distances,
            SARS2_DIST_COL: sars2_distances,
            "Count": counts,
        }
    )

    return result.pivot(values="Count", index=MA30_DIST_COL, columns=SARS2_DIST_COL)


def sanity_check_and_summarise(df: pl.DataFrame, until: str) -> None:
    # Verify that all distances are as expected. It is important that we check this
    # because these values will be used to make the second y axis in the plots.
    assert set(df[MA30_DIST_COL].unique()) == {4, 5, 6}
    assert set(df[SARS2_DIST_COL].unique()) == {0, 1}

    assert set(df[MA30_CODON3_DIST_COL].unique()) == {1, 2}
    assert set(df[SARS2_CODON3_DIST_COL].unique()) == {0, 1}

    print(f"There were {len(df):,} sequences through {until}.")

    valine_count = (df["Color"] == MA30_COLOR).sum()
    alanine_count = (df["Color"] == SARS2_COLOR).sum()

    # Make sure there are no AAs other than valine and alanine. Note that this will fail
    # for a sequence from March 29 if the plotting date is ever extended that far.
    # That's the first date which has a non-V non-A amino acid.
    assert len(df) == valine_count + alanine_count

    print(
        f"There are {valine_count} sequences with valine and {alanine_count} "
        "with alanine."
    )

    print(f"MA30 and SARS-2 are {dist(MA30_NT, SARS2_NT)} nt apart:")

    print("      M S")
    for i, (a, b) in enumerate(zip(MA30_NT, SARS2_NT, strict=True), start=1):
        eq = "." if a == b else "!"
        print(f"  {i:2d}: {a} {b} {eq}")

    n_wuhan_distance_one = len(df.filter(pl.col(SARS2_DIST_COL) == 1))
    assert n_wuhan_distance_one == 28
    print(f"There were {n_wuhan_distance_one} sequences of distance 1 from Wuhan.")

    n_ma30_distance_four_or_six = len(df.filter(pl.col(MA30_DIST_COL).is_in((4, 6))))
    assert n_ma30_distance_four_or_six == 21

    print(
        f"There were {n_ma30_distance_four_or_six} sequences of distance 4 or 6 "
        "from MA30.",
    )

    n_valine = len(df.filter(pl.col(AA_COL).str.slice(2, 1) == "V"))
    print(f"There were {n_valine} sequences with a valine.")


def add_columns(df: pl.DataFrame) -> pl.DataFrame:
    # The fcs.tsv file has 18 nt in the NT column. We are only examining the middle 12
    # so we drop the first and last three.
    df = df.with_columns(pl.col(NT_COL).str.slice(3, 12).alias(NT_COL))

    # The fcs.tsv file has 6 aa in the AA column. We are only examining the middle 4 so
    # we drop the first and last.
    df = df.with_columns(pl.col(AA_COL).str.slice(1, 4).alias(AA_COL))

    # Add a column with the distance to MA30.
    assert len(MA30_NT) == 12
    df = df.with_columns(
        pl.col(NT_COL)
        .map_elements(partial(dist, MA30_NT), return_dtype=pl.Int64)
        .alias(MA30_DIST_COL)
    )

    # Add a column with the distance to SARS-2.
    df = df.with_columns(
        pl.col(NT_COL)
        .map_elements(partial(dist, SARS2_NT), return_dtype=pl.Int64)
        .alias(SARS2_DIST_COL)
    )

    # Add a column with the 3rd codon.
    df = df.with_columns(pl.col(NT_COL).str.slice(6, 3).alias(NT_CODON3_COL))

    # Add a column with the 3rd AA.
    df = df.with_columns(
        pl.col(NT_CODON3_COL)
        .map_elements(translate, return_dtype=pl.String)
        .alias(AA_3_COL)
    )

    # Add a column with the distance to the MA30 3rd codon.
    df = df.with_columns(
        pl.col(NT_CODON3_COL)
        .map_elements(partial(dist, MA30_CODON3), return_dtype=pl.Int64)
        .alias(MA30_CODON3_DIST_COL)
    )

    # Add a column with the distance to the SARS-2 3rd codon.
    df = df.with_columns(
        pl.col(NT_CODON3_COL)
        .map_elements(partial(dist, SARS2_CODON3), return_dtype=pl.Int64)
        .alias(SARS2_CODON3_DIST_COL)
    )

    # Add a column with color, based on the 3rd AA.
    df = df.with_columns(
        [
            pl.when(pl.col(AA_COL).str.slice(2, 1) == "V")
            .then(pl.lit(MA30_COLOR))
            .when(pl.col(AA_COL).str.slice(2, 1) == "A")
            .then(pl.lit(SARS2_COLOR))
            .otherwise(pl.lit("gray"))
            .alias("Color")
        ]
    )

    # There shouldn't be any non-V non-A 3rd AAs.
    x = df.filter(pl.col("Color") == "gray")

    if len(x):
        print(f"There are {len(x)} gray seqs.", file=sys.stderr)
        print_entire_df(x, fp=sys.stderr, width=150)

    return df


def main() -> None:
    """
    Examine the FCS nt sequences for a bunch of SARS-CoV-2 sequences.
    """
    args = get_args()

    for path in (
        args.output_file_3,
        args.output_file_12,
        args.output_file_scatter_1,
        args.output_file_scatter_2,
    ):
        if path and path.exists() and not args.force:
            sys.exit(
                f"The output file {str(path)!r} already exists. "
                "Use --force to overwrite it."
            )

    until = date(*map(int, args.until.split("-")))

    with open(args.input_file) as fp:
        df = read_data(fp).filter(
            (pl.col(DATE_COL) <= until)
            & (pl.col("Species") == "human")
            & (pl.col("4-AA-OK") == 1)
        )

    df = add_columns(df)

    sanity_check_and_summarise(df, args.until)

    print_entire_df(distance_table_3(df))
    print_entire_df(distance_table_12(df))
    summary = summarize_sequences(df, args.rna)
    print_entire_df(summary)

    if summary_file := args.nt_distance_summary_file:
        summary.write_excel(summary_file)
        print(f"Wrote distance summary to {str(summary_file)!r}.", file=sys.stderr)

    if args.output_file_3:
        # Need to add some scatter.
        plot_3(
            df,
            args.output_file_3,
            args.image_width,
            args.image_height,
            args.margin_top,
        )

    if args.output_file_12:
        df_12 = jitter_distance_12(jitter_date(df.sort(DATE_COL)))
        plot_12(
            df_12,
            args.output_file_12,
            args.image_width,
            args.image_height,
            args.margin_top,
        )

    if args.output_file_scatter_1:
        df_scatter = jitter_distance_scatter_1(df)
        plot_scatter_1(
            df_scatter,
            args.output_file_scatter_1,
            args.image_width,
            args.image_height,
            args.margin_top,
        )

    if args.output_file_scatter_2:
        df_scatter = jitter_distance_scatter_2(df)
        plot_scatter_2(
            df_scatter,
            args.output_file_scatter_2,
            args.image_width,
            args.image_height,
            args.margin_top,
        )


if __name__ == "__main__":
    main()
