import sys
from itertools import repeat

import plotly.graph_objects as go
import polars as pl
from plotly.subplots import make_subplots

from fcs_analysis.colors import generate_aa_color_dict
from fcs_analysis.data import get_frequent_aas, make_time_counts
from fcs_analysis.plotting import (
    LEGEND_ITEM_FONTSIZE,
    LEGEND_TITLE_FONTSIZE,
    TICK_FONTSIZE,
    TITLE_FONTSIZE,
    AXIS_TITLE_FONTSIZE,
    add_aa_legend,
    add_sars2_variants,
    get_max_stack_height_per_subplot,
    get_max_stack_height_subplots,
)


def create_stacked_histogram(
    fig: go.Figure,
    row: int,
    df: pl.DataFrame,
    countries: set[str],
    legend_name: str | None,
    color_dict: dict[str, str],
    globally_frequent_aas: set[str],
    time_bin: str = "month",
    show_other: bool = True,
    other_category_name: str = "Other",
    valine_only: bool = False,
    normalize: bool = False,
) -> int:
    """
    Create a stacked histogram plot over time for amino acid sequences
    """
    country_df = df.filter(pl.col("Country").is_in(countries))
    time_bin_column_name = "time_bin"
    aa_group_column_name = "aa_group"
    frequency_column_name = "frequency"
    count_column_name = "count"

    time_counts = make_time_counts(
        df=country_df,
        globally_frequent_aas=globally_frequent_aas,
        time_bin=time_bin,
        time_bin_column_name=time_bin_column_name,
        aa_group_column_name=aa_group_column_name,
        frequency_column_name=frequency_column_name,
        count_column_name=count_column_name,
        add_other=True,
        other_category_name=other_category_name,
        valine_only=valine_only,
        normalize=normalize,
    )

    # Convert to pandas for easier plotting with Plotly, and pivot to get AA sequences
    # as columns.
    pivot_df = (
        time_counts.to_pandas()
        .pivot(
            index=time_bin_column_name,
            columns=aa_group_column_name,
            values=frequency_column_name if normalize else count_column_name,
        )
        .fillna(0)
    )

    # print("pivot_df")
    # print(pivot_df)

    # print("Columns in pivot_df:", pivot_df.columns.tolist())
    # print("Pivot df shape:", pivot_df.shape)
    # print("Column sums:")
    #
    # for col in pivot_df.columns:
    #     print(f"  {col}: {pivot_df[col].sum()}")

    # Add bars for each AA sequence
    for aa in pivot_df.columns:
        # color_dict = generate_aa_color_dict(pivot_df.columns.tolist())
        # color = color_dict[aa]
        # total_count = int(pivot_df[aa].sum())
        # legend_name = f"{aa} ({total_count:,})"

        fig.add_trace(
            go.Bar(
                x=pivot_df.index,
                y=pivot_df[aa],
                name=aa,
                marker_color=color_dict[aa],
                showlegend=False,
            ),
            row=row,
            col=1,
        )

    fig.update_xaxes(title_text="Date", row=row, col=1)
    fig.update_yaxes(
        title_text="Frequency (%)" if normalize else "Count", row=row, col=1
    )

    aa_counts = dict(
        country_df.group_by("AA")
        .agg(pl.len().alias("total_count"))
        .select(["AA", "total_count"])
        .rows()
    )

    other_count = add_aa_legend(
        fig,
        legend_name,
        color_dict,
        globally_frequent_aas,
        aa_counts,
        row=row,
        show_other=show_other,
        other_category_name=other_category_name,
    )

    return other_count


def make_figure(
    df: pl.DataFrame,
    country_counts: dict[str, int],
    all_countries: list[str],
    combined: bool,
    countries: list[str],
    global_: bool,
    min_frequency: int,
    valine_only: bool,
    time_bin: str,
    show_other: bool,
    other_category_name: str,
    normalize: bool,
    title: str | None,
    equalize_heights: bool,
    add_global_title: bool,
    global_legend_title: str,
    margin_top: int = 150,
    monochrome_variants: bool = False,
    opacity: float = 1.0,
) -> tuple[go.Figure, int]:
    subplot_titles = [f"{c} ({country_counts[c]:,} sequences)" for c in countries]

    # Do we add a combined plot?
    if combined:
        if len(countries) > 1:
            add_combined = True
        else:
            print(
                "You specified --combined but only gave one country. "
                "No combined plot will be made as it would be identical "
                "to that of the single country.",
                file=sys.stderr,
            )
            add_combined = False
    else:
        add_combined = False

    if add_combined:
        combined_total = 0
        for c in countries:
            combined_total += country_counts[c]
        subplot_titles.append(f"Combined ({combined_total:,})")

    add_global = global_
    if add_global:
        if add_global_title:
            subplot_titles.append(f"Global ({sum(country_counts.values()):,})")
        else:
            subplot_titles.append("")

    n_rows = len(countries) + add_combined + add_global

    figure = make_subplots(
        rows=n_rows,
        cols=1,
        subplot_titles=subplot_titles,
        vertical_spacing=0.04,
    )

    frequent_aas = get_frequent_aas(
        df, countries or all_countries, min_frequency, valine_only
    )
    color_dict = generate_aa_color_dict(list(frequent_aas) + [other_category_name])

    # The 'country' in the following tuples will be the title of the legend group.
    country_sets = [({country}, country) for country in countries]
    if add_combined:
        country_sets.append((set(countries), "Combined"))
    if add_global:
        country_sets.append((set(all_countries), global_legend_title))

    add_legend_group_names = len(country_sets) > 1

    for row, (country_set, legend_name) in enumerate(country_sets, start=1):
        other_count = create_stacked_histogram(
            figure,
            row,
            df=df,
            countries=country_set,
            legend_name=legend_name if add_legend_group_names else None,
            color_dict=color_dict,
            globally_frequent_aas=set(frequent_aas),
            time_bin=time_bin,
            show_other=show_other,
            other_category_name=other_category_name,
            valine_only=valine_only,
            normalize=normalize,
        )

        if not show_other:
            print(
                f"{legend_name!r} legend 'Other' category count = {other_count:,}",
                file=sys.stderr,
            )

    if equalize_heights:
        y_maxes = repeat(get_max_stack_height_subplots(figure))
        strict = False
    else:
        y_maxes = get_max_stack_height_per_subplot(figure).values()
        strict = True

    min_date = df["Date"].min()
    max_date = df["Date"].max()

    for row, y_max in zip(range(n_rows), y_maxes, strict=strict):
        y_max = y_max * 1.15
        add_sars2_variants(
            figure,
            y_min=0.0,
            y_max=y_max,
            normalize=normalize,
            row=row + 1,
            opacity=opacity,
            min_date=min_date,
            max_date=max_date,
            monochrome=monochrome_variants,
        )
        figure.update_yaxes(
            row=row + 1, col=1, range=[0.0 if normalize else 1.0, y_max]
        )

    # Adjust subplot title positions.
    for annotation in figure["layout"]["annotations"]:
        annotation["y"] = annotation["y"] + 0.005

    if title:
        figure.update_layout(
            title={
                "text": title,
                "x": 0.5,
                "xanchor": "center",
                "font": {
                    "size": TITLE_FONTSIZE,
                    "color": "#1f77b4",
                },
            },
        )

    figure.update_layout(
        barmode="stack",
        hovermode="x unified",
        legend=dict(
            orientation="v",
            yanchor="top",
            y=1,
            xanchor="left",
            x=1.02,
            font=dict(size=LEGEND_ITEM_FONTSIZE),
            title=dict(text=global_legend_title, font=dict(size=LEGEND_TITLE_FONTSIZE)),
        ),
        margin=dict(l=50, r=50, t=margin_top, b=50, pad=0),
        xaxis=dict(
            # rangemode='tozero',
            # range=[0, None],
            range=[min_date, max_date],
            showgrid=False,
            # gridwidth=1.5,
            # gridcolor="#BBB",
            # griddash="dot",
            showline=True,
            linewidth=1,
            linecolor="black",
            mirror=True,
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
        ),
        yaxis=dict(
            showgrid=False,
            showline=True,
            linewidth=1,
            linecolor="black",
            mirror=True,
            title_font=dict(size=AXIS_TITLE_FONTSIZE),
            tickfont=dict(size=TICK_FONTSIZE),
        ),
    )

    return figure, n_rows
