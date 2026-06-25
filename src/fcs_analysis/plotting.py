import plotly.graph_objects as go
import datetime
from functools import partial
from collections import defaultdict

from fcs_analysis.utils import convert_date

TITLE_FONTSIZE = 22
TICK_FONTSIZE = 18
AXIS_TITLE_FONTSIZE = 18
LEGEND_TITLE_FONTSIZE = 17
LEGEND_ITEM_FONTSIZE = 15
LEGEND_DOT_SIZE = 12
VARIANT_FONTSIZE = 12


def add_aa_legend(
    fig: go.Figure,
    legend_name: str | None,
    color_dict: dict[str, str],
    globally_frequent_aas: set[str],
    country_aa_counts: dict[str, int],
    row: int,
    show_other: bool,
    other_category_name: str,
) -> int:
    def key(aa):
        return (
            (1, 0, aa) if aa == other_category_name else (0, -country_aa_counts[aa], aa)
        )

    aas = list(country_aa_counts)

    other_count = 0

    for aa, count in country_aa_counts.items():
        if aa not in globally_frequent_aas:
            assert count
            other_count += count

    if show_other and other_count:
        aas.append(other_category_name)

    for aa in sorted(aas, key=key, reverse=True):
        if aa not in globally_frequent_aas and aa != other_category_name:
            continue
        color = color_dict[aa]
        count = other_count if aa == other_category_name else country_aa_counts[aa]
        fig.add_trace(
            go.Scatter(
                x=[None],
                y=[None],
                mode="markers",
                marker=dict(size=LEGEND_DOT_SIZE, color=color),
                showlegend=True,
                name=f"{aa} ({count:,})",
                legendgroup=legend_name,
                legendgrouptitle_text=legend_name,
            ),
            row=row,
            col=1,
        )

    return other_count


def add_date_rectangle(
    fig: go.Figure,
    y_min: float,
    y_max: float,
    start: datetime.date,
    stop: datetime.date,
    color: str = "lightblue",
    opacity: float = 0.25,
    name: str = "",
    normalize: bool = False,
    row: int | None = None,
):
    """
    Add a colored rectangle (vertical band) to a Plotly figure between two dates.
    """

    fig.add_shape(
        type="rect",
        x0=start,
        y0=0.0 if normalize else y_min,
        x1=stop,
        y1=y_max,
        fillcolor=color,
        opacity=opacity,
        line=dict(width=0),
        layer="below",
        row=row,
        col=None if row is None else 1,
    )

    # Add the (variant) name, if any.
    if name:
        fig.add_annotation(
            x=start,
            y=0.98,
            yref="y domain",
            text=name,
            showarrow=False,
            row=row,
            col=None if row is None else 1,
            xanchor="left",
                font=dict(
                    size=VARIANT_FONTSIZE,
                    # family="Arial"
                ),
        )


def add_sars2_variants(
    fig: go.Figure,
    y_min: float,
    y_max: float,
    normalize: bool,
    row: None | int = None,
    opacity: float = 0.25,
    min_date: None | datetime.date = None,
    max_date: None | datetime.date = None,
    monochrome: bool = False,
) -> None:
    """
    Add colored rectangles to highlight which variant was present when.
    """
    if monochrome:
        colors = (
            # "#E0E0E0",
            "#FFF",  # White
            "#F2F2F2",
        )
    else:
        colors = (
            "#1f77b4",  # Blue
            "#ff7f0e",  # Orange
            "#2ca02c",  # Green
            "#d62728",  # Red
            "#9467bd",  # Purple
            "#8c564b",  # Brown
            "#e377c2",  # Pink
            "#7f7f7f",  # Gray
            "#bcbd22",  # Olive
            "#17becf",  # Cyan
            "#aec7e8",  # Light Blue
            "#ffbb78",  # Light Orange
            "#98df8a",  # Light Green
            "#ff9896",  # Light Red
            "#c5b0d5",  # Light Purple
            "#c49c94",  # Light Brown
            "#f7b6d3",  # Light Pink
            "#c7c7c7",  # Light Gray
            "#dbdb8d",  # Light Olive
            "#9edae5",  # Light Cyan
        )

    variant_data = (
        # ("2019-01-30", "2020-03-01", "WT"),
        ("2019-12-24", "2020-03-01", "WT"),
        ("2020-03-02", "2020-09-01", "D614G"),
        ("2020-09-02", "2021-05-01", "Alpha"),
        ("2021-05-02", "2021-12-01", "Delta"),
        ("2021-12-02", "2022-03-01", "BA.1"),
        ("2022-03-02", "2022-06-01", "BA.2"),
        ("2022-06-02", "2022-10-01", "BA.4/5"),
        ("2022-10-02", "2022-12-31", "BQ.1"),
        ("2023-01-01", "2023-08-01", "XBB.1.5"),
        ("2023-08-02", "2023-11-01", "EG.5"),
        ("2023-11-02", "2025-06-30", "JN.1"),
    )

    add = partial(
        add_date_rectangle,
        fig=fig,
        y_min=y_min,
        y_max=y_max,
        opacity=opacity,
        normalize=normalize,
        row=row,
    )

    n_colors = len(colors)

    for index, (start, stop, variant) in enumerate(reversed(variant_data)):
        start = convert_date(start)
        stop = convert_date(stop)
        if (min_date is None or min_date < stop) and (
            max_date is None or max_date > start
        ):
            if min_date:
                start = max(min_date, start)
            add(start=start, stop=stop, color=colors[index % n_colors], name=variant)


def get_max_stack_height(fig: go.Figure) -> float:
    """Get the maximum stack height from a stacked bar chart"""
    stack_totals = defaultdict(float)

    for trace in fig.data:
        if hasattr(trace, "y") and hasattr(trace, "x") and trace.y is not None:
            # Handle case where x and y might be different lengths
            for i in range(min(len(trace.x), len(trace.y))):
                x_val = trace.x[i]
                y_val = trace.y[i] if trace.y[i] is not None else 0
                stack_totals[x_val] += y_val

    return max(stack_totals.values()) if stack_totals else 0


def get_max_stack_height_subplots(fig):
    """Get maximum stack height across all subplots"""
    # Group traces by subplot
    subplot_data = defaultdict(list)

    for trace in fig.data:
        # Get subplot info (xaxis, yaxis tell us which subplot)
        xaxis = getattr(trace, "xaxis", "x")
        yaxis = getattr(trace, "yaxis", "y")
        subplot_key = (xaxis, yaxis)
        subplot_data[subplot_key].append(trace)

    max_heights = []

    # Calculate max stack height for each subplot
    for subplot_key, traces in subplot_data.items():
        stack_totals = defaultdict(float)

        for trace in traces:
            if hasattr(trace, "y") and hasattr(trace, "x") and trace.y is not None:
                for i in range(min(len(trace.x), len(trace.y))):
                    x_val = trace.x[i]
                    y_val = trace.y[i] if trace.y[i] is not None else 0
                    stack_totals[x_val] += y_val

        if stack_totals:
            max_heights.append(max(stack_totals.values()))

    return max(max_heights) if max_heights else 0


def get_max_stack_height_per_subplot(fig):
    """Get maximum stack height for each subplot separately"""
    subplot_data = defaultdict(list)

    for trace in fig.data:
        xaxis = getattr(trace, "xaxis", "x")
        yaxis = getattr(trace, "yaxis", "y")
        subplot_key = (xaxis, yaxis)
        subplot_data[subplot_key].append(trace)

    subplot_max_heights = {}

    for subplot_key, traces in subplot_data.items():
        stack_totals = defaultdict(float)

        for trace in traces:
            if hasattr(trace, "y") and hasattr(trace, "x") and trace.y is not None:
                for i in range(min(len(trace.x), len(trace.y))):
                    x_val = trace.x[i]
                    y_val = trace.y[i] if trace.y[i] is not None else 0
                    stack_totals[x_val] += y_val

        if stack_totals:
            subplot_max_heights[subplot_key] = max(stack_totals.values())
        else:
            subplot_max_heights[subplot_key] = 0

    return subplot_max_heights
