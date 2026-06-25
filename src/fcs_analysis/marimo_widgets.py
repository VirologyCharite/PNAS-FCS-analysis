import polars as pl
import marimo as mo

from fcs_analysis.data import get_countries


def make_country_dropdown(df: pl.DataFrame) -> mo.ui.dropdown:
    countries = get_countries(df)

    return mo.ui.dropdown(
        options=countries,
        value=countries[0] if countries else None,
        label="Select Country:",
    )


frequency_slider = mo.ui.slider(
    start=1, stop=5000, value=500, label="Minimum frequency for 'Other' grouping:"
)

display_frequency_slider = mo.ui.slider(
    start=1, stop=100, value=5, label="Minimum occurrences to display sequence:"
)

filter_mode_radio = mo.ui.radio(
    options={
        "group_other": "Group infrequent as 'Other'",
        "hide_infrequent": "Hide infrequent sequences",
        "strict_filter": "Only show sequences above display threshold",
    },
    value="group_other",
    label="Filtering mode:",
)

time_bin_radio = mo.ui.radio(
    options=["month", "quarter", "year"], value="month", label="Time binning:"
)
