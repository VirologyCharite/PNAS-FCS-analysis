import argparse
import sys
from pathlib import Path
import polars as pl

from fcs_analysis.data import read_data, get_countries, get_country_counts
from fcs_analysis.histogram import make_figure


def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create stacked histogram plots of amino acid sequences over time",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        "--input-file",
        help=(
            "Input TSV file with columns: NT, AA, Date, Country, ID. The Makefile "
            "creates this from OUT/fcs-unfiltered.tsv.bz2 using bin/simplify-tsv.py"
        ),
        default="OUT/fcs.tsv",
    )

    parser.add_argument(
        "--output",
        "-o",
        required=True,
        help="Output HTML file (default: aa-plot.html)",
    )

    parser.add_argument(
        "--monochrome-variants",
        action="store_true",
        help="Plot the variant background using grey instead of colours.",
    )

    parser.add_argument(
        "--horizontal-legend",
        action="store_true",
        help=(
            "Make the legend be horizontal below the plot. This currently looks "
            "terrible and will need a lot of fiddling to (possibly) correct."
        ),
    )

    parser.add_argument(
        "--country",
        nargs="+",
        help="Country to analyze (use --list-countries to see options). May be repeated.",
    )

    parser.add_argument(
        "--list-countries",
        action="store_true",
        help="List all available countries and exit.",
    )

    parser.add_argument(
        "--min-freq",
        type=int,
        default=10,
        help='Minimum frequency for AA sequence to not be grouped into "Other" (default: 10)',
    )

    parser.add_argument(
        "--image-width",
        type=int,
        default=1200,
        help="The width of the image to create (if the output format is an image).",
    )

    parser.add_argument(
        "--margin-top",
        type=int,
        default=150,
        help="The number of pixels to leave at the top margin of the figure.",
    )

    parser.add_argument(
        "--image-height",
        type=int,
        default=800,
        help="The height of the image to create (if the output format is an image).",
    )

    parser.add_argument(
        "--image-subplot-height",
        type=int,
        default=400,
        help=(
            "The height of the region subplots. Used if the output format is an image "
            "and there is more than one subplot. If there is only one subplot, this "
            "value is ignored in favour of --image-height"
        ),
    )

    parser.add_argument(
        "--time-bin",
        choices=("month", "quarter", "year"),
        default="month",
        help="Time binning period (default: month)",
    )

    parser.add_argument(
        "--no-other",
        action="store_false",
        dest="show_other",
        help='Hide "Other" category.',
    )

    parser.add_argument(
        "--no-global-title",
        action="store_false",
        dest="add_global_title",
        help="Do not add a title to the subplot of the global numbers.",
    )

    parser.add_argument(
        "--global-legend-title",
        default="Global",
        help="The legend name for the global dataset.",
    )

    parser.add_argument(
        "--normalize",
        action="store_true",
        help="Normalize the histogram bar heights by overall AA count per time period.",
    )

    parser.add_argument(
        "--show",
        action="store_true",
        help="Open the resulting plot in the browser.",
    )

    parser.add_argument(
        "--valine-only",
        "-V",
        action="store_true",
        help="Only show AA sequences that have a Valine at the fourth position.",
    )

    parser.add_argument(
        "--title",
        help="The title for the plot.",
    )

    parser.add_argument(
        "--equalize-heights",
        action="store_true",
        help="Make all subplots have the same height.",
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Print extra output.",
    )

    parser.add_argument(
        "--global",
        action="store_true",
        dest="global_",
        help="Include the global numbers as an additional plot in the figure.",
    )

    parser.add_argument(
        "--combined",
        action="store_true",
        help="Include a plot showing numbers for all given countries combined.",
    )

    parser.add_argument(
        "--separator", default="\t", help="Field separator in input file (default: tab)"
    )

    parser.add_argument(
        "--other-category-name",
        default="Other",
        help=(
            "The name to use for the 'other' category (of FCS sequences that are either "
            "not of interest or do not occur often enough to be shown separately."
        ),
    )

    return parser.parse_args()


def check_countries(all_countries, countries):
    for country in countries:
        if country not in all_countries:
            print(
                f"Country '{country}' not found in data. "
                "Use --list-countries to see available options.",
                file=sys.stderr,
            )
            sys.exit(1)


def list_countries(country_counts: dict[str, int]) -> None:
    def key(c):
        return country_counts[c]

    for country in sorted(country_counts, key=key, reverse=True):
        count = country_counts[country]
        print(f"{country} ({count:,})")


def main():
    args = get_args()

    if not (args.country or args.list_countries or args.global_):
        sys.exit(
            "There is nothing to do. Either specify countries with --country, use "
            "--global to see the worldwide results, or use --list-countries to "
            "see a list of countries."
        )

    input_path = Path(args.input_file)
    if not input_path.exists():
        sys.exit(f"Input file {args.input_file!r} not found.")

    with open(input_path) as fp:
        df = read_data(fp).filter(
            (pl.col("Species") == "human") & (pl.col("6-AA-OK") == 1)
        )

    all_countries = get_countries(df)

    if args.verbose:
        print(
            f"Loaded {df.height} rows with columns: {df.columns}.\n"
            f"Loaded {len(all_countries)} countries. "
        )

    countries = args.country or []
    check_countries(all_countries, countries)
    country_counts = get_country_counts(df, all_countries)

    if args.list_countries:
        list_countries(country_counts)
        sys.exit(0)

    figure, n_rows = make_figure(
        df=df,
        country_counts=country_counts,
        all_countries=all_countries,
        combined=args.combined,
        countries=countries,
        global_=args.global_,
        min_frequency=args.min_freq,
        valine_only=args.valine_only,
        time_bin=args.time_bin,
        show_other=args.show_other,
        other_category_name=args.other_category_name,
        normalize=args.normalize,
        title=args.title,
        equalize_heights=args.equalize_heights,
        add_global_title=args.add_global_title,
        global_legend_title=args.global_legend_title,
        margin_top=args.margin_top,
        monochrome_variants=args.monochrome_variants,
        opacity=1.0,
    )

    if args.horizontal_legend:
        figure.update_layout(
            legend=dict(
                orientation="h",
                yanchor="bottom",
                y=-0.25,  # Position below the plot.
                xanchor="center",
                x=0.5,
                # tracegroupgap=5,  # Inter-item gap in pixels.
                entrywidth=0.15,  # Width per legend entry (in paper coordinates).
                entrywidthmode="fraction",
            )
        )

    output_file = Path(args.output)

    if args.output.endswith(".html"):
        figure.write_html(output_file)
        if args.verbose:
            print(f"Plot saved to: {output_file}")

        if args.show:
            filename = f"file://{output_file.absolute()}"
            try:
                import webbrowser

                webbrowser.open(filename)
            except BaseException:
                print("Could not open browser on {filename!r}: {e}.", file=sys.stderr)
    else:
        if n_rows > 1:
            height = max(args.image_subplot_height * n_rows, args.image_height)
        else:
            height = args.image_height
        figure.write_image(output_file, width=args.image_width, height=height)


if __name__ == "__main__":
    main()
