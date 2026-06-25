import sys
from time import time
import argparse
from ete4 import Tree
import polars as pl
from collections import defaultdict
from typing import Any
from pathlib import Path
from json import dump
import datetime

from dark.utils import pct

from fcs_analysis import UNKNOWN, VALINE_OFFSET
from fcs_analysis.data import read_data, read_gisaid_tree_metadata
from fcs_analysis.utils import count_key, print_entire_df, report
from fcs_analysis.valine_clade import Valine_Clade, print_summaries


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
        "--tree-file",
        required=True,
        help="The Newick global SARS-CoV-2 tree file.",
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Produce verbose output.",
    )

    parser.add_argument(
        "--fcs-file",
        required=True,
        help="The FCS TSV file.",
    )

    parser.add_argument(
        "--valine-ids-file",
        required=True,
        help="The Valine FCS IDs file.",
    )

    parser.add_argument(
        "--tree-metadata-file",
        required=True,
        help=(
            "The GISAID metadata file. This has their accession numbers in it so we "
            "can map them (as found as tip names in the tree file) to sequence IDS."
        ),
    )

    parser.add_argument(
        "--save-subtree-dir",
        help="A directory to save subtree files to.",
    )

    parser.add_argument(
        "--valine-fcs-fraction-threshold",
        type=float,
        default=0.05,
        help=(
            "When a --save-subtree-dir directory name is given, interesting subtrees "
            "will be written to this directory. Subtrees are considered interesting if "
            "they have a sufficient fraction of FCS tips with valine in the 4th AA. "
            "The subtrees to write out are found by ascending to internal nodes from "
            "valine tips until the fraction of valine tips falls below the threshold. "
            "See also the --tip-count-threshold option."
        ),
    )

    parser.add_argument(
        "--valine-fcs-tree-summary-file",
        help=(
            "The file to save a textual description of all valine-containing FCS "
            "subtrees."
        ),
    )

    parser.add_argument(
        "--valine-fcs-tree-json-file",
        help="The file to save JSON details of all valine-containing FCS subtrees.",
    )

    return parser.parse_args()


def find_valine_tip(
    valine_sequence_id: str,
    seq_id_to_gisaid_ids: dict[str, set[str]],
    gisaid_id_to_leaf: dict[str, Tree],
    verbose: bool,
) -> None | Tree:
    # print(f"Processing valine sequence ID {valine_sequence_id!r}.")
    try:
        gisaid_ids = seq_id_to_gisaid_ids[valine_sequence_id]
    except KeyError:
        print(
            f"Could not find GISAID ids for sequence id {valine_sequence_id!r}.",
            file=sys.stderr,
        )
        return

    leaves = set()

    for gisaid_id in gisaid_ids:
        try:
            leaf = gisaid_id_to_leaf[gisaid_id]
        except KeyError:
            # This GISAID id is not in the tree. That's ok, because the tree has only
            # 12M sequences in it, whereas we have about 17M sequences. It's also
            # possible that this sequence id has another GISAID id that is in the tree
            # and which will be found in a later iteration of this loop.
            continue
        else:
            assert leaf not in leaves
            leaves.add(leaf)

    n_leaves = len(leaves)
    if n_leaves == 0:
        if verbose:
            print(
                f"Did not find a GISAID ID for valine sequence {valine_sequence_id!r} in "
                "the tree.",
                file=sys.stderr,
            )
        return
    elif n_leaves > 1:
        # Polytomy.
        #
        # These are multiple leaves for the same accession id (because there can
        # unfortunately be multiple GISAID ids assigned to one accession number).

        # Make sure these leaves all have the same parent (they should if they all have
        # the same sequence - which is unfortunately not the case, but this check does
        # not raise).
        assert len(set(leaf.up for leaf in leaves)) == 1

        leaf_list = list(leaves)

        if verbose:
            names = ", ".join(leaf.name for leaf in leaf_list)
            print(
                f"Found {len(leaves)} leaves for Valine sequence "
                f"{valine_sequence_id!r}: {names}. Removing all but one.",
                file=sys.stderr,
            )

        leaf = leaf_list.pop()
        parent = leaf.up
        list(map(parent.remove_child, leaf_list))
    else:
        leaf = leaves.pop()
        # There must be a parent since we are passed a tip.
        assert leaf.up

    return leaf


def annotate_tree(
    tree: Tree,
    seq_id_metadata: dict[str, tuple[str, str, Any, str]],
    gisaid_id_to_seq_id: dict[str, str],
    valine_sequence_ids: set[str],
) -> tuple[dict[str, int], dict[str, int], dict[str, int], set[datetime.date]]:
    internal_node_count = 0
    aa_counts = defaultdict(int)
    species_counts = defaultdict(int)
    country_counts = defaultdict(int)
    all_dates = set()

    for node in tree.traverse(strategy="postorder"):
        if node.is_leaf:
            seq_id = gisaid_id_to_seq_id[node.name]
            valine = seq_id in valine_sequence_ids
            try:
                species, aa, date, country = seq_id_metadata[seq_id]
            except KeyError:
                species = "human"
                aa = date = country = UNKNOWN

            node.add_props(
                species=species,
                aa=aa,
                date=date,
                country=country,
                tip_count=1,
                non_human_count=int(species != "human"),
                valine_fcs_count=int(valine),
                valine_fcs_fraction=float(valine),
            )

            species_counts[species] += 1
            if aa != UNKNOWN:
                aa_counts[aa] += 1
            if country != UNKNOWN:
                country_counts[country] += 1
            if date != UNKNOWN:
                all_dates.add(date)
        else:
            internal_node_count += 1
            tip_count = valine_fcs_count = non_human_count = 0

            for child in node.children:
                tip_count += child.get_prop("tip_count")
                valine_fcs_count += child.get_prop("valine_fcs_count")
                non_human_count += child.get_prop("non_human_count")

            assert valine_fcs_count <= tip_count

            # Sanity check (this is slow, so I commented it out after checking it works).
            # assert tip_count == len(list(node.leaves()))

            # Let a DivideByZero exception happen in case there are no tips (should be
            # impossible).
            valine_fcs_fraction = valine_fcs_count / tip_count

            node.add_props(
                tip_count=tip_count,
                valine_fcs_count=valine_fcs_count,
                valine_fcs_fraction=valine_fcs_fraction,
                non_human_count=non_human_count,
            )

    return aa_counts, species_counts, country_counts, all_dates


def rename_nodes(tree: Tree) -> None:
    count = 0

    for node in tree.traverse(strategy="postorder"):
        count += 1
        if node.is_leaf:
            species = node.get_prop("species")
            aa = node.get_prop("aa")
            aa4 = "?" if aa == UNKNOWN else aa[VALINE_OFFSET]
            date = node.get_prop("date")
            country = node.get_prop("country")
            fields = [aa4, aa, date, country.replace(" ", "-")]
            if species != "human":
                fields.insert(0, species.upper())
        else:
            valine_fcs_fraction = node.get_prop("valine_fcs_fraction")
            valine_fcs_count = node.get_prop("valine_fcs_count")
            tip_count = node.get_prop("tip_count")
            non_human_count = node.get_prop("non_human_count")

            fields = [
                f"{valine_fcs_fraction:.3f}",
                valine_fcs_count,
                "of",
                tip_count,
            ]

            if non_human_count:
                fields.append(f"{non_human_count}-non-human")

        node.name = "_".join(map(str, fields + [f"node-{count}"]))


def print_tree(node: Tree, indent: int = 0):
    indent_str = "  " * indent
    if node.is_leaf:
        assert node.get_prop("tip_count") == 1
        valine_fcs_count = node.get_prop("valine_fcs_count")
        star = " *" if valine_fcs_count else "  "
        aa = node.get_prop("aa")
        date = node.get_prop("date")
        country = node.get_prop("country")
        species = node.get_prop("species")

        print(
            f"{indent_str}{indent}: {aa}{star}\t{species}\t{date}\t{country}"
            f"\t{node.name!r}"
        )
    else:
        tip_count = node.get_prop("tip_count")
        valine_fcs_count = node.get_prop("valine_fcs_count")
        non_human_count = node.get_prop("non_human_count")
        non_human_str = f" {non_human_count} non-human." if non_human_count else ""

        if valine_fcs_count:
            print(
                f"{indent_str}{indent}: Internal node: {len(node.children):5,} children, "
                f"{tip_count:5,} tips, {valine_fcs_count:5,} valine FCS.{non_human_str}"
            )
            for child in node.children:
                print_tree(child, indent + 1)
        else:
            print(
                f"{indent_str}{indent}: Internal node: {len(node.children):5,} children, "
                f"{tip_count:5,} tips, 0 valine FCS.{non_human_str}"
            )

        if indent == 0:
            print(
                f"Summary: subtree had {pct(valine_fcs_count, tip_count)} "
                f"Valine FCS tips.{non_human_str}"
            )


def find_subtree(node: Tree, valine_fcs_fraction_threshold: float) -> None | Tree:
    assert node.is_leaf
    assert node.get_prop("valine_fcs_fraction") == 1.0
    assert node.get_prop("tip_count") == 1

    return_parent = False

    if return_parent:
        # Ascend the tree and return the node that first causes us to fall below the
        # valine_fcs_fraction_threshold.
        while (
            node
            and node.get_prop("valine_fcs_fraction") >= valine_fcs_fraction_threshold
        ):
            if parent := node.up:
                node = parent
            else:
                break
    else:
        # Ascend the tree and return the node that is the child of the node that first
        # causes us to fall below the valine_fcs_fraction_threshold.
        while True:
            parent = node.up
            if (
                not parent
                or parent.get_prop("valine_fcs_fraction")
                < valine_fcs_fraction_threshold
            ):
                break
            node = parent

    if not node.is_leaf:
        return node


def summarize_annotations(
    tree: Tree,
    aa_counts: dict[str, int],
    species_counts: dict[str, int],
    country_counts: dict[str, int],
    all_dates: set[datetime.date],
    verbose: bool = False,
) -> None:
    max_date = max(all_dates).strftime("%F")
    min_date = min(all_dates).strftime("%F")
    tip_count = tree.get_prop("tip_count")
    valine_fcs_count = tree.get_prop("valine_fcs_count")
    non_human_count = tree.get_prop("non_human_count")

    report("The tree contains:")
    report(f"  {tip_count:,} sequences, collected between {min_date} and {max_date}.")
    report(f"  {valine_fcs_count:,} valine FCS sequences.")
    report(f"  {non_human_count:,} non-human sequences.")

    report(f"  {len(aa_counts):,} different AA sequences.")
    if verbose:
        for aa, count in sorted(aa_counts.items(), reverse=True, key=count_key):
            report(f"    {aa} {count:,}")

    report(f"  {len(species_counts):,} different species.")
    if verbose:
        for species, count in sorted(
            species_counts.items(), reverse=True, key=count_key
        ):
            report(f"    {species} {count:,}")

    report(f"  {len(country_counts):,} different locations (normally countries).")
    if verbose:
        for country, count in sorted(
            country_counts.items(), reverse=True, key=count_key
        ):
            report(f"    {country} {count:,}")


def summarize_missing_valine_sequence_ids(valine_ids_not_in_tree, fcs_tsv_df):
    monthly_id_count = (
        fcs_tsv_df.filter(pl.col("ID").is_in(valine_ids_not_in_tree))
        .group_by(pl.col("Date").dt.strftime("%Y-%m").alias("Year/Month"))
        .agg([pl.col("ID").n_unique().alias("Valine-FCS ID count")])
        .sort("Year/Month")
    )

    report(
        f"Year/month distribution of {len(valine_ids_not_in_tree)} valine-FCS "
        "IDs whose GISAID IDs could not be found in the GISAID tree."
    )
    print_entire_df(monthly_id_count, rows=-1, fp=sys.stderr)


def main() -> None:
    """
    Look for valine-FCS tips in the global tree.
    """
    args = get_args()

    start = time()
    report(f"Reading FCS TSV from {args.fcs_file!r}.")
    with open(args.fcs_file) as fp:
        fcs_tsv_df = read_data(fp)
    elapsed = time() - start
    report(
        f"Read FCS info for {fcs_tsv_df.height:,} sequences in {elapsed:.2f} seconds."
    )

    start = time()
    report("Making seq_id_metadata dict.")
    seq_id_metadata = {}
    for seq_id, species, aa, date, country in fcs_tsv_df.select(
        ("ID", "Species", "AA", "Date", "Country")
    ).rows():
        seq_id_metadata[seq_id] = (species, aa, date, country)
    elapsed = time() - start
    report(f"Made in {elapsed:.2f} seconds.")

    valine_sequence_ids = set()
    with open(args.valine_ids_file) as fp:
        for line in fp:
            id_ = line.strip()
            assert id_ not in valine_sequence_ids
            valine_sequence_ids.add(id_)

    report(
        f"There are {len(valine_sequence_ids):,} valine-FCS sequence IDs (all unique)."
    )

    start = time()
    report(f"Reading GISAID tree metadata from {args.tree_metadata_file!r}.")
    with open(args.tree_metadata_file) as fp:
        seq_id_to_gisaid_ids = read_gisaid_tree_metadata(fp)
    elapsed = time() - start
    report(f"Read {len(seq_id_to_gisaid_ids):,} sequence IDs in {elapsed:.2f} seconds.")

    start = time()
    report("Reversing seq_id_to_gisaid_ids dict")
    gisaid_id_to_seq_id = {}
    for seq_id, gisaid_ids in seq_id_to_gisaid_ids.items():
        for gisaid_id in gisaid_ids:
            assert gisaid_id not in gisaid_id_to_seq_id
            gisaid_id_to_seq_id[gisaid_id] = seq_id
    elapsed = time() - start
    report(f"Reversed in {elapsed:.2f} seconds.")
    report(
        f"The {len(gisaid_id_to_seq_id):,} GISAID IDs in the tree metadata are unique."
    )

    start = time()
    report(f"Reading the tree from {args.tree_file!r}.")
    tree = Tree(args.tree_file, parser=1)
    elapsed = time() - start
    report(f"Read in {elapsed:.2f} seconds.")

    start = time()
    report("Collecting tree leaf names.")
    gisaid_id_to_leaf = {}
    for leaf in tree.leaves():
        assert leaf.name not in gisaid_id_to_leaf
        gisaid_id_to_leaf[leaf.name] = (
            leaf  # leaf.name is a short GISAID (EPI_ISL_*) ID.
        )
    elapsed = time() - start
    report(f"Collected {len(gisaid_id_to_leaf):,} leaf names in {elapsed:.2f} seconds.")
    report(f"The {len(gisaid_id_to_leaf):,} GISAID tree tip IDs are unique.")

    metadata_gisaid_ids = set()

    # sequence_id_gisaid_id_list will hold the counts for the different GISAID set sizes. The
    # seq_id_to_gisaid_ids dict maps sequence IDs to sets of GISAID IDs (as opposed to
    # single GISAID IDs as might be hoped/expected). Here we count how many sequences
    # have 1, 2, 3 etc. corresponding GISAID IDs in order to be able to report on the
    # degree to which identical sequence IDs have been assigned multiple GISAID IDs.
    sequence_id_gisaid_id_list = defaultdict(list)
    for sequence_id, gisaid_ids in seq_id_to_gisaid_ids.items():
        metadata_gisaid_ids.update(gisaid_ids)
        n_gisaid_ids = len(gisaid_ids)
        if n_gisaid_ids > 1:
            sequence_id_gisaid_id_list[n_gisaid_ids].append(sequence_id)

    leaf_gisaid_ids = set(gisaid_id_to_leaf)

    report(f"There are {len(leaf_gisaid_ids):,} GISAID leaf IDs in the tree.")
    report(f"There are {len(metadata_gisaid_ids):,} metadata GISAID IDs.")

    if args.verbose:
        report(
            "Counts of sequence IDs with multiple GISAID IDs assigned in their metadata:"
        )
        for count, sequence_ids in sorted(sequence_id_gisaid_id_list.items()):
            n_sequences = len(sequence_ids)
            report(f"  {count}: {n_sequences}")
            # Print some of the sequence ids to see what's goine on (and so we can check
            # things manually using grep on the tree metadata file).
            if count > 3:
                for sequence_id in sequence_ids:
                    report(f"      {sequence_id}")

    report(
        f"There are {len(leaf_gisaid_ids - metadata_gisaid_ids):,} "
        "leaf GISAID IDs that are not in the tree metadata."
    )
    report(
        f"There are {len(metadata_gisaid_ids - leaf_gisaid_ids):,} "
        "tree metadata IDS that are not leaf GISAID IDs."
    )
    report(
        f"There are {len(metadata_gisaid_ids & leaf_gisaid_ids):,} "
        "that are both tree metadata IDs and leaf GISAID IDs."
    )

    # NOTE: We are about to call find_valine_tip, which will modify the tree (see the
    # comments in that function).
    gisaid_ids_not_in_tree = set()
    valine_ids_not_in_tree = set()
    valine_tips = set()
    for valine_sequence_id in valine_sequence_ids:
        valine_tip = find_valine_tip(
            valine_sequence_id,
            seq_id_to_gisaid_ids,
            gisaid_id_to_leaf,
            args.verbose,
        )
        if valine_tip:
            assert valine_tip not in valine_tips
            valine_tips.add(valine_tip)
        else:
            assert valine_sequence_id not in valine_ids_not_in_tree
            valine_ids_not_in_tree.add(valine_sequence_id)
            gisaid_ids_not_in_tree.update(seq_id_to_gisaid_ids[valine_sequence_id])

    report(f"Found {len(valine_tips)} unique subtrees with >=1 valine tip.")
    assert len(valine_sequence_ids) == len(valine_tips) + len(valine_ids_not_in_tree)
    report(
        f"{pct(len(valine_ids_not_in_tree), len(valine_sequence_ids))} valine-FCS "
        "tips were not found."
    )

    if args.verbose:
        summarize_missing_valine_sequence_ids(valine_ids_not_in_tree, fcs_tsv_df)

    if gisaid_ids_not_in_tree:
        # gisaid_ids_not_in_tree will be empty when we read the GISAID metadata CSV file
        # that comes with their tree. But if we instead read the TSV metadata that comes
        # with their sequence download there will be many valine sequence ids that have
        # GISAID ids that are not in the tree (because the tree has only 12M tips
        # whereas the GISAID sequence download has 17M ids).
        report(
            f"There are {len(gisaid_ids_not_in_tree):,} GISAID ids corresponding to "
            f"the {len(valine_ids_not_in_tree)} sequences with a Valine in the FCS that are "
            "not in the tree."
        )

    start = time()
    report("Annotating tree.")
    aa_counts, species_counts, country_counts, all_dates = annotate_tree(
        tree, seq_id_metadata, gisaid_id_to_seq_id, valine_sequence_ids
    )
    elapsed = time() - start
    report(f"Annotated in {elapsed:.2f} seconds.")
    summarize_annotations(
        tree, aa_counts, species_counts, country_counts, all_dates, verbose=args.verbose
    )

    subtrees = set()
    for valine_tip in valine_tips:
        subtree = find_subtree(valine_tip, args.valine_fcs_fraction_threshold)
        if subtree:
            # Sanity check.
            # _n_leaves = len(list(subtree.leaves()))
            # _n_tip_count = subtree.get_prop("tip_count")
            # if _n_leaves != _n_tip_count:
            #     subtree.write(
            #         outfile="/tmp/bad-tree.nwk", format_root_node=True, props=None
            #     )
            #     print_tree(subtree)
            #     raise ValueError(f"{_n_leaves} != {_n_tip_count}")
            subtrees.add(subtree)

    report(
        f"The {len(valine_tips)} valine tips have {len(subtrees)} unique "
        "interesting parents."
    )

    if args.valine_fcs_tree_summary_file or args.valine_fcs_tree_json_file:
        clades = [Valine_Clade(subtree) for subtree in subtrees]
        summaries = [clade.summarize(clade_number=n) for n, clade in enumerate(clades)]

        if args.valine_fcs_tree_summary_file:
            with open(args.valine_fcs_tree_summary_file, "w") as fp:
                print_summaries(summaries, fp)

        if args.valine_fcs_tree_json_file:
            with open(args.valine_fcs_tree_json_file, "w") as fp:
                # Note that sort_keys=True cannot be passed here as it results in
                # comparisons between None and str (for cases where e.g., AA sequences
                # are not known).
                dump(summaries, fp, indent=4)

    if args.save_subtree_dir:
        start = time()
        report("Renaming nodes.")
        rename_nodes(tree)
        elapsed = time() - start
        report(f"Renamed in {elapsed:.2f} seconds.")

        save_subtree_dir = Path(args.save_subtree_dir)
        if not save_subtree_dir.exists():
            save_subtree_dir.mkdir()

        for subtree in subtrees:
            filename = save_subtree_dir / f"{subtree.name}.nwk"
            subtree.write(outfile=filename)
            report(f"Saved subtree to {str(filename)!r}")


if __name__ == "__main__":
    main()
