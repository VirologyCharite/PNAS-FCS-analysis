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
from contextlib import contextmanager

from dark.utils import pct

from fcs_analysis import UNKNOWN
from fcs_analysis.data import read_data, read_gisaid_tree_metadata
from fcs_analysis.utils import count_key, print_entire_df, report


def get_args() -> argparse.Namespace:
    """
    Parse the command line.
    """
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=(
            "Make a tree with sequence ID tip names from one that has GISAID "
            "EPI_* tip names."
        ),
    )

    parser.add_argument(
        "--tree-file",
        required=True,
        help="The Newick global SARS-CoV-2 tree file with EPI_* tip names.",
    )

    parser.add_argument(
        "--output-tree-file",
        required=True,
        help=(
            "The name of the tree file to write with sequence IDs at tips "
            "instead of GISAID EPI_* IDs."
        ),
    )

    parser.add_argument(
        "--output-alignment-file",
        required=True,
        help=(
            "The name of the FASTA file to write with nucleotide sequences for the "
            "IDs found at tips."
        ),
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Produce verbose output.",
    )

    parser.add_argument(
        "--fcs-file",
        required=True,
        help="The FCS TSV file with sequence IDs and the nucleotide FCS sequence.",
    )

    parser.add_argument(
        "--tree-metadata-file",
        required=True,
        help=(
            "The GISAID metadata file. This has their accession numbers in it so we "
            "can map them (as found as tip names in the tree file) to sequence IDS."
        ),
    )

    return parser.parse_args()

@contextmanager
def timed(start_message: str):
        report(start_message, flush=True, end="... ")
        start = time()
        yield
        elapsed = time() - start
        report(f"({elapsed:.2f} seconds)")
    


def remove_non_human(
    tree: Tree,
    gisaid_id_to_seq_id: dict[str, str],
    seq_id_metadata: dict[str, tuple[str, str, Any, str]],
) -> int:
    non_humans = set()

    for node in tree.leaves():
        seq_id = gisaid_id_to_seq_id[node.name]
        try:
            species = seq_id_metadata[seq_id][0]
        except KeyError:
            species = "human"

        if species != "human":
            assert node not in non_humans
            non_humans.add(node)

    for leaf in non_humans:
        leaf.up.remove_child(leaf)

    return len(non_humans)


def rename_tips(tree: Tree, gisaid_id_to_seq_id: dict[str, str]) -> dict[str, int]:
    """
    Rename tips to have sequence IDs not GISAID EPI_* IDs and return the set
    of tip sequence IDs involved.
    """
    seq_ids = defaultdict(int)
    for node in tree.leaves():
        seq_id = gisaid_id_to_seq_id[node.name]
        seq_ids[seq_id] += 1
        node.name = seq_id

    return seq_ids


def main() -> None:
    """
    Make a tree with sequence IDs (not GISAID EPI_* IDs) and also write a NT alignment file
    with just the sequences that are in the tree.
    """
    args = get_args()

    with timed(f"Reading FCS TSV from {args.fcs_file!r}"):
        with open(args.fcs_file) as fp:
            fcs_tsv_df = read_data(fp)
    report(f"Read FCS info for {fcs_tsv_df.height:,} sequences.")

    with timed("Making seq_id_metadata dict"):
        seq_id_metadata = {}
        for seq_id, species, nt in fcs_tsv_df.select(("ID", "Species", "NT")).rows():
            seq_id_metadata[seq_id] = (species, nt)

    with timed(f"Reading GISAID tree metadata from {args.tree_metadata_file!r}"):
        with open(args.tree_metadata_file) as fp:
            seq_id_to_gisaid_ids = read_gisaid_tree_metadata(fp)
    report(f"Read {len(seq_id_to_gisaid_ids):,} sequence IDs.")

    with timed("Reversing seq_id_to_gisaid_ids dict"):
        gisaid_id_to_seq_id = {}
        for seq_id, gisaid_ids in seq_id_to_gisaid_ids.items():
            for gisaid_id in gisaid_ids:
                assert gisaid_id not in gisaid_id_to_seq_id
                gisaid_id_to_seq_id[gisaid_id] = seq_id
    report(
        f"The {len(gisaid_id_to_seq_id):,} GISAID IDs in the tree metadata are unique."
    )

    with timed(f"Reading the tree from {args.tree_file!r}"):
        tree = Tree(args.tree_file, parser=1)

    with timed("Collecting tree leaf names"):
        gisaid_id_to_leaf = {}
        for leaf in tree.leaves():
            assert leaf.name not in gisaid_id_to_leaf
            # leaf.name is a short GISAID (EPI_ISL_*) ID.
            gisaid_id_to_leaf[leaf.name] = leaf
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

    # The assertion in the following works, so there's no need to make this call:
    #
    # with timed("Removing non-human tips"):
    #     non_human_count = remove_non_human(tree, gisaid_id_to_seq_id, seq_id_metadata)
    #     assert non_human_count == 0

    with timed("Renaming tips"):
        tree_seq_ids = rename_tips(tree, gisaid_id_to_seq_id)

    assert len(list(tree.leaves())) == sum(tree_seq_ids.values())

    prune = False

    if prune:
        with timed("Finding leaves to keep"):
            leaves_to_keep = [
                leaf for leaf in tree.leaves() if leaf.name in seq_id_metadata
            ]

        with timed("Pruning"):
            tree.prune(leaves_to_keep, preserve_branch_length=True)
            assert len(list(tree.leaves())) == len(leaves_to_keep)

    with timed(f"Writing alignment to {args.output_alignment_file!r}"):
        ids_found = set()
        known_count = unknown_count = duplicate_count = 0
        with open(args.output_alignment_file, "w") as fp:
            for leaf in tree.leaves():
                seq_id = leaf.name
                if seq_id in seq_id_metadata:
                    known_count += 1
                    if seq_id in ids_found:
                        duplicate_count += 1
                    else:
                        ids_found.add(seq_id)
                        sequence = seq_id_metadata[seq_id][1]
                        print(f">{seq_id}\n{sequence}", file=fp)
                else:
                    unknown_count += 1

        total_count = known_count + unknown_count
        assert total_count == len(list(tree.leaves()))
        report(
            f"Wrote the alignment: {known_count} leaves had a sequence "
            f"and {unknown_count} did not. {len(ids_found)} sequences written."
        )

    # The tree will have some IDs that correspond to sequences that we don't have (for
    # one of many reasons, e.g., lack of coverage, failed alignment, non-human).
    # missing_ids = set(tree_seq_ids) - tree_seq_ids_found
    # assert missing_ids

    # print(f"{len(missing_ids)} tree ids were not found.")
    # with open("/tmp/missing-ids.txt", "w") as fp:
    #     for missed in missing_ids:
    #         print(missed, file=fp)

    # removed_ids = defaultdict(int)
    # with timed(f"Removing {len(missing_ids)} tree tips with no sequence"):
    #     tip_count = len(list(tree.leaves()))
    #     x = 0
    #     leafs = list(tree.leaves())
    #     for leaf in leafs:
    #         if leaf.name in missing_ids:
    #             x += 1
    #             removed_ids[leaf.name] += 1
    #             leaf.up.remove_child(leaf)
    #             new_tip_count = len(list(tree.leaves()))
    #             assert new_tip_count == tip_count - 1, f"{x}: {new_tip_count = } != {tip_count - 1 = }"
    #             tip_count -= 1

    # new_count = len(list(tree.leaves()))
    # assert new_count == tip_count
    # old_count = sum(tree_seq_ids.values())
    # removed_count = sum(removed_ids.values())
    # if new_count != old_count - removed_count:
    #     diff = new_count - (old_count - removed_count)
    #     print("shit shit shit shit shit shit shit shit...")
    #     print(f"{new_count = } != {old_count = } - {removed_count = } ({old_count - removed_count}) {diff = }")

    # # Check that we have a sequence for each tree tip ID.
    # for leaf in tree.leaves():
    #     assert leaf.name in tree_seq_ids_found

    tree.write(outfile=args.output_tree_file)
    report(f"Saved renamed tree to {args.output_tree_file!r}")


if __name__ == "__main__":
    main()
