#!/usr/bin/env python3
"""
codon-lineage-analysis
======================
Find lineages in which a codon change persists across internal nodes of a
large phylogeny, using Fitch maximum parsimony ancestral reconstruction.

For each branch where the codon changes, the script measures how long the
derived codon persists by counting the consecutive descendant internal nodes
that carry it (stopping when the codon changes again on any sub-branch).
This identifies changes that have been stably maintained in a lineage, as
opposed to transient polymorphisms.

Quick-start
-----------
    codon-lineage-analysis \\
        --tree tree.nwk \\
        --aln alignment.fasta \\
        --position 10 \\
        --ref-codon GCA \\
        --internal-only

Output columns (TSV)
--------------------
anc_codon       Codon in the parent node (ancestral state on this branch).
der_codon       Codon in the child node (derived state on this branch).
anc_aa          Amino acid encoded by anc_codon.
der_aa          Amino acid encoded by der_codon.
change_type     'synonymous' or 'nonsynonymous'.
n_internal      Number of consecutive internal nodes (including the change
                node itself) that carry der_codon before it changes again.
n_tips          Number of tips directly under those consecutive nodes
                (i.e., tips that inherit der_codon without further change).
tip_fraction    n_tips as a fraction of all tips in the subtree rooted at
                the change node.
reverts         True if any descendant within the persistent subtree later
                reverts to anc_codon.
further_change  True if any descendant changes to a third codon (neither
                anc_codon nor der_codon).

Rows are sorted by n_internal descending (most persistent changes first).

Arguments
---------
--tree          Newick tree file (gzipped ok).
--aln           FASTA alignment (gzipped ok).
--position      1-based nucleotide position of any base within the target
                codon.  The script snaps to the containing codon boundary,
                respecting --frame-offset.
--frame-offset  0-based number of nucleotides before the first complete
                codon in the alignment (default: 0).
--ref-codon     Reference/ancestral codon (e.g. GCA).  Used only for
                validation that the root state matches expectation.
--min-nodes     Only report changes that persist for at least this many
                internal nodes (default: 1).
--internal-only Only consider changes on internal branches.  Recommended
                for densely sampled intra-species data.
--output        Output TSV file path (default: stdout).
"""

import argparse
import logging
import sys

from fcs_analysis.selection import (
    BASES,
    CODON_TABLE,
    load_codon_seqs,
    load_tree,
    run_fitch,
)

log = logging.getLogger(__name__)


# ── Persistence counting ───────────────────────────────────────────────────────

def measure_persistence(node, der_codon: str, anc_codon: str) -> tuple[int, int, int, bool, bool]:
    """
    Starting from `node` (which carries `der_codon`), flood-fill its subtree
    counting how many consecutive internal nodes and tips carry `der_codon`
    before the codon changes again on any sub-branch.

    Returns
    -------
    (n_internal, n_tips, n_tips_total, reverts, further_change)
        n_internal    : internal nodes carrying der_codon (including node itself)
        n_tips        : tips reachable via an unbroken der_codon chain
        n_tips_total  : all tips under node (for computing tip_fraction)
        reverts       : whether any descendant changes back to anc_codon
        further_change: whether any descendant changes to a third codon
    """
    n_internal = 1  # the change node itself
    n_tips = 0
    n_tips_total = 0
    reverts = False
    further_change = False

    # Stack entries: (child_node, still_in_derived_chain)
    stack = [(child, True) for child in node.children]

    while stack:
        child, in_chain = stack.pop()
        child_codon = "".join(child.anc)

        if child.is_leaf():
            n_tips_total += 1
            if in_chain and child_codon == der_codon:
                n_tips += 1
            # Leaf codon changes don't affect internal counts but do flag reversions
            if in_chain and child_codon != der_codon:
                if child_codon == anc_codon:
                    reverts = True
                else:
                    further_change = True
            continue

        # Internal node
        if in_chain and child_codon == der_codon:
            n_internal += 1
            stack.extend((grandchild, True) for grandchild in child.children)
        else:
            # Chain broken at this node — continue traversal to collect
            # n_tips_total and flag reversion/further_change, but no longer in chain
            if in_chain:
                if child_codon == anc_codon:
                    reverts = True
                elif child_codon != der_codon:
                    further_change = True
            stack.extend((grandchild, False) for grandchild in child.children)

    return n_internal, n_tips, n_tips_total, reverts, further_change


# ── Main analysis ──────────────────────────────────────────────────────────────

def find_persistent_changes(
    tree,
    internal_only: bool,
    min_nodes: int,
) -> list[dict]:
    """
    Walk every branch, identify codon changes, and measure their persistence.
    Returns a list of result dicts sorted by n_internal descending.
    """
    log.info(
        "Scanning for persistent codon changes%s…",
        " (internal branches only)" if internal_only else "",
    )

    results = []

    for node in tree.traverse_preorder():
        if node.is_root():
            continue
        if internal_only and node.is_leaf():
            continue
        if node.is_leaf():
            # For tip nodes (when not internal_only) there are no descendants
            # to measure persistence — record the change with n_internal=0.
            anc_codon = "".join(node.parent.anc)
            der_codon = "".join(node.anc)
            if anc_codon == der_codon:
                continue
            anc_aa = CODON_TABLE.get(anc_codon, "?")
            der_aa = CODON_TABLE.get(der_codon, "?")
            if anc_aa == "*" or der_aa == "*":
                continue
            change_type = "synonymous" if anc_aa == der_aa else "nonsynonymous"
            results.append({
                "anc_codon": anc_codon,
                "der_codon": der_codon,
                "anc_aa": anc_aa,
                "der_aa": der_aa,
                "change_type": change_type,
                "n_internal": 0,
                "n_tips": 1,
                "n_tips_total": 1,
                "tip_fraction": 1.0,
                "reverts": False,
                "further_change": False,
            })
            continue

        anc_codon = "".join(node.parent.anc)
        der_codon = "".join(node.anc)

        if anc_codon == der_codon:
            continue

        anc_aa = CODON_TABLE.get(anc_codon, "?")
        der_aa = CODON_TABLE.get(der_codon, "?")
        if anc_aa == "*" or der_aa == "*":
            continue

        change_type = "synonymous" if anc_aa == der_aa else "nonsynonymous"

        n_internal, n_tips, n_tips_total, reverts, further_change = measure_persistence(
            node, der_codon, anc_codon
        )

        if n_internal < min_nodes:
            continue

        tip_fraction = n_tips / n_tips_total if n_tips_total > 0 else 0.0

        results.append({
            "anc_codon": anc_codon,
            "der_codon": der_codon,
            "anc_aa": anc_aa,
            "der_aa": der_aa,
            "change_type": change_type,
            "n_internal": n_internal,
            "n_tips": n_tips,
            "n_tips_total": n_tips_total,
            "tip_fraction": tip_fraction,
            "reverts": reverts,
            "further_change": further_change,
        })

    results.sort(key=lambda r: r["n_internal"], reverse=True)
    log.info("  Found %d qualifying changes.", len(results))
    return results


# ── Output ─────────────────────────────────────────────────────────────────────

COLUMNS = [
    "anc_codon", "der_codon", "anc_aa", "der_aa", "change_type",
    "n_internal", "n_tips", "n_tips_total", "tip_fraction",
    "reverts", "further_change",
]


def write_tsv(results: list[dict], out) -> None:
    print("\t".join(COLUMNS), file=out)
    for r in results:
        row = [
            r["anc_codon"],
            r["der_codon"],
            r["anc_aa"],
            r["der_aa"],
            r["change_type"],
            str(r["n_internal"]),
            str(r["n_tips"]),
            str(r["n_tips_total"]),
            f"{r['tip_fraction']:.4f}",
            str(r["reverts"]),
            str(r["further_change"]),
        ]
        print("\t".join(row), file=out)


# ── CLI ────────────────────────────────────────────────────────────────────────

def parse_args():
    p = argparse.ArgumentParser(
        description=(
            "Find lineages where a codon change persists across internal nodes "
            "of a large phylogeny via Fitch parsimony."
        )
    )
    p.add_argument("--tree", required=True, help="Newick tree file (.nwk or .nwk.gz)")
    p.add_argument(
        "--aln",
        required=True,
        help="FASTA alignment — either 3 columns (from seqkit subseq) or full genome.",
    )
    p.add_argument(
        "--position",
        type=int,
        required=True,
        metavar="INT",
        help="1-based nucleotide position of any base within the target codon.",
    )
    p.add_argument(
        "--frame-offset",
        type=int,
        default=0,
        metavar="INT",
        help="0-based number of nucleotides before the first complete codon "
             "(default: 0).",
    )
    p.add_argument(
        "--ref-codon",
        required=True,
        metavar="NNN",
        help="Expected root codon (e.g. GCA).  A warning is issued if the "
             "reconstructed root differs.",
    )
    p.add_argument(
        "--min-nodes",
        type=int,
        default=1,
        metavar="INT",
        help="Only report changes persisting for at least this many internal "
             "nodes (default: 1).",
    )
    p.add_argument(
        "--internal-only",
        action="store_true",
        help="Only consider changes on internal branches (recommended for "
             "intra-species viral data).",
    )
    p.add_argument(
        "--output",
        default=None,
        metavar="FILE",
        help="Output TSV file (default: stdout).",
    )
    p.add_argument(
        "--verbose", "-v", action="store_true", help="Enable debug logging."
    )
    return p.parse_args()


def main():
    args = parse_args()
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%H:%M:%S",
    )

    ref_codon = args.ref_codon.upper()
    if len(ref_codon) != 3 or any(b not in BASES for b in ref_codon):
        sys.exit(
            f"ERROR: --ref-codon must be exactly 3 unambiguous nucleotides, "
            f"got '{ref_codon}'"
        )

    pos0 = args.position - 1
    if pos0 < args.frame_offset:
        sys.exit(
            f"ERROR: --position {args.position} is before the first complete codon "
            f"(frame-offset {args.frame_offset} means codons start at column "
            f"{args.frame_offset + 1})."
        )
    codon_start = ((pos0 - args.frame_offset) // 3) * 3 + args.frame_offset
    codon_number = (pos0 - args.frame_offset) // 3 + 1

    log.info(
        "Position %d (0-based %d) → codon %d, alignment columns %d\u2013%d.",
        args.position, pos0, codon_number,
        codon_start + 1, codon_start + 3,
    )

    seqs = load_codon_seqs(args.aln, start=codon_start)
    if not seqs:
        sys.exit("ERROR: No sequences loaded from alignment.")

    tree = load_tree(args.tree, seqs)
    run_fitch(tree, seqs)

    root_codon = "".join(tree.root.anc)
    if root_codon != ref_codon:
        log.warning(
            "Reconstructed root codon is %s (%s), expected %s (%s).",
            root_codon, CODON_TABLE.get(root_codon, "?"),
            ref_codon, CODON_TABLE.get(ref_codon, "?"),
        )

    results = find_persistent_changes(
        tree,
        internal_only=args.internal_only,
        min_nodes=args.min_nodes,
    )

    if args.output:
        with open(args.output, "w") as fh:
            write_tsv(results, fh)
        log.info("Results written to %s.", args.output)
    else:
        write_tsv(results, sys.stdout)


if __name__ == "__main__":
    main()
