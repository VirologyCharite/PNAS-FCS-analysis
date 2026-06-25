#!/usr/bin/env python3
"""
codon-selection
===============
Compute dN/dS for a single codon position across a large phylogeny
using Fitch maximum parsimony ancestral reconstruction.

Designed for trees with millions of tips. Uses iterative (non-recursive)
tree traversal to avoid recursion limits, and streams the alignment to
minimise peak memory.

Quick-start
-----------
    codon-selection \\
        --tree tree.nwk \\
        --aln alignment.fasta \\
        --position 1000 \\
        --ref-codon ATG \\
        [--genome-dn 14000 --genome-ds 22000]

    # If your CDS does not start at alignment column 1, supply --frame-offset
    # (0-based number of nt before the first complete codon):
    codon-selection \\
        --tree tree.nwk \\
        --aln alignment.fasta \\
        --position 1000 \\
        --frame-offset 2 \\
        --ref-codon ATG

Arguments
---------
--tree          Newick tree file (gzipped ok)
--aln           FASTA alignment (gzipped ok).
--position      1-based nucleotide position of any base within the target
                codon.  The script snaps to the containing codon boundary,
                respecting --frame-offset.
--frame-offset  0-based number of nucleotides before the first complete
                codon in the alignment (default: 0, i.e. column 1 is
                the first base of codon 1).
--ref-codon     Reference/ancestral codon (e.g. ATG).  Used to compute
                expected synonymous and nonsynonymous sites (N, S).
--genome-dn     (optional) genome-wide nonsynonymous count for the
                Fisher's exact background test.
--genome-ds     (optional) genome-wide synonymous count for the
                Fisher's exact background test.
--internal-only Count substitutions on internal branches only.
                Recommended for intra-species viral data to avoid
                inflation from segregating polymorphisms.
"""

import argparse
import math
import sys
import logging

from fcs_analysis.selection import (
    BASES,
    CODON_TABLE,
    count_substitutions,
    expected_ns,
    jukes_cantor,
    load_codon_seqs,
    load_tree,
    run_fitch,
)

log = logging.getLogger(__name__)


# ── Reporting ──────────────────────────────────────────────────────────────────

def report(
    ref_codon: str,
    dn: float,
    ds: float,
    skipped: int,
    n_branches: int,
    genome_dn: int | None,
    genome_ds: int | None,
) -> None:
    N, S = expected_ns(ref_codon)
    ref_aa = CODON_TABLE.get(ref_codon.upper(), "?")

    print()
    print("=" * 60)
    print(f"  Reference codon : {ref_codon.upper()} → {ref_aa}")
    print(f"  Expected sites  : N = {N:.4f}  S = {S:.4f}  (per codon)")
    print(f"  Branches examined : {n_branches}")
    print()
    print(f"  Observed counts")
    print(f"    Nonsynonymous branch changes (dN numerator) : {dn:.2f}")
    print(f"    Synonymous    branch changes (dS numerator) : {ds:.2f}")
    print(f"    Branches skipped (ambiguous codon)          : {skipped}")
    print()

    # ── Raw-ratio ω (always computable, no JC needed) ─────────────────────────
    # ω = (dn/N) / (ds/S) = (dn × S) / (ds × N)
    # n_branches cancels in numerator and denominator, so this is valid
    # regardless of tree size and does not suffer from JC saturation.
    print(f"  Raw-ratio ω (dN/dS, no JC correction)")
    if ds == 0.0:
        print(f"    ω : UNDEFINED — ds = 0 (no synonymous changes observed)")
        print(f"    This strongly suggests positive selection at this site.")
    else:
        omega_raw = (dn * S) / (ds * N)
        print(f"    ω  = {omega_raw:.4f}", end="  ")
        if omega_raw > 1:
            print("→ positive selection")
        elif omega_raw < 1:
            print("→ purifying selection")
        else:
            print("→ consistent with neutrality")
    print()

    # ── JC-corrected rates, normalized by total sites across all branches ──────
    # Total expected nonsynonymous/synonymous sites = per-codon N/S × n_branches
    N_total = N * n_branches
    S_total = S * n_branches
    dN = jukes_cantor(dn, N_total)
    dS = jukes_cantor(ds, S_total)

    print(f"  Jukes-Cantor corrected rates  (N_total={N_total:.0f}, S_total={S_total:.0f})")
    print(f"    dN = {dN:.6f}")
    print(f"    dS = {dS:.6f}")

    if ds == 0.0:
        print()
        print("  ω (JC) : UNDEFINED — dS = 0")
    elif math.isinf(dN) or math.isinf(dS):
        print()
        print("  ω (JC) : UNDEFINED — rate saturated (JC limit reached)")
    else:
        omega = dN / dS
        print(f"    ω  = {omega:.4f}", end="  ")
        if omega > 1:
            print("→ positive selection")
        elif omega < 1:
            print("→ purifying selection")
        else:
            print("→ consistent with neutrality")

    # ── Fisher's exact test against genome-wide background ────────────────────
    if genome_dn is not None and genome_ds is not None:
        try:
            from scipy.stats import fisher_exact
        except ImportError:
            print()
            print("  (scipy not found — skipping Fisher's exact test)")
            return

        print()
        print("  Fisher's exact test vs genome-wide background")
        print(f"    Genome-wide  dN = {genome_dn}  dS = {genome_ds}")

        # 2×2 contingency table:
        #              nonsyn  syn
        #  this site:  dn      ds
        #  genome bg:  gdn     gds
        table = [[round(dn), round(ds)], [genome_dn, genome_ds]]
        odds_ratio, p_value = fisher_exact(table, alternative="two-sided")

        print(f"    Odds ratio = {odds_ratio:.4f}")
        print(f"    p-value    = {p_value:.4e}", end="  ")
        if p_value < 0.001:
            print("***")
        elif p_value < 0.01:
            print("**")
        elif p_value < 0.05:
            print("*")
        else:
            print("(not significant)")

        _, p_pos = fisher_exact(table, alternative="greater")   # excess nonsyn
        _, p_neg = fisher_exact(table, alternative="less")      # excess syn
        print(f"    One-sided p (excess nonsyn / positive selection) = {p_pos:.4e}")
        print(f"    One-sided p (excess syn    / purifying selection) = {p_neg:.4e}")

    print("=" * 60)
    print()


# ── CLI ────────────────────────────────────────────────────────────────────────

def parse_args():
    p = argparse.ArgumentParser(
        description="dN/dS for a single codon on a large phylogeny via Fitch parsimony."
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
        help="1-based nucleotide position of any base within the target codon "
             "in --aln.  The script snaps to the containing codon boundary.",
    )
    p.add_argument(
        "--frame-offset",
        type=int,
        default=0,
        metavar="INT",
        help="0-based number of nucleotides before the first complete codon "
             "in the alignment (default: 0, i.e. column 1 = first base of codon 1).",
    )
    p.add_argument(
        "--ref-codon",
        required=True,
        metavar="NNN",
        help="Reference codon, e.g. ATG. Used to compute expected N and S sites.",
    )
    p.add_argument(
        "--genome-dn",
        type=int,
        default=None,
        metavar="INT",
        help="Genome-wide nonsynonymous count (for Fisher's exact background test).",
    )
    p.add_argument(
        "--genome-ds",
        type=int,
        default=None,
        metavar="INT",
        help="Genome-wide synonymous count (for Fisher's exact background test).",
    )
    p.add_argument(
        "--internal-only",
        action="store_true",
        help="Count substitutions on internal branches only (recommended for "
             "intra-species viral data).",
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
        sys.exit(f"ERROR: --ref-codon must be exactly 3 unambiguous nucleotides, got '{ref_codon}'")

    # Convert 1-based position → 0-based codon start, respecting frame offset.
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
        "Position %d (0-based %d) → codon %d, alignment columns %d\u2013%d (0-based %d\u2013%d).",
        args.position, pos0,
        codon_number,
        codon_start + 1, codon_start + 3,
        codon_start, codon_start + 2,
    )

    seqs = load_codon_seqs(args.aln, start=codon_start)
    if not seqs:
        sys.exit("ERROR: No sequences loaded from alignment.")

    sample_len = len(next(iter(seqs.values())))
    if sample_len != 3:
        log.warning(
            "Extracted sequence length is %d, expected 3.  "
            "Check --position / --frame-offset.",
            sample_len,
        )

    tree = load_tree(args.tree, seqs)
    run_fitch(tree, seqs)
    dn, ds, skipped, n_branches = count_substitutions(tree, internal_only=args.internal_only)

    report(
        ref_codon=ref_codon,
        dn=dn,
        ds=ds,
        skipped=skipped,
        n_branches=n_branches,
        genome_dn=args.genome_dn,
        genome_ds=args.genome_ds,
    )


if __name__ == "__main__":
    main()
