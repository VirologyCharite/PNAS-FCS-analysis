#!/usr/bin/env python3
"""
Per-codon dN/dS selection analysis via Fitch parsimony on a large phylogenetic tree.

Method (Nei-Gojobori counting):
  - Bottom-up Fitch parsimony assigns a set of possible sense codons to every node.
  - Top-down pass assigns a single codon state per node and counts changes on each branch.
  - Multi-nucleotide changes are handled by averaging over all substitution pathways.
  - dN/dS is computed per codon site; a two-sided binomial test checks departure from
    neutrality (null: fraction of nonsyn changes == fraction of nonsyn sites).
  - Bonferroni-corrected significance threshold is noted in the output.

Tips absent from the FASTA are treated as having unknown state (no constraint).
IUPAC ambiguity codes are expanded to sets of unambiguous codons.
"""

import argparse
import sys
import math
import time
from itertools import permutations

import treeswift
from scipy.stats import binomtest

# ── Genetic code ──────────────────────────────────────────────────────────────
GENETIC_CODE: dict[str, str] = {
    'AAA': 'K', 'AAC': 'N', 'AAG': 'K', 'AAT': 'N',
    'ACA': 'T', 'ACC': 'T', 'ACG': 'T', 'ACT': 'T',
    'AGA': 'R', 'AGC': 'S', 'AGG': 'R', 'AGT': 'S',
    'ATA': 'I', 'ATC': 'I', 'ATG': 'M', 'ATT': 'I',
    'CAA': 'Q', 'CAC': 'H', 'CAG': 'Q', 'CAT': 'H',
    'CCA': 'P', 'CCC': 'P', 'CCG': 'P', 'CCT': 'P',
    'CGA': 'R', 'CGC': 'R', 'CGG': 'R', 'CGT': 'R',
    'CTA': 'L', 'CTC': 'L', 'CTG': 'L', 'CTT': 'L',
    'GAA': 'E', 'GAC': 'D', 'GAG': 'E', 'GAT': 'D',
    'GCA': 'A', 'GCC': 'A', 'GCG': 'A', 'GCT': 'A',
    'GGA': 'G', 'GGC': 'G', 'GGG': 'G', 'GGT': 'G',
    'GTA': 'V', 'GTC': 'V', 'GTG': 'V', 'GTT': 'V',
    'TAA': '*', 'TAC': 'Y', 'TAG': '*', 'TAT': 'Y',
    'TCA': 'S', 'TCC': 'S', 'TCG': 'S', 'TCT': 'S',
    'TGA': '*', 'TGC': 'C', 'TGG': 'W', 'TGT': 'C',
    'TTA': 'L', 'TTC': 'F', 'TTG': 'L', 'TTT': 'F',
}

# Sorted list of 61 sense codons; stop codons excluded from state space
SENSE_CODONS: list[str] = sorted(c for c, aa in GENETIC_CODE.items() if aa != '*')
CODON_IDX: dict[str, int] = {c: i for i, c in enumerate(SENSE_CODONS)}
N_SC = len(SENSE_CODONS)          # 61
ALL_MASK: int = (1 << N_SC) - 1   # bitmask with all 61 sense codons set

# IUPAC ambiguity expansion
IUPAC: dict[str, list[str]] = {
    'A': ['A'], 'C': ['C'], 'G': ['G'], 'T': ['T'],
    'R': ['A', 'G'], 'Y': ['C', 'T'], 'S': ['G', 'C'],
    'W': ['A', 'T'], 'K': ['G', 'T'], 'M': ['A', 'C'],
    'B': ['C', 'G', 'T'], 'D': ['A', 'G', 'T'],
    'H': ['A', 'C', 'T'], 'V': ['A', 'C', 'G'],
    'N': ['A', 'C', 'G', 'T'],
}


def codon_to_mask(codon: str) -> int:
    """Expand a (possibly ambiguous) codon to a bitmask over SENSE_CODONS."""
    bases = [IUPAC.get(c, [c]) for c in codon.upper()]
    mask = 0
    for b1 in bases[0]:
        for b2 in bases[1]:
            for b3 in bases[2]:
                idx = CODON_IDX.get(b1 + b2 + b3)
                if idx is not None:
                    mask |= (1 << idx)
    return mask


def mask_pick(mask: int) -> str | None:
    """Pick the lowest-index sense codon from a bitmask (deterministic)."""
    if not mask:
        return None
    return SENSE_CODONS[(mask & -mask).bit_length() - 1]


# ── Nei-Gojobori site counting ────────────────────────────────────────────────
def _count_sites(codon: str) -> tuple[float, float]:
    """Return (syn_sites, nonsyn_sites) for a single sense codon."""
    aa = GENETIC_CODE[codon]
    s = n = 0.0
    for pos in range(3):
        sc = nc = 0
        for nuc in 'ACGT':
            if nuc == codon[pos]:
                continue
            alt = codon[:pos] + nuc + codon[pos + 1:]
            alt_aa = GENETIC_CODE.get(alt)
            if alt_aa is None:
                continue
            if alt_aa == '*':
                nc += 1
            elif alt_aa == aa:
                sc += 1
            else:
                nc += 1
        total = sc + nc
        if total:
            s += sc / total
            n += nc / total
    return s, n


SITES: dict[str, tuple[float, float]] = {c: _count_sites(c) for c in SENSE_CODONS}


# ── Change classification (pathway averaging for multi-nt changes) ─────────────
_classify_cache: dict[tuple[str, str], tuple[float | None, float | None]] = {}


def classify_change(anc: str, desc: str) -> tuple[float | None, float | None]:
    """
    Return (syn_frac, nonsyn_frac) for a codon change, averaged over all
    mutational pathways.  Returns (None, None) for invalid / stop-codon changes.
    For a 1-nt change the fractions are 0.0 or 1.0.
    """
    key = (anc, desc)
    if key in _classify_cache:
        return _classify_cache[key]

    if anc == desc:
        _classify_cache[key] = (None, None)
        return (None, None)

    aa_a = GENETIC_CODE.get(anc)
    aa_d = GENETIC_CODE.get(desc)
    if not aa_a or not aa_d or aa_a == '*' or aa_d == '*':
        _classify_cache[key] = (None, None)
        return (None, None)

    diffs = [(i, anc[i], desc[i]) for i in range(3) if anc[i] != desc[i]]

    if len(diffs) == 1:
        result = (1.0, 0.0) if aa_a == aa_d else (0.0, 1.0)
        _classify_cache[key] = result
        return result

    # Multi-nucleotide change: average over all orderings of individual steps
    total_syn = total_nonsyn = 0.0
    n_paths = 0
    n_steps = len(diffs)
    for perm in permutations(diffs):
        cur = anc
        path_ok = True
        path_syn = path_nonsyn = 0
        for pos, _, new_nuc in perm:
            nxt = cur[:pos] + new_nuc + cur[pos + 1:]
            a1 = GENETIC_CODE.get(cur)
            a2 = GENETIC_CODE.get(nxt)
            if not a1 or not a2 or a1 == '*' or a2 == '*':
                path_ok = False
                break
            if a1 == a2:
                path_syn += 1
            else:
                path_nonsyn += 1
            cur = nxt
        if path_ok:
            total_syn += path_syn
            total_nonsyn += path_nonsyn
            n_paths += 1

    if n_paths == 0:
        _classify_cache[key] = (None, None)
        return (None, None)

    result = (total_syn / (n_paths * n_steps), total_nonsyn / (n_paths * n_steps))
    _classify_cache[key] = result
    return result


# ── FASTA reader ──────────────────────────────────────────────────────────────
def read_fasta(path: str) -> dict[str, str]:
    seqs: dict[str, str] = {}
    label = None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith('>'):
                label = line[1:]
            elif label is not None:
                seqs[label] = line.upper()
    return seqs


# ── Main ──────────────────────────────────────────────────────────────────────
def main() -> None:
    p = argparse.ArgumentParser(
        description="Per-codon dN/dS via Fitch parsimony on a large phylogeny."
    )
    p.add_argument("--tree",  default="tree-with-seq-id-tips.nwk",
                   help="Newick tree file (default: tree-with-seq-id-tips.nwk)")
    p.add_argument("--aln",   default="tree-with-seq-id-tips.fasta",
                   help="Codon-aligned FASTA (default: tree-with-seq-id-tips.fasta)")
    p.add_argument("--internal-only", action="store_true",
                   help="Count substitutions on internal branches only "
                        "(recommended for intra-species data to avoid inflation "
                        "from segregating polymorphisms at terminal branches).")
    args = p.parse_args()

    fasta_path    = args.aln
    tree_path     = args.tree
    internal_only = args.internal_only
    N_CODONS      = 6

    t0 = time.time()

    # 1. Read sequences and build per-tip codon bitmask tuples
    print("Reading sequences …", flush=True)
    seqs = read_fasta(fasta_path)
    print(f"  {len(seqs):,} sequences", flush=True)

    tip_masks: dict[str, tuple[int, ...]] = {}
    for label, seq in seqs.items():
        if len(seq) < N_CODONS * 3:
            continue
        tip_masks[label] = tuple(
            codon_to_mask(seq[i * 3: i * 3 + 3]) for i in range(N_CODONS)
        )
    del seqs
    print(f"  {len(tip_masks):,} tips with valid-length sequences  "
          f"({time.time()-t0:.0f}s)", flush=True)

    # 2. Load tree
    print("Reading tree …", flush=True)
    tree = treeswift.read_tree_newick(tree_path)
    print(f"  Tree loaded  ({time.time()-t0:.0f}s)", flush=True)

    # 3. Fitch parsimony — bottom-up pass
    # Each node gets _m: tuple of N_CODONS bitmasks
    print("Fitch parsimony — bottom-up …", flush=True)
    for node in tree.traverse_postorder():
        if node.is_leaf():
            m = tip_masks.get(node.label)
            node._m = m if m is not None else tuple([ALL_MASK] * N_CODONS)
        else:
            # Start with intersection; fall back to union per codon position
            inter = [ALL_MASK] * N_CODONS
            union = [0]        * N_CODONS
            for child in node.children:
                for i in range(N_CODONS):
                    inter[i] &= child._m[i]
                    union[i] |= child._m[i]
            node._m = tuple(inter[i] if inter[i] else union[i] for i in range(N_CODONS))

    print(f"  Bottom-up done  ({time.time()-t0:.0f}s)", flush=True)

    # 4. Top-down pass: assign states and accumulate counts
    # _a: tuple of N_CODONS codon strings (or None)
    print("Top-down assignment & counting …", flush=True)

    syn_ch    = [0.0] * N_CODONS   # synonymous changes per codon site
    nonsyn_ch = [0.0] * N_CODONS   # nonsynonymous changes per codon site
    syn_st    = [0.0] * N_CODONS   # synonymous sites accumulated from leaves
    nonsyn_st = [0.0] * N_CODONS   # nonsynonymous sites accumulated from leaves

    # Assign root state
    root = tree.root
    root._a = tuple(mask_pick(root._m[i]) for i in range(N_CODONS))
    del root._m

    for node in tree.traverse_preorder():
        if node.parent is None:
            continue  # root already handled

        par_a = node.parent._a

        # Assign state: keep parent state if consistent, else pick lowest in mask
        assigned = []
        for i in range(N_CODONS):
            ps = par_a[i]
            m  = node._m[i]
            if ps is not None and m and (m >> CODON_IDX[ps]) & 1:
                assigned.append(ps)          # no change on this branch
            else:
                assigned.append(mask_pick(m))  # change (or unknown parent)
        node._a = tuple(assigned)
        del node._m                          # free bottom-up mask

        # Count changes on this branch (skip terminal branches in internal-only mode)
        if not (internal_only and node.is_leaf()):
            for i in range(N_CODONS):
                anc  = par_a[i]
                desc = node._a[i]
                if anc and desc and anc != desc:
                    sf, nf = classify_change(anc, desc)
                    if sf is not None:
                        syn_ch[i]    += sf
                        nonsyn_ch[i] += nf

        # Accumulate synonymous / nonsynonymous sites from leaf nodes
        if node.is_leaf():
            for i in range(N_CODONS):
                c = node._a[i]
                if c:
                    s, n = SITES[c]
                    syn_st[i]    += s
                    nonsyn_st[i] += n

    print(f"  Top-down done  ({time.time()-t0:.0f}s)", flush=True)

    # 5. Results
    alpha   = 0.05
    bonf    = alpha / N_CODONS

    mode_label = "internal branches only" if internal_only else "all branches"
    print(f"\n=== Per-codon dN/dS  (Nei-Gojobori counting + Fitch parsimony, {mode_label}) ===")
    print(f"Bonferroni-corrected significance threshold: "
          f"p < {bonf:.4f}  (α={alpha}, {N_CODONS} tests)\n")

    # Wuhan reference (NC_045512.2, spike nt 23603-23620): PRRAR·S
    WUHAN_REF = 'CCTCGGCGGGCACGTAGT'
    ref_codons = [WUHAN_REF[i * 3: i * 3 + 3] for i in range(N_CODONS)]

    hdr = (f"{'Codon':>5}  {'Ref-AA':>6}  {'dN':>8}  {'dS':>8}  {'dN/dS':>8}  "
           f"{'Syn Δ':>8}  {'Non Δ':>8}  {'Syn sites':>10}  {'Non sites':>10}  "
           f"{'p-value':>12}  {'Call':>10}")
    print(hdr)
    print("─" * len(hdr))

    for i in range(N_CODONS):
        ref_aa  = GENETIC_CODE.get(ref_codons[i], '?')
        sc      = syn_ch[i]
        nc      = nonsyn_ch[i]
        ss      = syn_st[i]
        ns      = nonsyn_st[i]

        if ss > 0 and ns > 0:
            dS    = sc / ss
            dN    = nc / ns
            omega = dN / dS if dS > 0 else float('inf')
        else:
            dS = dN = omega = float('nan')

        total = sc + nc
        if total >= 1 and ss + ns > 0:
            p_nonsyn = ns / (ss + ns)
            res      = binomtest(round(nc), round(total), p_nonsyn, alternative='two-sided')
            p_val    = res.pvalue
        else:
            p_val = float('nan')

        if math.isnan(p_val):
            call = 'insufficient data'
        elif p_val < bonf:
            call = 'POSITIVE' if (not math.isnan(omega) and omega > 1) else 'PURIFYING'
        elif p_val < alpha:
            call = 'suggestive+'  if (not math.isnan(omega) and omega > 1) else 'suggestive-'
        else:
            call = 'neutral'

        print(f"{i+1:>5}  {ref_aa:>6}  {dN:>8.4f}  {dS:>8.4f}  {omega:>8.4f}  "
              f"{sc:>8.1f}  {nc:>8.1f}  {ss:>10.0f}  {ns:>10.0f}  "
              f"{p_val:>12.3e}  {call:>10}")

    print(f"\nTotal runtime: {time.time()-t0:.0f}s")


if __name__ == '__main__':
    main()
