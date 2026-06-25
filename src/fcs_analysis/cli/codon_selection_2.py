#!/usr/bin/env python3
"""
Per-codon dN/dS selection analysis via Fitch parsimony on a large phylogenetic tree.

Method (Nei-Gojobori counting):
  - Bottom-up Fitch parsimony assigns a set of possible sense codons to every node.
  - Top-down pass assigns a single codon state per node and counts changes on each branch.
  - Multi-nucleotide changes are handled by averaging over all substitution pathways.
  - dN/dS is computed per codon site with Jukes-Cantor correction; a chi-square test
    checks departure from neutrality (null: fraction of nonsyn changes == fraction of
    nonsyn sites).  Raw fractional syn/nonsyn counts are used directly (no rounding).
  - Sites are accumulated as the branch-average (ancestor + descendant) / 2 per the
    standard Nei-Gojobori approach, for every branch included in the change count.
  - Bonferroni-corrected significance threshold is noted in the output.

Tips absent from the FASTA are treated as having unknown state (no constraint).
IUPAC ambiguity codes are expanded to sets of unambiguous codons.
"""

import argparse
import math
import time
from itertools import permutations

import treeswift
from scipy.stats import chisquare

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


# ── Jukes-Cantor correction ───────────────────────────────────────────────────
def _jc_correct(p: float) -> float:
    """Apply Jukes-Cantor correction to a raw substitution proportion p."""
    x = 1.0 - (4.0 / 3.0) * p
    if x <= 0.0:
        return float('inf')
    return -0.75 * math.log(x)


# ── FASTA reader ──────────────────────────────────────────────────────────────
def read_fasta(path: str) -> dict[str, str]:
    seqs: dict[str, str] = {}
    label = None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith('>'):
                label = line[1:]
            elif label is not None and line:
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
    n_short = n_long = 0
    for label, seq in seqs.items():
        if len(seq) < N_CODONS * 3:
            n_short += 1
            continue
        if len(seq) > N_CODONS * 3:
            n_long += 1
        tip_masks[label] = tuple(
            codon_to_mask(seq[i * 3: i * 3 + 3]) for i in range(N_CODONS)
        )
    del seqs
    if n_short:
        print(f"  WARNING: {n_short:,} sequences shorter than {N_CODONS * 3} nt skipped.",
              flush=True)
    if n_long:
        print(f"  WARNING: {n_long:,} sequences longer than {N_CODONS * 3} nt "
              f"truncated to first {N_CODONS} codons.", flush=True)
    print(f"  {len(tip_masks):,} tips with valid-length sequences  "
          f"({time.time()-t0:.0f}s)", flush=True)

    # 2. Load tree
    print("Reading tree …", flush=True)
    tree = treeswift.read_tree_newick(tree_path)
    print(f"  Tree loaded  ({time.time()-t0:.0f}s)", flush=True)

    # Warn about tree tips that have no matching FASTA sequence
    n_tips_total = n_unmatched = 0
    for node in tree.traverse_leaves():
        n_tips_total += 1
        if node.label not in tip_masks:
            n_unmatched += 1
    if n_unmatched:
        print(f"  WARNING: {n_unmatched:,} of {n_tips_total:,} tree tips have no "
              f"matching FASTA sequence and will be treated as unknown state.",
              flush=True)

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

    # Assign root state: prefer the codon from the root's Fitch set that appears
    # in the most children's Fitch sets, to minimise spurious changes on root
    # daughter branches.  Falls back to lowest-index codon for singletons.
    root = tree.root
    root_assigned = []
    for i in range(N_CODONS):
        root_m = root._m[i]
        if not root_m or not (root_m & (root_m - 1)):   # empty or singleton
            root_assigned.append(mask_pick(root_m))
        else:
            best_c: str | None = None
            best_count = -1
            tmp = root_m
            while tmp:
                bit = tmp & -tmp
                c = SENSE_CODONS[bit.bit_length() - 1]
                count = sum(1 for ch in root.children if (ch._m[i] >> CODON_IDX[c]) & 1)
                if count > best_count:
                    best_count, best_c = count, c
                tmp &= tmp - 1
            root_assigned.append(best_c)
    root._a = tuple(root_assigned)
    del root._m

    for node in tree.traverse_preorder():
        if node.parent is None:
            continue  # root already handled

        par_a = node.parent._a

        # Assign state: keep parent state if consistent with Fitch set.  When not,
        # pick the set member with fewest nucleotide differences from the parent to
        # reduce substitution-direction bias from arbitrary tie-breaking.
        assigned = []
        for i in range(N_CODONS):
            ps = par_a[i]
            m  = node._m[i]
            if ps is not None and m and (m >> CODON_IDX[ps]) & 1:
                assigned.append(ps)          # no change on this branch
            elif ps is not None and m:
                # Parent codon not in Fitch set: pick closest member.
                best_c: str | None = None
                best_d = 4
                tmp = m
                while tmp:
                    bit = tmp & -tmp
                    c = SENSE_CODONS[bit.bit_length() - 1]
                    d = sum(a != b for a, b in zip(ps, c))
                    if d < best_d:
                        best_d, best_c = d, c
                    tmp &= tmp - 1
                assigned.append(best_c)
            else:
                assigned.append(mask_pick(m))  # unknown parent state
        node._a = tuple(assigned)
        del node._m                          # free bottom-up mask

        # Count changes and accumulate sites per branch.
        # Standard NG: sites = average of ancestor and descendant for each branch.
        # Only include branches that are counted for changes (respects --internal-only).
        if not (internal_only and node.is_leaf()):
            for i in range(N_CODONS):
                anc  = par_a[i]
                desc = node._a[i]
                if anc and desc:
                    s_a, n_a = SITES[anc]
                    s_d, n_d = SITES[desc]
                    syn_st[i]    += (s_a + s_d) / 2
                    nonsyn_st[i] += (n_a + n_d) / 2
                    if anc != desc:
                        sf, nf = classify_change(anc, desc)
                        if sf is not None:
                            assert nf is not None
                            syn_ch[i]    += sf
                            nonsyn_ch[i] += nf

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
            dS    = _jc_correct(sc / ss)
            dN    = _jc_correct(nc / ns)
            omega = dN / dS if math.isfinite(dS) and dS > 0 else float('inf')
        else:
            dS = dN = omega = float('nan')

        total = sc + nc
        if total >= 1 and ss + ns > 0:
            p_nonsyn = ns / (ss + ns)
            exp_nc   = total * p_nonsyn
            exp_sc   = total * (1.0 - p_nonsyn)
            if exp_nc > 0 and exp_sc > 0:
                _, p_val = chisquare([nc, sc], f_exp=[exp_nc, exp_sc])
            else:
                p_val = float('nan')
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
