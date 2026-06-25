"""
selection.py
============
Shared utilities for codon-level selection analysis on large phylogenies.

Provides the genetic code, IUPAC handling, alignment loading, Fitch
parsimony ancestral reconstruction, and substitution counting used by
the codon-selection CLI tools.
"""

import gzip
import logging
import math
from itertools import permutations

log = logging.getLogger(__name__)

# ── Genetic code ───────────────────────────────────────────────────────────────

CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

BASES = "ACGT"

# IUPAC ambiguity codes → bitmask  (A=1, C=2, G=4, T=8)
IUPAC: dict[str, int] = {
    "A": 0b0001, "C": 0b0010, "G": 0b0100, "T": 0b1000,
    "U": 0b1000,  # treat RNA U as T
    "R": 0b0101, "Y": 0b1010, "S": 0b0110, "W": 0b1001,
    "K": 0b1100, "M": 0b0011, "B": 0b1110, "D": 0b1101,
    "H": 0b1011, "V": 0b0111, "N": 0b1111,
    "-": 0b1111, "?": 0b1111,
}
ALL_STATES = 0b1111

# Bitmask → canonical unambiguous base (lowest-bit wins for ties)
MASK_TO_BASE: dict[int, str] = {}
for _b, _m in [("A", 1), ("C", 2), ("G", 4), ("T", 8)]:
    MASK_TO_BASE[_m] = _b
for _mask in range(1, 16):
    if _mask not in MASK_TO_BASE:
        for _b, _bm in [("A", 1), ("C", 2), ("G", 4), ("T", 8)]:
            if _mask & _bm:
                MASK_TO_BASE[_mask] = _b
                break


# ── Expected N and S sites (Nei-Gojobori 1986) ────────────────────────────────

def expected_ns(codon: str) -> tuple[float, float]:
    """
    Return (N, S) — expected nonsynonymous and synonymous sites — for
    a codon using the Nei-Gojobori (1986) counting method.
    N + S == 3 by definition.
    """
    codon = codon.upper()
    if codon not in CODON_TABLE or CODON_TABLE[codon] == "*":
        return 3.0, 0.0

    ref_aa = CODON_TABLE[codon]
    syn_frac = 0.0

    for pos in range(3):
        syn_count = 0
        valid_count = 0
        for alt in BASES:
            if alt == codon[pos]:
                continue
            alt_codon = codon[:pos] + alt + codon[pos + 1:]
            if alt_codon not in CODON_TABLE:
                continue
            alt_aa = CODON_TABLE[alt_codon]
            if alt_aa == "*":
                continue  # Nei-Gojobori ignores stop-codon paths in denominator
            valid_count += 1
            if alt_aa == ref_aa:
                syn_count += 1
        if valid_count > 0:
            syn_frac += syn_count / valid_count

    S = syn_frac
    N = 3.0 - S
    return N, S


# ── Jukes-Cantor correction ────────────────────────────────────────────────────

def jukes_cantor(count: float, sites: float) -> float:
    """
    Apply the Jukes-Cantor (1969) correction: d = -3/4 * ln(1 - 4p/3).
    Returns inf if saturated (p >= 0.75), 0.0 if count == 0.
    """
    if sites <= 0.0 or count <= 0.0:
        return 0.0
    p = count / sites
    if p >= 0.75:
        return math.inf
    return -0.75 * math.log(1.0 - (4.0 / 3.0) * p)


# ── Alignment loading ──────────────────────────────────────────────────────────

def load_codon_seqs(path: str, start: int = 0) -> dict[str, str]:
    """
    Stream a (possibly gzipped) FASTA and return {seq_id: codon_string}.

    `start` is the 0-based index of the first base of the codon within each
    sequence.  If the file is already a 3-column alignment, use start=0.

    Memory: ~50-80 bytes per sequence in CPython (name + 3-char string).
    For 12 M sequences with 20-char IDs expect ~1-2 GB.
    Tip: run `seqkit subseq -r START:END aln.fa > codon.fa` first.
    """
    log.info("Loading sequences from %s (codon offset %d)…", path, start)
    opener = gzip.open if path.endswith(".gz") else open
    seqs: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []

    def _flush():
        if name is not None:
            seq = "".join(chunks).upper()
            seqs[name] = seq[start : start + 3]

    with opener(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                _flush()
                name = line[1:]  # keep full header — some names contain spaces
                chunks = []
            else:
                chunks.append(line)
    _flush()

    log.info("  Loaded %d sequences.", len(seqs))
    return seqs


# ── Tree loading ───────────────────────────────────────────────────────────────

def load_tree(path: str, seqs: dict[str, str]):
    """
    Load a Newick tree (possibly gzipped) and warn about label mismatches
    with the provided sequence dict.

    Returns the treeswift tree object.
    """
    try:
        import treeswift as ts
    except ImportError:
        raise ImportError("treeswift is not installed.  Run: pip install treeswift")

    log.info("Loading tree from %s…", path)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        tree = ts.read_tree_newick(fh.read())

    n_tips = sum(1 for _ in tree.traverse_leaves())
    log.info("  Tree has %d tips.", n_tips)

    tree_labels = {n.label for n in tree.traverse_leaves()}
    aln_labels  = set(seqs.keys())
    missing_in_aln  = tree_labels - aln_labels
    missing_in_tree = aln_labels  - tree_labels
    if missing_in_aln:
        log.warning(
            "%d tree tips have no sequence in the alignment (will be treated as N).",
            len(missing_in_aln),
        )
    if missing_in_tree:
        log.warning(
            "%d alignment sequences have no matching tree tip (will be ignored).",
            len(missing_in_tree),
        )

    return tree


# ── Fitch parsimony ────────────────────────────────────────────────────────────

ALL_SENSE_CODONS: frozenset[str] = frozenset(
    c for c, aa in CODON_TABLE.items() if aa != "*"
)


def _expand_codon(codon: str) -> frozenset[str]:
    """Expand an (possibly ambiguous) codon to all matching sense codons."""
    bases = []
    for ch in codon:
        mask = IUPAC.get(ch, ALL_STATES)
        bases.append([b for b, bm in (("A", 1), ("C", 2), ("G", 4), ("T", 8)) if mask & bm])
    result = {
        b1 + b2 + b3
        for b1 in bases[0]
        for b2 in bases[1]
        for b3 in bases[2]
        if CODON_TABLE.get(b1 + b2 + b3, "*") != "*"
    }
    return frozenset(result) if result else ALL_SENSE_CODONS


def run_fitch(tree, seqs: dict[str, str]) -> None:
    """
    Attach ancestral codon states to every node using Fitch parsimony,
    operating on sense codons as atomic states (not per-nucleotide).

    After this call every node has:
        node.anc  – str  (single resolved sense codon)

    Uses TreeSwift's iterative traversal — safe for million-tip trees.
    """
    # ── Postorder: propagate possible codon sets from tips to root ─────────────
    log.info("Fitch postorder pass…")
    for node in tree.traverse_postorder():
        if node.is_leaf():
            codon = seqs.get(node.label, "NNN")
            node.fitch_set = _expand_codon(codon)
        else:
            child_sets = [c.fitch_set for c in node.children]
            intersection = child_sets[0].intersection(*child_sets[1:])
            node.fitch_set = intersection if intersection else frozenset().union(*child_sets)

    # ── Preorder: resolve root, then propagate definite states downward ────────
    log.info("Fitch preorder pass…")
    root = tree.root

    # Root: pick the codon present in the most children's Fitch sets.
    root_set = root.fitch_set
    if len(root_set) == 1:
        root.anc = next(iter(root_set))
    else:
        best_c = min(root_set)  # deterministic fallback
        best_count = -1
        for c in root_set:
            count = sum(1 for ch in root.children if c in ch.fitch_set)
            if count > best_count:
                best_count, best_c = count, c
        root.anc = best_c

    for node in tree.traverse_preorder():
        if node.is_root():
            continue
        parent_codon = node.parent.anc
        fset = node.fitch_set
        if parent_codon in fset:
            node.anc = parent_codon          # no change on this branch
        else:
            # Pick the set member with fewest nucleotide differences from parent.
            best_c = min(fset)               # deterministic fallback
            best_d = 4
            for c in fset:
                d = sum(a != b for a, b in zip(parent_codon, c))
                if d < best_d:
                    best_d, best_c = d, c
            node.anc = best_c


# ── Branch substitution classification and counting ───────────────────────────

def classify_branch(anc_codon: str, der_codon: str) -> tuple[float, float]:
    """
    Return (nonsyn, syn) counts for a single branch change, averaged over
    all intermediate pathways for multi-nucleotide changes (Nei-Gojobori).

    Returns (0.0, 0.0) if either codon is invalid or involves a stop.
    """
    if anc_codon == der_codon:
        return 0.0, 0.0
    for c in (anc_codon, der_codon):
        if c not in CODON_TABLE or CODON_TABLE[c] == "*":
            return 0.0, 0.0

    diff_pos = [i for i in range(3) if anc_codon[i] != der_codon[i]]

    total_ns = 0.0
    total_s = 0.0
    n_valid_paths = 0

    for perm in permutations(diff_pos):
        current = list(anc_codon)
        path_ns = 0.0
        path_s = 0.0
        valid = True
        for pos in perm:
            prev = "".join(current)
            current[pos] = der_codon[pos]
            nxt = "".join(current)
            if nxt not in CODON_TABLE or CODON_TABLE[nxt] == "*":
                valid = False
                break
            if CODON_TABLE[prev] == CODON_TABLE[nxt]:
                path_s += 1.0
            else:
                path_ns += 1.0
        if valid:
            total_ns += path_ns
            total_s += path_s
            n_valid_paths += 1

    if n_valid_paths == 0:
        return 0.0, 0.0
    return total_ns / n_valid_paths, total_s / n_valid_paths


def count_substitutions(
    tree, internal_only: bool = False
) -> tuple[float, float, int, int]:
    """
    Walk every branch of the tree and accumulate synonymous and
    nonsynonymous substitution counts.

    Parameters
    ----------
    internal_only : bool
        If True, skip terminal branches (tip → parent). Recommended for
        intra-species data to avoid inflation from segregating variants.

    Returns
    -------
    (dn, ds, skipped, n_branches)
        dn, ds are floats (fractional due to multi-hit pathway averaging).
        skipped is the count of branches where both codons couldn't be
        unambiguously determined.
        n_branches is the total number of branches examined (including
        unchanged ones), used for proper JC normalization.
    """
    log.info(
        "Counting substitutions%s…",
        " (internal branches only)" if internal_only else "",
    )
    dn = ds = 0.0
    skipped = 0
    n_branches = 0

    for node in tree.traverse_postorder():
        if node.is_root():
            continue
        if internal_only and node.is_leaf():
            continue

        n_branches += 1
        anc_codon = node.parent.anc
        der_codon = node.anc

        if anc_codon == der_codon:
            continue

        branch_dn, branch_ds = classify_branch(anc_codon, der_codon)
        if branch_dn == 0.0 and branch_ds == 0.0 and anc_codon != der_codon:
            skipped += 1
            continue

        dn += branch_dn
        ds += branch_ds

    return dn, ds, skipped, n_branches
