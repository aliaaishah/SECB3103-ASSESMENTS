"""Task 2: multiple sequence alignment (centre-star), sum-of-pairs, entropy, conservation."""
from collections import Counter
from math import log2

from src.lab2.pairwise import align
from src.assignment1.matrices import BLOSUM62

GAP = "-"
GAP_PENALTY = -4          # linear gap penalty used together with BLOSUM62
MAX_ENTROPY = log2(20)    # 4.32 bits: a column that is uniform over 20 amino acids


# --------------------------------------------------------------------------- #
# Choosing the centre sequence (cheap: shared 3-mers, no alignment needed)
# --------------------------------------------------------------------------- #
def _kmers(seq, k=3):
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def choose_centre(sequences):
    """Index of the sequence sharing most 3-mers with all others (O(n^2 * L))."""
    if len(sequences) <= 2:
        return 0
    sets = [_kmers(s) for s in sequences]
    totals = [sum(len(a & b) for j, b in enumerate(sets) if j != i) for i, a in enumerate(sets)]
    return max(range(len(sequences)), key=lambda i: totals[i])


# --------------------------------------------------------------------------- #
# Task 2.1  build_msa
# --------------------------------------------------------------------------- #
def build_msa(sequences):
    """Centre-star progressive alignment.

    1. pick the centre sequence (most shared 3-mers);
    2. align every other sequence to the centre with our own Needleman-Wunsch
       (BLOSUM62, linear gap);
    3. merge the pairwise alignments with "once a gap, always a gap": the gaps
       inserted into the centre are the maximum requested by any sequence.

    Returns the aligned sequences in the *input order*, all of equal length.
    """
    seqs = [s.upper() for s in sequences]
    if not seqs:
        return []
    if len(seqs) == 1:
        return seqs[:]
    c = choose_centre(seqs)
    centre = seqs[c]
    L = len(centre)

    ins = {}      # seq index -> {k: inserted residues before centre residue k}
    col = {}      # seq index -> {k: residue (or '-') aligned to centre residue k}
    for idx, s in enumerate(seqs):
        if idx == c:
            continue
        res = align(centre, s, "global", gap=GAP_PENALTY, subst=BLOSUM62)
        ins[idx], col[idx] = {}, {}
        k = 0
        for ca, sa in zip(res.aligned1, res.aligned2):
            if ca == GAP:
                ins[idx].setdefault(k, []).append(sa)
            else:
                col[idx][k] = sa
                k += 1

    width = [max([len(ins[i].get(k, [])) for i in ins] + [0]) for k in range(L + 1)]

    rows = []
    for idx, s in enumerate(seqs):
        parts = []
        for k in range(L + 1):
            if idx == c:
                parts.append(GAP * width[k])
            else:
                extra = ins[idx].get(k, [])
                parts.append("".join(extra) + GAP * (width[k] - len(extra)))
            if k < L:
                parts.append(centre[k] if idx == c else col[idx][k])
        rows.append("".join(parts))
    return rows


# --------------------------------------------------------------------------- #
# Task 2.2  sum-of-pairs
# --------------------------------------------------------------------------- #
def sp_score(alignment, match=2, mismatch=-1, gap=-2):
    """Sum over every column and every pair of rows; gap-gap pairs score 0."""
    total = 0
    n = len(alignment)
    for column in zip(*alignment):
        for i in range(n):
            a = column[i]
            for j in range(i + 1, n):
                b = column[j]
                if a == GAP and b == GAP:
                    continue
                if a == GAP or b == GAP:
                    total += gap
                elif a == b:
                    total += match
                else:
                    total += mismatch
    return total


# --------------------------------------------------------------------------- #
# Task 2.3 / 2.4  entropy and conservation
# --------------------------------------------------------------------------- #
def column_entropy(column):
    """Shannon entropy in bits of one column, ignoring gaps."""
    residues = [r for r in column if r != GAP]
    n = len(residues)
    if n == 0:
        return 0.0
    return -sum((c / n) * log2(c / n) for c in Counter(residues).values()) + 0.0


def column_conservation(alignment):
    """Per-column table: (conservation, gap_fraction) for every column."""
    n = len(alignment)
    out = []
    for column in zip(*alignment):
        gap_frac = sum(1 for r in column if r == GAP) / n
        out.append((MAX_ENTROPY - column_entropy(column), gap_frac))
    return out


def conservation_score(alignment, gap_limit=0.5):
    """Mean of (log2(20) - entropy) over the columns with at most 50 % gaps."""
    values = [c for c, g in column_conservation(alignment) if g <= gap_limit]
    return sum(values) / len(values) if values else 0.0
