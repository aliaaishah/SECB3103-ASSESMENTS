"""Pairwise sequence alignment written from scratch (no alignment library).

* Needleman-Wunsch  -> global alignment
* Smith-Waterman    -> local alignment

Linear gap penalty.  The scoring scheme is either simple (match / mismatch)
or a full substitution matrix passed in as ``subst`` (dict of dicts), which the
Assignment 1 pipeline uses with BLOSUM62.

Complexity: O(n*m) time and memory for sequences of length n and m.
"""
from dataclasses import dataclass, field


@dataclass
class Alignment:
    mode: str
    seq1: str
    seq2: str
    score: float
    aligned1: str
    aligned2: str
    matrix: list = field(repr=False)
    path: list = field(repr=False)          # [(i, j), ...] from start to end cell

    @property
    def length(self):
        return len(self.aligned1)

    @property
    def matches(self):
        return sum(a == b and a != "-" for a, b in zip(self.aligned1, self.aligned2))

    @property
    def mismatches(self):
        return sum(a != b and a != "-" and b != "-" for a, b in zip(self.aligned1, self.aligned2))

    @property
    def gaps(self):
        return sum(a == "-" or b == "-" for a, b in zip(self.aligned1, self.aligned2))

    @property
    def identity(self):
        return self.matches / self.length if self.length else 0.0

    @property
    def match_line(self):
        out = []
        for a, b in zip(self.aligned1, self.aligned2):
            out.append("|" if a == b and a != "-" else (" " if "-" in (a, b) else "."))
        return "".join(out)


def clean_sequence(text):
    """Accept raw text or FASTA; return an upper-case sequence without spaces/digits."""
    lines = [l for l in text.strip().splitlines() if not l.startswith(">")]
    return "".join(ch for ch in "".join(lines).upper() if ch.isalpha())


def make_scorer(match=1, mismatch=-1, subst=None):
    if subst is None:
        return lambda a, b: match if a == b else mismatch
    return lambda a, b: subst.get(a, {}).get(b, mismatch)


def align(seq1, seq2, mode="global", match=1, mismatch=-1, gap=-2, subst=None):
    """Align two sequences.  ``mode`` is "global" or "local"."""
    if mode not in ("global", "local"):
        raise ValueError("mode must be 'global' or 'local'")
    local = mode == "local"
    n, m = len(seq1), len(seq2)
    s = make_scorer(match, mismatch, subst)

    # ---- 1. fill the matrix -------------------------------------------------
    H = [[0] * (m + 1) for _ in range(n + 1)]
    if not local:
        for i in range(1, n + 1):
            H[i][0] = i * gap
        H[0] = [j * gap for j in range(m + 1)]

    best, bi, bj = 0, 0, 0
    for i in range(1, n + 1):
        a = seq1[i - 1]
        if subst is None:
            sc = [match if a == c else mismatch for c in seq2]
        else:
            row = subst.get(a, {})
            sc = [row.get(c, mismatch) for c in seq2]
        prev, cur = H[i - 1], H[i]
        left = cur[0]
        for j in range(1, m + 1):
            v = prev[j - 1] + sc[j - 1]
            u = prev[j] + gap
            if u > v:
                v = u
            l = left + gap
            if l > v:
                v = l
            if local and v < 0:
                v = 0
            cur[j] = v
            left = v
            if local and v > best:
                best, bi, bj = v, i, j

    # ---- 2. trace back ------------------------------------------------------
    end = (bi, bj) if local else (n, m)
    score = best if local else H[n][m]
    i, j = end
    a1, a2, path = [], [], [(i, j)]
    while True:
        if i == 0 and j == 0:
            break
        if local and H[i][j] == 0:
            break
        if i > 0 and j > 0 and H[i][j] == H[i - 1][j - 1] + s(seq1[i - 1], seq2[j - 1]):
            a1.append(seq1[i - 1]); a2.append(seq2[j - 1]); i -= 1; j -= 1      # diagonal
        elif i > 0 and H[i][j] == H[i - 1][j] + gap:
            a1.append(seq1[i - 1]); a2.append("-"); i -= 1                       # up
        else:
            a1.append("-"); a2.append(seq2[j - 1]); j -= 1                       # left
        path.append((i, j))
    path.reverse()
    return Alignment(mode, seq1, seq2, score, "".join(reversed(a1)), "".join(reversed(a2)), H, path)


def global_align(seq1, seq2, **kw):
    return align(seq1, seq2, "global", **kw)


def local_align(seq1, seq2, **kw):
    return align(seq1, seq2, "local", **kw)
