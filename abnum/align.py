"""Global pairwise alignment with affine gaps, used to transfer a numbering scheme.

Implemented here rather than taken from a dependency so the numbering transfer is
auditable: the whole path from query sequence to assigned position numbers is in
this repository.
"""
from __future__ import annotations

from collections.abc import Iterator

AA = "ARNDCQEGHILKMFPSTWYVBZX*"

# BLOSUM62, rows/cols in AA order above.
_B62_ROWS = [
    "4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0 -2 -1  0 -4",
    "-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3 -1  0 -1 -4",
    "-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3  3  0 -1 -4",
    "-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3  4  1 -1 -4",
    "0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1 -3 -3 -2 -4",
    "-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2  0  3 -1 -4",
    "-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2  1  4 -1 -4",
    "0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3 -1 -2 -1 -4",
    "-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3  0  0 -1 -4",
    "-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3 -3 -3 -1 -4",
    "-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1 -4 -3 -1 -4",
    "-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2  0  1 -1 -4",
    "-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1 -3 -1 -1 -4",
    "-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1 -3 -3 -1 -4",
    "-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2 -2 -1 -2 -4",
    "1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2  0  0  0 -4",
    "0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0 -1 -1  0 -4",
    "-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3 -4 -3 -2 -4",
    "-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1 -3 -2 -1 -4",
    "0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4 -3 -2 -1 -4",
    "-2 -1  3  4 -3  0  1 -1  0 -3 -4  0 -3 -3 -2  0 -1 -4 -3 -3  4  1 -1 -4",
    "-1  0  0  1 -3  3  4 -2  0 -3 -3  1 -1 -3 -1  0 -1 -3 -2 -2  1  4 -1 -4",
    "0 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -2  0  0 -2 -1 -1 -1 -1 -1 -4",
    "-4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4  1",
]

BLOSUM62: dict[tuple[str, str], int] = {}
for _i, _row in enumerate(_B62_ROWS):
    for _j, _v in enumerate(_row.split()):
        BLOSUM62[(AA[_i], AA[_j])] = int(_v)


def score_pair(a: str, b: str) -> int:
    """Substitution score, falling back to the generic 'X' row for odd characters."""
    return BLOSUM62.get((a, b), BLOSUM62.get(("X", b), BLOSUM62.get((a, "X"), -1)))


def align_global(query: str, ref: str, gap_open: int = -11, gap_extend: int = -1):
    """Gotoh global alignment. Returns (aligned_query, aligned_ref, score).

    Affine gaps matter here: a single-residue indel inside a CDR should cost far less
    than several separate gaps, or the numbering transfer scatters insertions across
    the loop instead of placing them together.
    """
    n, m = len(query), len(ref)
    neg = float("-inf")
    # M: ends in match; X: gap in ref (query residue unpaired); Y: gap in query.
    M = [[neg] * (m + 1) for _ in range(n + 1)]
    X = [[neg] * (m + 1) for _ in range(n + 1)]
    Y = [[neg] * (m + 1) for _ in range(n + 1)]
    ptr_M = [[0] * (m + 1) for _ in range(n + 1)]
    ptr_X = [[0] * (m + 1) for _ in range(n + 1)]
    ptr_Y = [[0] * (m + 1) for _ in range(n + 1)]

    M[0][0] = 0
    for i in range(1, n + 1):
        X[i][0] = gap_open + (i - 1) * gap_extend
        ptr_X[i][0] = 1
    for j in range(1, m + 1):
        Y[0][j] = gap_open + (j - 1) * gap_extend
        ptr_Y[0][j] = 2

    for i in range(1, n + 1):
        qi = query[i - 1]
        for j in range(1, m + 1):
            s = score_pair(qi, ref[j - 1])
            cands = (M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1])
            best = max(cands)
            M[i][j] = best + s
            ptr_M[i][j] = cands.index(best)

            cands = (M[i - 1][j] + gap_open, X[i - 1][j] + gap_extend,
                     Y[i - 1][j] + gap_open)
            best = max(cands)
            X[i][j] = best
            ptr_X[i][j] = cands.index(best)

            cands = (M[i][j - 1] + gap_open, X[i][j - 1] + gap_open,
                     Y[i][j - 1] + gap_extend)
            best = max(cands)
            Y[i][j] = best
            ptr_Y[i][j] = cands.index(best)

    ends = (M[n][m], X[n][m], Y[n][m])
    state = ends.index(max(ends))
    score = max(ends)

    aq: list[str] = []
    ar: list[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        if state == 0:
            aq.append(query[i - 1])
            ar.append(ref[j - 1])
            state = ptr_M[i][j]
            i -= 1
            j -= 1
        elif state == 1:
            aq.append(query[i - 1])
            ar.append("-")
            state = ptr_X[i][j]
            i -= 1
        else:
            aq.append("-")
            ar.append(ref[j - 1])
            state = ptr_Y[i][j]
            j -= 1
        if i == 0 and j > 0:
            state = 2
        elif j == 0 and i > 0:
            state = 1
    return "".join(reversed(aq)), "".join(reversed(ar)), score


def iter_columns(aligned_a: str, aligned_b: str) -> Iterator[tuple[str, str]]:
    yield from zip(aligned_a, aligned_b)
