"""
Helpers for Steiner triple systems and Latin squares as strongly regular graphs.

  parse_sts(line)         "a,b,c;..."  -> list of triples
  check_sts(blocks, v)    every pair in exactly one block
  pasch_configs(blocks)   list of Pasch configurations (4 blocks on 6 points), brute force
  block_graph(blocks)     adjacency matrix: blocks adjacent when they meet
  latin_graph(L)          adjacency matrix on the n^2 cells: same row, column or symbol
"""
import itertools, numpy as np


def parse_sts(line):
    return [tuple(sorted(map(int, t.split(',')))) for t in line.strip().split(';') if t]


def check_sts(blocks, v):
    seen = set()
    for b in blocks:
        for p in itertools.combinations(b, 2):
            if p in seen: return False
            seen.add(p)
    return len(seen) == v * (v - 1) // 2 and len(blocks) == v * (v - 1) // 6


def pasch_configs(blocks):
    """All sets of 4 blocks spanning 6 points with every point on exactly 2 of them."""
    third = {}
    for b in blocks:
        a, c, d = b
        third[(a, c)] = third[(c, a)] = d; third[(a, d)] = third[(d, a)] = c; third[(c, d)] = third[(d, c)] = a
    bl = set(blocks); out = set()
    by_pt = {}
    for b in blocks:
        for p in b: by_pt.setdefault(p, []).append(b)
    for p, bs in by_pt.items():
        for b1, b2 in itertools.combinations(bs, 2):
            x = [q for q in b1 if q != p]; y = [q for q in b2 if q != p]
            for (a1, a2), (c1, c2) in [((x[0], x[1]), (y[0], y[1])), ((x[0], x[1]), (y[1], y[0]))]:
                if third[(a1, c1)] == third[(a2, c2)]:
                    z = third[(a1, c1)]
                    out.add(frozenset([b1, b2, tuple(sorted((a1, c1, z))), tuple(sorted((a2, c2, z)))]))
    return out


def block_graph(blocks):
    m = len(blocks); A = np.zeros((m, m), dtype=np.uint8)
    for i in range(m):
        for j in range(i + 1, m):
            if set(blocks[i]) & set(blocks[j]): A[i, j] = A[j, i] = 1
    return A


def latin_graph(L):
    n = len(L); A = np.zeros((n * n, n * n), dtype=np.uint8)
    cells = [(r, c, L[r][c]) for r in range(n) for c in range(n)]
    for i, (r, c, s) in enumerate(cells):
        for j, (r2, c2, s2) in enumerate(cells):
            if i != j and (r == r2 or c == c2 or s == s2): A[i, j] = 1
    return A
