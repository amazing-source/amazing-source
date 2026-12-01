"""Pilot (PQ_NONEXISTENCE.md §8.1): branching of a naive line-by-line search of the 36-point core at b.
Result: about 2e8 inequivalent balanced second lines, so the core must be classified lattice-first.
Usage: python3 srg196_pilot_branching.py
"""
# Pilot for the 36-point core at b: how constrained is a second outer line, given a canonical first one?
# Point data: for each of the 12 lines L_j (j != i), either None (point misses L_j) or a column 0..2 (point of L_j).
# Same outer line: present points of a block use distinct columns.  Gram: same line 3 - |S'∩S'|;
# different lines 7 - |S'∩S'| - |A'∩A'|.  Constraints at two lines: |M| <= 3, 6x6 Gram PSD.
import random, itertools
import numpy as np
rng = random.Random(1)
def canonical_line():
    # balanced: point r misses the lines in group r; present points use columns 0,1 (missing column 2)
    pts = [[None] * 12 for _ in range(3)]
    for j in range(12):
        miss = j // 4
        present = [r for r in range(3) if r != miss]
        for col, r in enumerate(present):
            pts[r][j] = col
    return pts
def random_balanced_line():
    order = [0] * 4 + [1] * 4 + [2] * 4; rng.shuffle(order)
    pts = [[None] * 12 for _ in range(3)]
    for j in range(12):
        present = [r for r in range(3) if r != order[j]]
        cols = rng.sample(range(3), 2)
        for c, r in zip(cols, present):
            pts[r][j] = c
    return pts
def M(p, q, same):
    s = sum(1 for j in range(12) if p[j] is not None and q[j] is not None)
    a = sum(1 for j in range(12) if p[j] is not None and p[j] == q[j])
    return 3 - s if same else 7 - s - a
L0 = canonical_line()
assert all(M(L0[a], L0[b], True) == -1 for a, b in itertools.combinations(range(3), 2))
N = 200000; ok_bound = ok_psd = 0
for _ in range(N):
    L1 = random_balanced_line()
    pts = L0 + L1
    G = np.array([[3 if a == b else M(pts[a], pts[b], (a < 3) == (b < 3)) for b in range(6)] for a in range(6)], float)
    if np.abs(G).max() > 3: continue
    ok_bound += 1
    if np.linalg.eigvalsh(G).min() > -1e-9: ok_psd += 1
total = 34650 * 6 ** 12          # row-miss patterns x (missing column x matching) per block
print(f'balanced second lines: {total:.3e} raw; pass |M|<=3: {ok_bound/N:.4f}; pass PSD too: {ok_psd/N:.4f}')
print(f'estimated valid raw second lines: {total * ok_psd / N:.3e}; stabiliser of line 1 is about 6*24^3 = {6*24**3}, so ~{total*ok_psd/N/(6*24**3):.2e} orbits')
