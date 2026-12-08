#!/usr/bin/env python3
"""THREE_AND_SEVEN.md, Proposition 5.5: every member is a perfect 2-code in each of its covers.

For BvLS (built in) and for every edge list given on the command line with dim H^1(K;F_3) = r > 0, build the
connected Z_3^r cover of the triangle-and-square complex (as in three_seven_homology.py) and test, for the fibres
over three points, that every vertex of the cover is within distance 2 of exactly one fibre point, and that no two
fibre points are within distance 4. The test can fail: it counts, for every vertex, the fibre points within 2.

usage: python3 -I scripts/three_seven_perfect.py [edge lists ...]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from three_seven_243 import bvls, is_srg_243, load                  # noqa: E402
from three_seven_homology import abelian_cover, adj_of, h1_dims, rank_mod_p  # noqa: E402


def balls(nbr, source, radius):
    """Distances from source up to radius, as a dict."""
    seen, frontier = {source: 0}, [source]
    for d in range(1, radius + 1):
        nxt = []
        for u in frontier:
            for w in nbr[u]:
                w = int(w)
                if w not in seen:
                    seen[w] = d
                    nxt.append(w)
        frontier = nxt
    return seen


def test(name, A):
    adj = adj_of(A)
    dims, (edges, free, eqs) = h1_dims(adj)
    r = dims[3]
    if r == 0:
        print(f"{name}: dim H^1(K;F_3) = 0, no cover to test", flush=True)
        return
    _, null = rank_mod_p(eqs, len(free), 3, want_basis=True)
    nbr = abelian_cover(adj, edges, free, null, 3)
    size = 3 ** r
    for u in (0, 17, 200):
        fibre = [u * size + a for a in range(size)]
        cnt = np.zeros(nbr.shape[0], dtype=np.int64)
        for f in fibre:
            for w in balls(nbr, f, 2):
                cnt[w] += 1
        near = set(balls(nbr, fibre[0], 4)) & set(fibre[1:])
        print(f"{name}: cover {nbr.shape[0]} vertices, fibre over {u} has {size} points; every vertex within 2 of "
              f"exactly one fibre point: {bool((cnt == 1).all())} (min {cnt.min()}, max {cnt.max()}); "
              f"fibre points within distance 4 of the first: {len(near)}", flush=True)


def main():
    test("BvLS", bvls())
    for path in sys.argv[1:]:
        A = load(path)
        assert is_srg_243(A), f"{path} is not srg(243,22,1,2)"
        test(os.path.basename(path), A)


if __name__ == "__main__":
    main()
