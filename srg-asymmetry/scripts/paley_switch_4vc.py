"""Godsil-McKay switchings of Paley(p) that keep the 4-vertex condition.

Conference graphs of prime order are rigid at every prime (FOUR_VERTEX.md Theorem 9.14), so an asymmetric one
with the 4-vertex condition would refute Conjecture S in the 99-graph's own regime (p = 1 mod 8: idempotent,
lambda - mu odd).  We apply every GM switching on a 4-set D (D induces a regular graph and every outside vertex
has 0, 2 or 4 neighbours in D) to Paley(p).  Aut(Paley(p)) is transitive on edges and on non-edges, so we may
take 0 in D and a second element of D equal to 1 or to a fixed non-residue.  For every switched graph we
record whether it is isomorphic to Paley(p) and whether it satisfies the 4-vertex condition, and how far it is
from it (number of distinct epsilon values on edges and on non-edges).
Usage: python3 paley_switch_4vc.py p
"""
import sys, itertools, subprocess, collections
import numpy as np
import networkx as nx
from fourvc_scan import eps_matrix


def paley(p):
    sq = {(i * i) % p for i in range(1, p)}
    return np.array([[1 if i != j and (j - i) % p in sq else 0 for j in range(p)] for i in range(p)], np.int64)


def canon(A):
    g = nx.to_graph6_bytes(nx.from_numpy_array(A), header=False).decode().strip()
    return subprocess.run(['nauty-labelg', '-q'], input=(g + '\n').encode(), capture_output=True).stdout.decode().strip()


def gm_sets_through(A, a, b):
    n = len(A); out = []
    cols = A.T
    for c, d in itertools.combinations([x for x in range(n) if x not in (a, b)], 2):
        D = (a, b, c, d)
        sub = A[np.ix_(D, D)].sum(1)
        if sub.min() != sub.max():
            continue
        cnt = cols[a] + cols[b] + cols[c] + cols[d]
        mask = np.ones(n, bool); mask[list(D)] = False
        v = cnt[mask]
        if np.all((v == 0) | (v == 2) | (v == 4)):
            out.append(tuple(sorted(D)))
    return out


def switch(A, D):
    B = A.copy(); cnt = A[:, list(D)].sum(1)
    for v in range(len(A)):
        if v not in D and cnt[v] == 2:
            for d in D:
                B[v, d] = B[d, v] = 1 - A[v, d]
    return B


def main(p):
    A = paley(p)
    sq = {(i * i) % p for i in range(1, p)}
    nonres = min(x for x in range(2, p) if x not in sq)
    c0 = canon(A)
    sets = set(gm_sets_through(A, 0, 1)) | set(gm_sets_through(A, 0, nonres))
    print(f'Paley({p}): {len(sets)} GM 4-sets through 0 and 1 or {nonres}', flush=True)
    stats = collections.Counter(); classes = {}
    iu = np.triu_indices(p, 1); adj = A[iu] == 1
    for D in sorted(sets):
        B = switch(A, D)
        if (B == A).all():
            stats['trivial'] += 1; continue
        c = canon(B)
        if c == c0:
            stats['isomorphic to Paley'] += 1; continue
        E = eps_matrix(B)
        ne, nn = len(set(E[iu][B[iu] == 1].tolist())), len(set(E[iu][B[iu] == 0].tolist()))
        stats[f'eps values (edges, non-edges) = ({ne}, {nn})'] += 1
        classes.setdefault(c, (ne, nn))
    for k, v in sorted(stats.items()):
        print(f'  {k}: {v}', flush=True)
    fv = [c for c, (a, b) in classes.items() if a == 1 and b == 1]
    print(f'  non-Paley switched classes: {len(classes)}; with the 4-vertex condition: {len(fv)}', flush=True)
    return fv


if __name__ == '__main__':
    main(int(sys.argv[1]))
