"""Verify the SRG(243,22,1,2) graphs of the archive and the two coset-graph constructions."""
import sys, glob, os, itertools, numpy as np, igraph as ig
sys.path.insert(0, os.path.dirname(__file__))
from graphs import *

def report(name, A):
    p = srg_params(A)
    G = ig.Graph.Adjacency(A.tolist(), mode='undirected')
    aut = G.count_automorphisms()
    cp = G.canonical_permutation()
    canon = G.permute_vertices(cp)
    key = hash(tuple(sorted(tuple(sorted(e)) for e in canon.get_edgelist())))
    v = A.shape[0]
    gp = [grid_pairs_at(A, x) for x in range(v)]
    span = sum(s for s, t in gp); tot = sum(t for s, t in gp)
    flat = sum(1 for s, t in gp if s == t)
    print(f"{name:40s} srg={p} |Aut|={aut} grid-spanning pairs={span}/{tot} flat vertices={flat} canon={key & 0xffffffff:08x}")
    return key

if __name__ == '__main__':
    keys = {}
    H9 = np.eye(2, dtype=int)
    keys['H(2,3) coset'] = report('coset graph of zero code, length 2', coset_graph_F3(H9))
    Hg = golay_parity_check()
    keys['Golay coset'] = report('coset graph of ternary Golay code', coset_graph_F3(Hg))
    for f in sorted(glob.glob(sys.argv[1] + '/*.edges')):
        keys[os.path.basename(f)] = report(os.path.basename(f), load_edges(f))
    print('distinct isomorphism classes among 243-vertex graphs:', len(set(k for n, k in keys.items() if 'H(2,3)' not in n)))
