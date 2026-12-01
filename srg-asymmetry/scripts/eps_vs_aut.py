"""Are the conference graphs closest to the 4-vertex condition the symmetric ones?

For each graph in a catalogue: total squared deviation of eps from its mean on edges and on non-edges (0 iff the
4-vertex condition holds) and |Aut|.  Prints the variance ranks of the graphs with a non-trivial group.
Usage: python3 eps_vs_aut.py catalogue.g6[.gz]
"""
import sys, gzip
import numpy as np, networkx as nx
from fourvc_scan import eps_matrix
import dc_conference_4vc as dc


def main(path):
    op = gzip.open if path.endswith('.gz') else open
    lines = [l.strip() for l in op(path, 'rt') if l.strip()]
    var, aut = [], []
    for g in lines:
        A = nx.to_numpy_array(nx.from_graph6_bytes(g.encode()), dtype=np.int64)
        n = len(A); E = eps_matrix(A); iu = np.triu_indices(n, 1); adj = A[iu] == 1
        ve = E[iu][adj].astype(float); vn = E[iu][~adj].astype(float)
        var.append(ve.var() * len(ve) + vn.var() * len(vn))
        aut.append(int(float(dc.aut_order(A))))
    var = np.array(var); aut = np.array(aut)
    rank = np.argsort(np.argsort(var))                       # 0 = smallest variance
    N = len(lines)
    sym = np.where(aut > 1)[0]
    print(f'{path}: {N} graphs, {len(sym)} with non-trivial group', flush=True)
    for i in sym[np.argsort(var[sym])]:
        print(f'  #{i + 1}: |Aut| = {aut[i]}, variance {var[i]:.1f}, rank {rank[i]} of {N} '
              f'(percentile {100 * rank[i] / N:.1f})', flush=True)
    nontriv = sym[var[sym] > 0]
    if len(nontriv):
        from scipy.stats import mannwhitneyu
        asym = np.where(aut == 1)[0]
        u = mannwhitneyu(var[nontriv], var[asym], alternative='less')
        print(f'  symmetric non-4VC graphs: median variance {np.median(var[nontriv]):.1f}; asymmetric: median '
              f'{np.median(var[asym]):.1f}; Mann-Whitney (symmetric smaller) p-value {u.pvalue:.3g}', flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
