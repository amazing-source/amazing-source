"""Is closeness to the 4-vertex condition correlated with closeness of the p-ary code to MDS?

For every conference graph of prime order p in a catalogue: the spread of eps (number of edges in the common
neighbourhood) on edges and on non-edges, i.e. its distance from the 4-vertex condition, against the frequency of
singular (p+1)/2-minors of the code C_T of the two-graph (graph + isolated vertex), its distance from MDS.
Usage: python3 eps_vs_mds.py catalogue.g6[.gz] p samples
"""
import sys, gzip
import numpy as np, networkx as nx
import conf_code_mds as cm
from fourvc_scan import eps_matrix


def main(path, p, samples):
    op = gzip.open if path.endswith('.gz') else open
    lines = [l.strip() for l in op(path, 'rt') if l.strip()]
    rows = []
    for idx, g in enumerate(lines, 1):
        A = nx.to_numpy_array(nx.from_graph6_bytes(g.encode()), dtype=np.int64)
        n = len(A)
        E = eps_matrix(A); iu = np.triu_indices(n, 1); adj = A[iu] == 1
        ve = E[iu][adj].astype(float); vn = E[iu][~adj].astype(float)
        var = ve.var() * len(ve) + vn.var() * len(vn)          # total squared deviation (0 iff 4VC)
        S = np.zeros((n + 1, n + 1), np.int64)
        S[0, 1:] = S[1:, 0] = 1
        S[1:, 1:] = 1 - np.eye(n, dtype=np.int64) - 2 * A
        G, rank = cm.code_generator(S, p)
        bad = cm.singular_fraction(G, p, samples, seed=idx)
        rows.append((idx, var, bad, ve.min(), ve.max(), vn.min(), vn.max()))
    R = np.array([(r[1], r[2]) for r in rows])
    from scipy.stats import spearmanr, pearsonr
    nz = R[:, 0] > 0
    print(f'{path}: {len(rows)} graphs, {samples} samples each', flush=True)
    print(f'  4VC graphs (variance 0): {[r[0] for r in rows if r[1] == 0]} with singular counts '
          f'{[r[2] for r in rows if r[1] == 0]}', flush=True)
    if nz.sum() > 3:
        print(f'  non-4VC graphs: Spearman(variance, singular) = {spearmanr(R[nz, 0], R[nz, 1])[0]:.4f} '
              f'(p-value {spearmanr(R[nz, 0], R[nz, 1])[1]:.3g}); Pearson = {pearsonr(R[nz, 0], R[nz, 1])[0]:.4f}',
              flush=True)
        qs = np.quantile(R[nz, 0], [0, .1, .25, .5, .75, .9, 1])
        for lo, hi in zip(qs[:-1], qs[1:]):
            m = nz & (R[:, 0] >= lo) & (R[:, 0] <= hi)
            print(f'    variance in [{lo:9.1f}, {hi:9.1f}]: {m.sum():5d} graphs, mean singular {R[m, 1].mean():.2f}',
                  flush=True)
        order = np.argsort(R[:, 0])
        print('  ten smallest positive variances (idx, variance, singular, eps ranges):', flush=True)
        shown = 0
        for i in order:
            if R[i, 0] > 0 and shown < 10:
                r = rows[i]; print(f'    #{r[0]}: {r[1]:.1f}, {r[2]}, edges {r[3]}-{r[4]}, non-edges {r[5]}-{r[6]}',
                                   flush=True); shown += 1
    print(f'  expected singular count for a random code: about {samples / p:.1f}', flush=True)


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
