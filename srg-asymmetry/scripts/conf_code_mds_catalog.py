"""Run the MDS test of conf_code_mds.py on every conference graph in a catalogue (two-graph = graph + isolated
vertex).  Prints the graphs whose code shows no singular minor in the sample."""
import sys, gzip, random
import numpy as np, networkx as nx, flint
import conf_code_mds as cm


def main(path, p, samples):
    op = gzip.open if path.endswith('.gz') else open
    lines = [l.strip() for l in op(path, 'rt') if l.strip()]
    clean = []
    hist = {}
    for idx, g in enumerate(lines, 1):
        A = nx.to_numpy_array(nx.from_graph6_bytes(g.encode()), dtype=np.int64)
        n = len(A); S = np.zeros((n + 1, n + 1), np.int64)
        S[0, 1:] = S[1:, 0] = 1
        S[1:, 1:] = 1 - np.eye(n, dtype=np.int64) - 2 * A
        G, rank = cm.code_generator(S, p)
        assert rank == (p + 1) // 2
        bad = cm.singular_fraction(G, p, samples, seed=idx)
        hist[bad] = hist.get(bad, 0) + 1
        if bad == 0:
            clean.append(idx)
    print(f'{path}: {len(lines)} graphs; singular-minor counts in {samples} samples: '
          f'{dict(sorted(hist.items()))}; graphs with none: {clean}', flush=True)


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
