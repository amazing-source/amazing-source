"""Which conference two-graphs in a catalogue have a point-transitive automorphism group?

Each catalogue graph Δ gives its two-graph T (Δ plus an isolated vertex).  Aut(T) is transitive iff all p + 1
descendants are isomorphic; the number of distinct descendants is the number of Aut(T)-orbits on points.
Canonical forms are computed in one batch with nauty-labelg.
Usage: python3 transitive_twographs.py catalogue.g6[.gz]
"""
import sys, gzip, subprocess, tempfile, os
import numpy as np, networkx as nx


def g6(A):
    return nx.to_graph6_bytes(nx.from_numpy_array(A), header=False).decode().strip()


def main(path):
    op = gzip.open if path.endswith('.gz') else open
    lines = [l.strip() for l in op(path, 'rt') if l.strip()]
    allg = []
    for g in lines:
        A = nx.to_numpy_array(nx.from_graph6_bytes(g.encode()), dtype=np.int64)
        n = len(A); S = np.zeros((n + 1, n + 1), np.int64)
        S[0, 1:] = S[1:, 0] = 1
        S[1:, 1:] = 1 - np.eye(n, dtype=np.int64) - 2 * A
        for v in range(n + 1):
            d = S[v].copy(); d[v] = 1
            T = S * d[:, None] * d[None, :]
            keep = [u for u in range(n + 1) if u != v]
            D = ((1 - T[np.ix_(keep, keep)]) // 2) * (1 - np.eye(n, dtype=np.int64))
            allg.append(g6(D))
    with tempfile.NamedTemporaryFile('w', delete=False, suffix='.g6') as f:
        f.write('\n'.join(allg) + '\n'); name = f.name
    out = subprocess.run(['nauty-labelg', '-q', name], capture_output=True).stdout.decode().split()
    os.unlink(name)
    n1 = len(lines[0]) and nx.from_graph6_bytes(lines[0].encode()).number_of_nodes() + 1
    canon_of_cat = {}
    tg = {}
    for i in range(len(lines)):
        forms = frozenset(out[i * n1:(i + 1) * n1])
        tg.setdefault(forms, []).append(i + 1)
    print(f'{path}: {len(lines)} graphs from {len(tg)} two-graphs', flush=True)
    orbit_hist = {}
    for forms, members in tg.items():
        orbit_hist[len(forms)] = orbit_hist.get(len(forms), 0) + 1
    print(f'  two-graphs by number of point orbits (= distinct descendants): {dict(sorted(orbit_hist.items()))}',
          flush=True)
    for forms, members in tg.items():
        if len(forms) <= 2:
            print(f'  two-graph with {len(forms)} point orbit(s): catalogue graphs {members}', flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
