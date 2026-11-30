"""Self-complementarity versus the 4-vertex condition for conference graphs (Lemma 6 of FOUR_VERTEX.md).
usage: selfcomp.py file.g6 [file.g6 ...]"""
import sys, os, subprocess, numpy as np, networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fourvc_scan import eps_matrix

def canon(gs):
    return subprocess.run(['nauty-labelg', '-q'], input=('\n'.join(gs) + '\n').encode(), capture_output=True).stdout.decode().split()

for f in sys.argv[1:]:
    gs = [l.strip() for l in open(f) if l.strip()]
    comp, v4 = [], []
    for g in gs:
        A = nx.to_numpy_array(nx.from_graph6_bytes(g.encode()), dtype=np.int64); n = len(A)
        C = 1 - A - np.eye(n, dtype=np.int64)
        comp.append(nx.to_graph6_bytes(nx.from_numpy_array(C), header=False).decode().strip())
        E = eps_matrix(A); iu = np.triu_indices(n, 1); adj = A[iu] == 1
        v4.append(len(set(E[iu][adj].tolist())) == 1 and len(set(E[iu][~adj].tolist())) == 1)
    sc = [a == b for a, b in zip(canon(gs), canon(comp))]
    print(f'{os.path.basename(f)}: {len(gs)} graphs; self-complementary: {[i + 1 for i, x in enumerate(sc) if x]}; '
          f'4-vertex condition: {[i + 1 for i, x in enumerate(v4) if x]}', flush=True)
