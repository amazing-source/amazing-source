"""Search for asymmetric 4-vertex-condition SRGs by Godsil-McKay switching.
Starting from a 4VC graph, apply every GM switching with a 4-set D (D induces a regular graph, every
outside vertex has 0, 2 or 4 neighbours in D; complement adjacency between D and the 'half' vertices).
Keep the switched graphs that still satisfy the 4VC, identify isomorphism classes (nauty-labelg),
and iterate breadth-first.  Reports every class found with |Aut|.
usage: fourvc_switch.py file.g6 index [depth]
"""
import sys, os, subprocess, numpy as np, networkx as nx, itertools, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg
from fourvc_scan import eps_matrix

def is4vc(A):
    n = len(A); E = eps_matrix(A); iu = np.triu_indices(n, 1); adj = A[iu] == 1
    return len(set(E[iu][adj].tolist())) == 1 and len(set(E[iu][~adj].tolist())) == 1

def canon(A):
    g = nx.to_graph6_bytes(nx.from_numpy_array(A), header=False).decode().strip()
    return subprocess.run(['nauty-labelg', '-q'], input=(g + '\n').encode(), capture_output=True).stdout.decode().strip()

def gm_sets(A):
    n = len(A); out = []
    cols = A.T.astype(np.int64)
    for a, b, c in itertools.combinations(range(n), 3):
        base = cols[a] + cols[b] + cols[c]
        for d in range(c + 1, n):
            D = (a, b, c, d)
            sub = A[np.ix_(D, D)].sum(1)
            if sub.min() != sub.max(): continue
            cnt = base + cols[d]
            mask = np.ones(n, bool); mask[list(D)] = False
            v = cnt[mask]
            if np.all((v == 0) | (v == 2) | (v == 4)): out.append(D)
    return out

def switch(A, D):
    n = len(A); B = A.copy(); cnt = A[:, list(D)].sum(1)
    for v in range(n):
        if v not in D and cnt[v] == 2:
            for d in D: B[v, d] = B[d, v] = 1 - A[v, d]
    return B

def main():
    f, idx = sys.argv[1], int(sys.argv[2]); depth = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    g = [l.strip() for l in open(f) if l.strip()][idx - 1]
    A0 = nx.to_numpy_array(nx.from_graph6_bytes(g.encode()), dtype=np.int64)
    seen = {canon(A0): (A0, 0)}; frontier = [A0]
    for level in range(1, depth + 1):
        new = []
        for A in frontier:
            for D in gm_sets(A):
                B = switch(A, D)
                if not is4vc(B): continue
                c = canon(B)
                if c in seen: continue
                seen[c] = (B, level); new.append(B)
        if new:
            grp = tg.dreadnaut_groups([B.astype(np.uint8) for B in new])
            print(f'level {level}: {len(new)} new 4VC classes, |Aut| = {sorted(o for o, _ in grp)}', flush=True)
        else:
            print(f'level {level}: no new 4VC classes', flush=True)
        frontier = new
        if not frontier: break
    print(f'total 4VC classes reachable: {len(seen)}')

if __name__ == '__main__':
    main()
