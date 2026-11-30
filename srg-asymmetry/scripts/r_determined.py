"""Does the 4-vertex condition determine the reconstruction subspace R from the local data at x?
Type-3 equations (pairs z,z' of neighbours of x) are linear in the exterior matrix C:
   1_U^T C 1_U = known,  U = U(z,z') = common neighbours of z,z' among the non-neighbours of x,
so in terms of the projector P = Pi_R (written in an orthonormal basis of K = ker N):
   v^T P v = known,  v = K^T 1_U.
P is determined iff the matrices v v^T span Sym(K).  For twin vertices (non-neighbours pair up by
mu-sets) every v lies in Z (the sigma-even part of K) and only the Z-block P_ZZ can be determined;
then sigma extends iff P_ZZ is idempotent.
usage: r_determined.py file.g6 [indices]"""
import sys, collections, itertools, numpy as np, networkx as nx

def analyse(A, label):
    n = len(A); out = collections.Counter()
    for x in range(n):
        G = np.nonzero(A[x])[0]; D = np.nonzero(A[x] == 0)[0]; D = D[D != x]
        N = A[np.ix_(G, D)].astype(float)
        _, S, Vt = np.linalg.svd(N); rk = int((S > 1e-9).sum()); K = Vt[rk:].T; d = K.shape[1]
        if d == 0: out[('d=0',)] += 1; continue
        iu = np.triu_indices(d)
        rows = []
        for a, b in itertools.combinations(range(len(G)), 2):
            u = (N[a] * N[b]); v = K.T @ u
            rows.append(np.outer(v, v)[iu])
        rank = np.linalg.matrix_rank(np.array(rows), tol=1e-7)
        # twin structure?
        keys = collections.Counter(N[:, j].tobytes() for j in range(len(D)))
        twin = set(keys.values()) == {2}
        out[(f'd={d}', f'rank {rank}/{d*(d+1)//2}', 'twins' if twin else '')] += 1
    print(label, dict(out), flush=True)

gs = [l.strip() for l in open(sys.argv[1]) if l.strip()]
for i in (list(map(int, sys.argv[2:])) or range(1, len(gs) + 1)):
    A = nx.to_numpy_array(nx.from_graph6_bytes(gs[i - 1].encode()), dtype=np.int64)
    analyse(A, f'{sys.argv[1]}#{i}')
    C = 1 - A - np.eye(len(A), dtype=np.int64)
    analyse(C, f'{sys.argv[1]}#{i} complement')
