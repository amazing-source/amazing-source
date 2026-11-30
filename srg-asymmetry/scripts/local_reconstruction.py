"""Numerical check of Lemma 9 (FOUR_VERTEX.md): at every vertex x of a strongly regular graph,
K = ker N is invariant under the adjacency A2 of the non-neighbours, A2 has only the eigenvalues r, s on
K, and A2 on K-perp is the matrix pinv(N) (lam N + mu (J - N) - A1 N) determined by the local data.
usage: local_reconstruction.py file.g6 [indices]"""
import sys, numpy as np, networkx as nx

def check(A, label):
    n = len(A); w = np.linalg.eigvalsh(A); ev = sorted(set(np.round(w, 6))); r, s = ev[-2], ev[0]
    inv = spec = det = 0.0; dims = set()
    for x in range(n):
        G = np.nonzero(A[x])[0]; D = np.nonzero(A[x] == 0)[0]; D = D[D != x]
        N = A[np.ix_(G, D)]; A2 = A[np.ix_(D, D)]; A1 = A[np.ix_(G, G)]
        lam = int(A1.sum(1)[0]); mu = int(N.sum(0)[0])
        _, S, Vt = np.linalg.svd(N); rk = int((S > 1e-9).sum()); K = Vt[rk:].T; Kp = Vt[:rk].T
        dims.add(K.shape[1])
        F = lam * N + mu * (np.ones_like(N) - N) - A1 @ N
        det = max(det, float(np.abs((A2 - np.linalg.pinv(N) @ F) @ Kp).max()))
        if K.shape[1]:
            AK = A2 @ K; inv = max(inv, float(np.abs(AK - K @ (K.T @ AK)).max()))
            e = np.linalg.eigvalsh(K.T @ A2 @ K)
            spec = max(spec, float(np.min(np.abs(e[:, None] - np.array([r, s])[None, :]), axis=1).max()))
    print(f'{label}: r,s = {r:.4g},{s:.4g}; dim ker N in {sorted(dims)}; invariance {inv:.1e}; '
          f'spectrum on ker N off {{r,s}} by {spec:.1e}; determined part {det:.1e}', flush=True)

gs = [l.strip() for l in open(sys.argv[1]) if l.strip()]
for i in (list(map(int, sys.argv[2:])) or range(1, len(gs) + 1)):
    check(nx.to_numpy_array(nx.from_graph6_bytes(gs[i - 1].encode())), f'{sys.argv[1]}#{i}')
