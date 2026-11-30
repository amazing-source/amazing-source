"""Spectral extremality of the 4-vertex constants.
For a pair (x,y) with common neighbourhood S and an eigenspace projection E_i (i = r or s),
||E_i chi_S||^2 is an affine function of e(S) = eps(x,y), and its component orthogonal to
span(E_i e_x, E_i e_y) has squared norm  d_i(x,y) >= 0.  d_i = 0 means the linear identity
E_i chi_S in span(E_i e_x, E_i e_y)  (a 'balanced' common neighbourhood).  Prints, for edges and
non-edges, the range of d_r and d_s and the bounds on eps they imply.
usage: spectral_extremal.py file.g6 [indices]"""
import sys, os, numpy as np, networkx as nx

def analyse(A, label):
    n = len(A); w, V = np.linalg.eigh(A.astype(float)); k = w[-1]
    ev = sorted(set(np.round(w, 6))); r, s = ev[-2], ev[0]
    out = []
    for name, th in (('r', r), ('s', s)):
        U = V[:, np.abs(w - th) < 1e-6]; Ei = U @ U.T
        res = {}
        for adj in (1, 0):
            ds = []
            for x in range(n):
                for y in range(x + 1, n):
                    if A[x, y] != adj: continue
                    S = np.nonzero(A[x] & A[y])[0]
                    v = Ei[:, S].sum(1); B = Ei[:, [x, y]]
                    coef, *_ = np.linalg.lstsq(B, v, rcond=None)
                    ds.append(float(np.sum((v - B @ coef) ** 2)))
            res['edge' if adj else 'non-edge'] = (min(ds), max(ds))
        out.append(f"E_{name}(theta={th:.3g}): edges d in [{res['edge'][0]:.4f},{res['edge'][1]:.4f}], non-edges d in [{res['non-edge'][0]:.4f},{res['non-edge'][1]:.4f}]")
    print(label, '|', ' ; '.join(out), flush=True)

def main():
    f = sys.argv[1]; gs = [l.strip() for l in open(f) if l.strip()]
    idx = list(map(int, sys.argv[2:])) or range(1, len(gs) + 1)
    for i in idx:
        A = nx.to_numpy_array(nx.from_graph6_bytes(gs[i - 1].encode()), dtype=np.int64)
        analyse(A, f'{os.path.basename(f)}#{i}')

if __name__ == '__main__':
    main()
