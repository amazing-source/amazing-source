"""F_3-affine representability of the line system of an SRG(v,k,1,2).

K = { phi : V -> F_3  with  phi(a)+phi(b)+phi(c) = 0 for every line {a,b,c} }  (constants lie in K).
The evaluation map ev: V -> F_3^dim K (w.r.t. a basis of K) is the universal map sending every line to an
affine line of an elementary abelian 3-group.  We record dim K, injectivity of ev, and whether the image is
closed under (x,y) -> -x-y (i.e. is an affine subspace, forcing |image| = 3^m)."""
import sys, os, glob, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from graphs import load_edges, lines, coset_graph_F3, golay_parity_check

def nullspace_mod3(M):
    M = M.copy() % 3; rows, cols = M.shape; piv = []; r = 0
    for c in range(cols):
        p = next((i for i in range(r, rows) if M[i, c]), None)
        if p is None: continue
        M[[r, p]] = M[[p, r]]
        M[r] = (M[r] * (1 if M[r, c] == 1 else 2)) % 3
        for i in range(rows):
            if i != r and M[i, c]:
                M[i] = (M[i] - M[i, c] * M[r]) % 3
        piv.append(c); r += 1
        if r == rows: break
    free = [c for c in range(cols) if c not in piv]
    basis = []
    for f in free:
        x = np.zeros(cols, dtype=np.int64); x[f] = 1
        for i, c in enumerate(piv):
            x[c] = (-M[i, f]) % 3
        basis.append(x)
    return np.array(basis), len(piv)

def analyse(name, A):
    L = lines(A); v = A.shape[0]
    N = np.zeros((len(L), v), dtype=np.int64)
    for i, l in enumerate(L):
        N[i, list(l)] = 1
    K, rk = nullspace_mod3(N)
    img = [tuple(K[:, x]) for x in range(v)]
    inj = len(set(img)) == v
    S = set(img)
    closed = all(tuple((-np.array(a) - np.array(b)) % 3) in S for a in list(S)[:60] for b in S) if inj else None
    print(f'{name:40s} v={v} lines={len(L)} rank_3(N)={rk} dim K={len(K)} ev injective={inj} image affine-closed(sample)={closed}')

if __name__ == '__main__':
    analyse('H(2,3) (3x3 grid)', coset_graph_F3(np.eye(2, dtype=int)))
    analyse('H(3,3) (control: not an SRG)', coset_graph_F3(np.eye(3, dtype=int)))
    for f in sorted(glob.glob(sys.argv[1] + '/*.edges')):
        analyse(os.path.basename(f), load_edges(f))
