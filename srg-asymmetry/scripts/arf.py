"""Arf invariant of q(x) = sum_{i<j} A_ij x_i x_j (mod 2) restricted to W = image of A mod 2,
for graphs whose adjacency matrix is idempotent mod 2 (then A is nondegenerate on W)."""
import sys, os, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg

def gf2_basis(rows):
    basis = []
    for v in rows:
        v = v.copy()
        for b in basis:
            piv = np.argmax(b)
            if v[piv]: v ^= b
        if v.any():
            piv = np.argmax(v)
            for i, b in enumerate(basis):
                if b[piv]: basis[i] = b ^ v
            basis.append(v)
    return basis

def arf(A):
    A = (A % 2).astype(np.uint8); n = len(A)
    B = gf2_basis([A[i] for i in range(n)])          # basis of the row space = image of A
    m = len(B); Bm = np.array(B, dtype=np.int64)
    zeros = 0
    U = np.triu(A.astype(np.int64), 1)
    for coeffs in itertools.product([0, 1], repeat=m):
        w = (np.array(coeffs) @ Bm) % 2
        zeros += int(w @ U @ w) % 2 == 0
    h = m // 2
    return m, zeros, (0 if zeros == 2 ** (m - 1) + 2 ** (h - 1) else 1 if zeros == 2 ** (m - 1) - 2 ** (h - 1) else None)

if __name__ == '__main__':
    fam = sys.argv[1]
    for gi, A in enumerate(tg.read_g6(os.path.join(tg.G6, fam + '.g6')), 1):
        A = A.astype(np.int64)
        idem = np.array_equal((A @ A) % 2, A % 2)
        m, z, a = arf(A)
        print(fam, gi, 'idempotent mod 2:', idem, 'dim W', m, 'zeros', z, 'Arf', a)
