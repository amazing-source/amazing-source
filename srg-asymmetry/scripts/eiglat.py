"""Eigenlattice invariants behind T17.
For an SRG with integral eigenvalues r > s put M_theta = Z^n cap ker(A - theta I) (primitive integer
eigenlattices, standard inner product).  Prints det M_r, det M_s, the p-rank rho_p of A - sI on
Lambda' = Z^n cap 1-perp (p = r - s prime), and the Arf invariant of q(x) = sum_{i<j} A_ij x_i x_j on
W = im(A mod 2), so that the identities
    det M_r = p^rho * i_r,  det M_s = p^rho * i_s,  i_r, i_s | n,
    Arf(q|W) = 0  iff  (-1)^(m_s/2) det M_s is a square in Z_2   (when W = M_s/2M_s)
can be checked graph by graph.   usage: eiglat.py family
"""
import sys, os
from fractions import Fraction
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twograph as tg
from arf import arf

def int_kernel(Y):
    """basis (columns) of the integer kernel of the integer matrix Y, via unimodular column operations."""
    Y = [list(map(int, row)) for row in Y]; m, n = len(Y), len(Y[0])
    U = [[int(i == j) for j in range(n)] for i in range(n)]
    M = [row[:] for row in Y]
    piv_col = 0
    for r in range(m):
        if piv_col >= n: break
        while True:   # gcd-reduce row r over columns piv_col..n-1
            nz = [c for c in range(piv_col, n) if M[r][c] != 0]
            if not nz: break
            c0 = min(nz, key=lambda c: abs(M[r][c]))
            for c in nz:
                if c == c0: continue
                q = M[r][c] // M[r][c0]
                if q:
                    for i in range(m): M[i][c] -= q * M[i][c0]
                    for i in range(n): U[i][c] -= q * U[i][c0]
            if all(M[r][c] == 0 for c in range(piv_col, n) if c != c0):
                # move c0 to piv_col
                for i in range(m): M[i][c0], M[i][piv_col] = M[i][piv_col], M[i][c0]
                for i in range(n): U[i][c0], U[i][piv_col] = U[i][piv_col], U[i][c0]
                piv_col += 1; break
    return [[U[i][c] for i in range(n)] for c in range(piv_col, n)]

def gram_det(vecs):
    G = [[sum(a * b for a, b in zip(u, v)) for v in vecs] for u in vecs]
    k = len(G); G = [[Fraction(x) for x in row] for row in G]; det = Fraction(1)
    for c in range(k):
        p = next(r for r in range(c, k) if G[r][c] != 0)
        if p != c: G[c], G[p] = G[p], G[c]; det = -det
        det *= G[c][c]
        for r in range(c + 1, k):
            f = G[r][c] / G[c][c]
            if f: G[r] = [a - f * b for a, b in zip(G[r], G[c])]
    return int(det)

def rank_mod_p(M, p):
    M = [[int(x) % p for x in row] for row in M]; rk = 0; rows, cols = len(M), len(M[0])
    for c in range(cols):
        piv = next((r for r in range(rk, rows) if M[r][c]), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]; inv = pow(M[rk][c], -1, p)
        M[rk] = [(x * inv) % p for x in M[rk]]
        for r in range(rows):
            if r != rk and M[r][c]:
                f = M[r][c]; M[r] = [(a - f * b) % p for a, b in zip(M[r], M[rk])]
        rk += 1
    return rk

def vp(x, p):
    v = 0
    while x % p == 0: x //= p; v += 1
    return v

def main():
    fam = sys.argv[1]; n, k, lam, mu = map(int, fam.split('-'))
    D = (lam - mu) ** 2 + 4 * (k - mu); sq = int(round(D ** 0.5)); assert sq * sq == D
    r, s = (lam - mu + sq) // 2, (lam - mu - sq) // 2; p = r - s
    for gi, A in enumerate(tg.read_g6(os.path.join(tg.G6, fam + '.g6')), 1):
        A = A.astype(np.int64); I = np.eye(n, dtype=np.int64)
        Mr = int_kernel(A - r * I); Ms = int_kernel(A - s * I)
        dr, ds = gram_det(Mr), gram_det(Ms)
        # Lambda' basis e_i - e_{n-1}; rank of (A - sI) on it mod p
        Lb = np.array([[int(j == i) - int(j == n - 1) for j in range(n)] for i in range(n - 1)]).T
        img = (A - s * I) @ Lb
        coords = img[:n - 1, :]          # coordinates of an element of Lambda' in the basis e_i - e_{n-1}
        rho = rank_mod_p(coords.tolist(), p)
        m, z, a = arf(A)
        ir, is_ = dr // p ** rho if dr % p ** rho == 0 else None, ds // p ** rho if ds % p ** rho == 0 else None
        cls = None
        if ds % 2:
            u = ((-1) ** (len(Ms) // 2) * ds) % 8; cls = u
        print(f"{fam} #{gi}: m_r={len(Mr)} m_s={len(Ms)} det M_r={dr} det M_s={ds} rho_{p}={rho} i_r={ir} i_s={is_} "
              f"(-1)^(m_s/2) det M_s mod 8 = {cls}  dim W={m}  Arf={a}", flush=True)

if __name__ == '__main__':
    main()
