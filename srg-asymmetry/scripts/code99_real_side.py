"""The real side of the local structure (CODE99 §10, "Levers tested", the real side).

Proposition. In an srg(99,14,1,2), if x is supported on a vertex set H with A_H x = 3x and sum(x) = 0, then x
(extended by zero) is a 3-eigenvector of A; the same holds for -4 without the sum condition. Reason: P_r and P_s are
linear in A and J, so their compressions to H depend only on A_H and are positive semidefinite.

Checks:
 (1) the Proposition on the real srg(243,22,1,2) (eigenvalues 4 and -5, P_r = (90I + 18A - 2J)/162):
     random induced subgraphs H; every sum-zero 4-eigenvector of A_H and every (-5)-eigenvector of A_H is global, and
     there are at least |H| - 111 resp. |H| - 133 of them;
 (2) on line-pair configurations of a putative 99-graph (39 vertices N[v] u X_x u X_x'):
     27I - 9A_H + J and 44I + 11A_H - 2J are PSD of rank 36, with kernels spanned by f_u = (A+4I)e_u resp.
     g_u = (A-3I)e_u for u in {v, x, x'}; lambda_2(A_H) = 3 and lambda_min(A_H) = -4 with multiplicity 2;
 (3) the flat H(7,3) ball violates interlacing already at a line plus one star (lambda_2 > 3).
Usage: python3 scripts/code99_real_side.py [configs.txt] [count]
"""
import sys, os, itertools
import numpy as np
from flint import fmpz_mat

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ok_all = True


def report(name, ok):
    global ok_all
    ok_all &= bool(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}")


def exact_kernel(M):
    """Kernel of an integer matrix over Q: (X, k), the first k columns of X are an integer basis."""
    return fmpz_mat([[int(v) for v in row] for row in M]).nullspace()


# (1) the Proposition on BvLS
from three_seven_243 import bvls
A = np.array(bvls(), dtype=np.int64)
n = len(A)
rng = np.random.default_rng(2026)
for size in (120, 160, 200):
    H = np.sort(rng.choice(n, size, replace=False))
    AH = A[np.ix_(H, H)]
    for lam, need in ((4, size - 111), (-5, size - 133)):
        # integer kernel of A_H - lam I, intersected with sum-zero for lam = r = 4
        M = AH - lam * np.eye(size, dtype=np.int64)
        if lam == 4:
            M = np.vstack([M, np.ones((1, size), dtype=np.int64)])
        K, nul = exact_kernel(M)
        dim = nul
        glob = True
        for j in range(nul):
            x = np.zeros(n, dtype=object)
            col = [K[i, j] for i in range(size)]
            for i, h in enumerate(H):
                x[h] = col[i]
            Ax = [sum(A[a, b] * x[b] for b in np.nonzero(A[a])[0]) for a in range(n)]
            if any(Ax[a] != lam * x[a] for a in range(n)):
                glob = False
                break
        report(f"BvLS |H|={size}, eigenvalue {lam}: {dim} eigenvectors on H (need >= {max(need, 0)}), all global",
               dim >= need and glob)


# (2) line-pair configurations of a putative 99-graph
def adjH(mu, nu, phi):
    """v=0, x=1, x'=2, points 3..14, (x;P) 15..26, (x';P) 27..38."""
    B = np.zeros((39, 39), dtype=np.int64)

    def e(a, b):
        B[a, b] = B[b, a] = 1
    e(0, 1); e(0, 2); e(1, 2)
    for P in range(12):
        e(0, 3 + P); e(3 + P, 3 + (P ^ 1)); e(1, 15 + P); e(2, 27 + P); e(3 + P, 15 + P); e(3 + P, 27 + P)
        e(15 + P, 15 + mu[P]); e(27 + P, 27 + nu[P]); e(15 + P, 27 + phi[P])
    return B


path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "results", "code99", "rigidity",
                                                           "rank22_random800.txt")
count = int(sys.argv[2]) if len(sys.argv) > 2 else 20
cfgs = [list(map(int, l.split()))[-36:] for l in open(path) if l.strip()][:count]
J = np.ones((39, 39), dtype=np.int64)
I = np.eye(39, dtype=np.int64)
good = 0
for cfg in cfgs:
    mu, nu, phi = cfg[:12], cfg[12:24], cfg[24:]
    AH = adjH(mu, nu, phi)
    Ks = 27 * I - 9 * AH + J
    Kr = 44 * I + 11 * AH - 2 * J
    f = [(AH + 4 * I)[:, u] for u in (0, 1, 2)]     # f_u restricted to H (N[u] lies in H for u = v, x, x')
    g = [(AH - 3 * I)[:, u] for u in (0, 1, 2)]
    c = True
    for K, vecs in ((Ks, f), (Kr, g)):
        ev = np.linalg.eigvalsh(K.astype(float))
        _, nul = exact_kernel(K)
        c &= ev[0] > -1e-9 and nul == 3
        c &= all(not np.any(K @ w) for w in vecs)
        c &= np.linalg.matrix_rank(np.array(vecs, dtype=float)) == 3
    ev = np.linalg.eigvalsh(AH.astype(float))
    c &= abs(ev[-2] - 3) < 1e-9 and abs(ev[0] + 4) < 1e-9
    c &= int(np.sum(np.abs(ev - 3) < 1e-7)) == 2 and int(np.sum(np.abs(ev + 4) < 1e-7)) == 2
    good += c
report(f"line pairs ({len(cfgs)} from {os.path.basename(path)}): real rank 36 on both sides, kernels f_u / g_u, "
       f"lambda_2 = 3 and lambda_min = -4 (mult 2)", good == len(cfgs))

# (3) the flat H(7,3) ball: a line plus one star violates interlacing
V = list(itertools.product(range(3), repeat=7))


def nbrs(w):
    for i in range(7):
        for b in (1, 2):
            u = list(w); u[i] = (u[i] + b) % 3; yield tuple(u)


def wt(w):
    return sum(1 for a in w if a)


def star(i, a):
    x = [0] * 7; x[i] = a
    return [w for w in nbrs(tuple(x)) if wt(w) == 2]


zero = (0,) * 7
S = list(dict.fromkeys([zero] + list(nbrs(zero)) + star(0, 1) + star(0, 2) + star(1, 1)))
pos = {w: k for k, w in enumerate(S)}
AS = np.zeros((len(S), len(S)))
for w in S:
    for u in nbrs(w):
        if u in pos:
            AS[pos[w], pos[u]] = 1
ev = np.linalg.eigvalsh(AS)
report(f"H(7,3) ball, line + one star ({len(S)} vertices): lambda_2 = {ev[-2]:.3f} > 3, so it is excluded",
       len(S) == 49 and ev[-2] > 3 + 1e-6)

print("ALL PASS" if ok_all else "SOME CHECKS FAILED")
