"""CODE99.md Theorem 10.2 (g >= 32): every pair configuration of joint residual rank <= 16 is excluded at m <= 16.

For a line {v, x, x'} with configuration (mu, nu, phi) of joint residual rank r, the residuals span d dimensions with
r <= d and m >= 2d - r (CODE99 §10). So at m = 16 a configuration of rank 15 or 16 has d = r: every sum-zero vector of
ker G (dimension k = 22 - r) is a relation. A configuration of rank 14 has d in {14, 15}, so the relations are all of K
or a hyperplane of it.

A relation space W is supported by a joint skeleton only if every one of the 60 labels {P, Q} has an option
(e, e') (a non-adjacent pair of each star, passing the zero entries of N_x, N_x' and K, Lemma 10.5) with
alpha(e) + beta(e') + c_P + c_Q = 0 for every relation in W (Lemma 10.4(c)).

Checks (PASS/FAIL):
 (a) every leaf of results/code99/two_star_dfs_leaves_T16.txt has the listed rank;
 (b) every leaf of rank 15 or 16 either violates the signs of Lemma 10.5 or has a label with no option for W = K;
 (c) the rank-14 leaves: no option for W = K (d = 14, also the case g = 28), and no hyperplane W of K (d = 15)
     such that every label has an option vanishing on W.
Usage: python3 scripts/code99_pair_forced.py"""
import os
import sys
import numpy as np
from code99_mech import p, rank_mod, nullspace_mod
from code99_pair_relations import gram, star_eqs

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'results', 'code99')
PAIRS = [(a, b) for a in range(12) for b in range(a + 1, 12)]
LABELS = [(a, b) for (a, b) in PAIRS if a // 2 != b // 2]


def load_data(path):
    f = open(path).read().split('\n'); nx = int(f[1]); i = 2; MX, MB = [], []
    for _ in range(nx):
        h = f[i].split(); pr = list(map(int, h[:12])); nb = int(h[-1]); m = [0] * 12
        for e in range(6):
            a, b = pr[2 * e], pr[2 * e + 1]; m[a] = b; m[b] = a
        MX.append(m); lst = []
        for j in range(nb):
            q = list(map(int, f[i + 1 + j].split()[:12])); mb = [0] * 12
            for e in range(6):
                a, b = q[2 * e], q[2 * e + 1]; mb[a] = b; mb[b] = a
            lst.append(mb)
        MB.append(lst); i += 1 + nb
    return MX, MB


def targets(mu, nu, phi):
    phinv = [0] * 12
    for P in range(12): phinv[phi[P]] = P
    Nx = np.zeros((12, 12), int); Ny = np.zeros((12, 12), int); K = np.zeros((12, 12), int)
    for y in range(12):
        for S in range(12):
            if S == y:
                Nx[y, S] = Ny[y, S] = 1 - int(phi[S] == S)
            else:
                Nx[y, S] = 2 - int(S == (y ^ 1)) - int(mu[S] == y) - int(phi[S] == y)
                Ny[y, S] = 2 - int(S == (y ^ 1)) - int(nu[S] == y) - int(phinv[S] == y)
    for S in range(12):
        for T in range(12):
            K[S, T] = 1 - int(S == T) if phi[S] == T else 2 - int(S == T) - int(phi[mu[S]] == T) - int(phi[S] == nu[T])
    return Nx, Ny, K


def option_vectors(mu, nu, phi, Kb):
    """For each label: the k-vectors (values on the basis of K) of its options, as an array (n_options x k)."""
    Nx, Ny, Kt = targets(mu, nu, phi)
    NA = np.array([e for e in PAIRS if mu[e[0]] != e[1]]); NB = np.array([e for e in PAIRS if nu[e[0]] != e[1]])
    al, be = Kb[:, :12], Kb[:, 12:]
    c = (3 * al + al[:, [P ^ 1 for P in range(12)]] + 3 * be + be[:, [P ^ 1 for P in range(12)]]) % p
    aE = (al[:, NA[:, 0]] + al[:, NA[:, 1]]) % p
    bF = (be[:, NB[:, 0]] + be[:, NB[:, 1]]) % p
    kz = ((Kt[NA[:, 0]][:, NB[:, 0]] == 0) | (Kt[NA[:, 0]][:, NB[:, 1]] == 0) |
          (Kt[NA[:, 1]][:, NB[:, 0]] == 0) | (Kt[NA[:, 1]][:, NB[:, 1]] == 0))
    out = []
    for (P, Q) in LABELS:
        okE = np.array([min(Nx[P, a], Nx[P, b], Nx[Q, a], Nx[Q, b]) > 0 for a, b in NA])
        okF = np.array([min(Ny[P, a], Ny[P, b], Ny[Q, a], Ny[Q, b]) > 0 for a, b in NB])
        ok = okE[:, None] & okF[None, :] & ~kz
        ii, jj = np.nonzero(ok)
        v = (aE[:, ii] + bF[:, jj] + c[:, [P]] + c[:, [Q]]) % p          # k x n
        out.append(v.T)
    return out


def proj(v):
    nz = np.nonzero(v)[0]
    if len(nz) == 0:
        return None
    inv = pow(int(v[nz[0]]), -1, p)
    return tuple(int(x) * inv % p for x in v)


def main():
    MX, MB = load_data(os.path.join(RES, 'two_star_dfs_all.dat'))
    leaves = []
    for line in open(os.path.join(RES, 'two_star_dfs_leaves_T16.txt')):
        if line.startswith('LEAF'):
            _, x, b, r, ph = line.split()
            leaves.append((int(x), int(b), int(r), [int(t) for t in ph.strip(',').split(',')]))
    S2 = np.zeros((2, 24), dtype=np.int64); S2[0, :12] = 1; S2[1, 12:] = 1
    ok_a = ok_b = 0; n15_16 = 0; r14 = []; sign_dead = 0
    for x, b, r, phi in leaves:
        mu, nu = MX[x], MB[x][b]
        rr = rank_mod(gram(mu, nu, phi)); ok_a += (rr == r)
        if r == 14:
            r14.append((x, b, phi)); continue
        n15_16 += 1
        Nx, Ny, Kt = targets(mu, nu, phi)
        if min(Nx.min(), Ny.min(), Kt.min()) < 0:
            ok_b += 1; sign_dead += 1; continue
        Kb = nullspace_mod(np.vstack([star_eqs(mu, nu, phi), S2])) % p
        vecs = option_vectors(mu, nu, phi, Kb)
        if any(not np.any(np.all(v == 0, axis=1)) for v in vecs):
            ok_b += 1
    print(f'(a) leaves with the listed rank: {ok_a}/{len(leaves)}', 'PASS' if ok_a == len(leaves) else 'FAIL')
    print(f'(b) rank 15-16 leaves excluded: {ok_b}/{n15_16} ({sign_dead} by the signs of Lemma 10.5)',
          'PASS' if ok_b == n15_16 else 'FAIL')
    ok_c = 0
    for x, b, phi in r14:
        mu, nu = MX[x], MB[x][b]
        Kb = nullspace_mod(np.vstack([star_eqs(mu, nu, phi), S2])) % p
        vecs = option_vectors(mu, nu, phi, Kb)
        full_dead = any(not np.any(np.all(v == 0, axis=1)) for v in vecs)
        allowed = None
        for v in vecs:
            if np.any(np.all(v == 0, axis=1)):
                continue
            dirs = {proj(row) for row in v}
            allowed = dirs if allowed is None else allowed & dirs
            if not allowed:
                break
        hyper_dead = allowed is not None and not allowed
        ok_c += full_dead and hyper_dead
    print(f'(c) rank-14 leaves excluded for W = K and for every hyperplane W: {ok_c}/{len(r14)}',
          'PASS' if ok_c == len(r14) else 'FAIL')


if __name__ == '__main__':
    main()
