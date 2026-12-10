"""Independent checks for CODE99 §10 (Proposition 10.7 and Theorem 10.8): closed form of the pair Gram matrix,
block decomposition of its kernel, and the rigidity engine scripts/code99_rigidity.cpp.

  (a) E (Lemma 10.4(b), rows E1(P) then E2(P)) is symmetric and G = -2(E + w w^T) with w = (1, -1).
  (b) ker E is the direct sum of the kernels of its blocks (orbits of <mu, nu, phi, '>), each block carries
      (1_B, 1_B), and sum(alpha) = sum(beta) on ker E; so rank G = 23 - sum_B dim ker E_B.
  (c) For one configuration and a dump written by code99_rigidity.cpp (RIGID_DUMP=path), recompute every option
      list and every compatibility count with independent code:
        - the Gram matrix from code99_two_star_rank.P0, the Gram rows from code99_mech.pval;
        - the relation test once through the Gram rows (b ⊥ ker G) and once through the closed form of
          Lemma 10.4(c) on the sum-zero kernel, which must agree;
        - norms and products by a generic mod-7 solve of G lam = b.

Usage: python3 code99_rigidity_check.py [config.txt dump.txt]   (without arguments only (a) and (b) run)
"""
import os, sys, random
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from code99_mech import p, pval, X, XBAR, STAR, nullspace_mod
from code99_two_star_rank import P0
from code99_pair_relations import star_eqs, randmatch
from code99_pair_forced import targets

ORDER = list(range(0, 24, 2)) + list(range(1, 24, 2))   # star_eqs interleaves E1(P), E2(P)


def gram(mu, nu, phi):
    A = np.zeros((24, 24), dtype=np.int64)
    for P in range(12):
        A[P, mu[P]] = 1; A[12 + P, 12 + nu[P]] = 1; A[P, 12 + phi[P]] = A[12 + phi[P], P] = 1
    G = (1 - 2 * A - P0) % p; np.fill_diagonal(G, 5); return G


def rank7(M):
    return M.shape[1] - len(nullspace_mod(M)) if len(M) else 0


def solve(M, b):
    n, mcols = M.shape
    aug = np.concatenate([M % p, (b % p).reshape(-1, 1)], axis=1).astype(np.int64)
    piv = []; r = 0
    for c in range(mcols):
        pv = next((i for i in range(r, n) if aug[i, c] % p), None)
        if pv is None: continue
        aug[[r, pv]] = aug[[pv, r]]; aug[r] = aug[r] * pow(int(aug[r, c]), -1, p) % p
        for i in range(n):
            if i != r and aug[i, c]: aug[i] = (aug[i] - aug[i, c] * aug[r]) % p
        piv.append(c); r += 1
    if any(aug[i, -1] % p for i in range(r, n)): return None
    x = np.zeros(mcols, dtype=np.int64)
    for i, c in enumerate(piv): x[c] = aug[i, -1]
    return x


def check_ab(trials=1500, seed=5):
    rng = random.Random(seed)
    J = np.ones((12, 12), dtype=np.int64); Jh = np.block([[J, -J], [-J, J]])
    bad_sym = bad_form = bad_blocks = bad_sums = 0
    for _ in range(trials):
        mu, nu = randmatch(rng), randmatch(rng); phi = list(range(12)); rng.shuffle(phi)
        E = star_eqs(mu, nu, phi)[ORDER] % p; G = gram(mu, nu, phi)
        bad_sym += int(((E - E.T) % p).any()); bad_form += int(((G + 2 * (E + Jh)) % p).any())
        # blocks
        comp = [-1] * 12; nb = 0; phinv = [0] * 12
        for P in range(12): phinv[phi[P]] = P
        for s in range(12):
            if comp[s] >= 0: continue
            st = [s]; comp[s] = nb
            while st:
                q = st.pop()
                for t in (mu[q], nu[q], phi[q], phinv[q], q ^ 1):
                    if comp[t] < 0: comp[t] = nb; st.append(t)
            nb += 1
        tot = 0
        for B in range(nb):
            idx = [P for P in range(12) if comp[P] == B]; cols = idx + [12 + P for P in idx]
            rows = [P for P in idx] + [12 + P for P in idx]          # E1(P), E2(P) for P in B (block row order)
            EB = E[np.ix_(rows, cols)]
            kerB = nullspace_mod(EB); tot += len(kerB)
            # equations of block B vanish off its coordinates
            off = [c for c in range(24) if c not in cols]
            if E[np.ix_(rows, off)].any(): bad_blocks += 1
        kerE = nullspace_mod(E)
        if len(kerE) != tot: bad_blocks += 1
        for kv in kerE:
            if (sum(kv[:12]) - sum(kv[12:])) % p: bad_sums += 1
        if rank7(G) != 23 - tot: bad_blocks += 1
    print(f'(a) {trials} random configurations: E symmetric fails {bad_sym}; G = -2(E + ww^T) fails {bad_form} -> '
          f'{"PASS" if bad_sym == bad_form == 0 else "FAIL"}')
    print(f'(b) block decomposition / rank formula fails {bad_blocks}; sum(alpha) = sum(beta) on ker E fails {bad_sums} -> '
          f'{"PASS" if bad_blocks == bad_sums == 0 else "FAIL"}')
    return bad_sym == bad_form == bad_blocks == bad_sums == 0


def check_c(cfgpath, dumppath):
    cfg = list(map(int, open(cfgpath).read().split()))
    if len(cfg) == 37: cfg = cfg[1:]
    mu, nu, phi = cfg[:12], cfg[12:24], cfg[24:36]
    G = gram(mu, nu, phi)
    LAB = [frozenset({X, STAR[i]}) for i in range(12)] + [frozenset({XBAR, STAR[i]}) for i in range(12)]
    S2 = np.zeros((2, 24), dtype=np.int64); S2[0, :12] = 1; S2[1, 12:] = 1
    K = nullspace_mod(np.vstack([star_eqs(mu, nu, phi), S2])) % p
    Nx, Ny, Kt = targets(mu, nu, phi)
    PAIRS = [(a, b) for a in range(12) for b in range(a + 1, 12)]
    LABELS = [(a, b) for (a, b) in PAIRS if a // 2 != b // 2]
    opts = {}; Rdis = 0; nR = 0
    for li, (Pp, Q) in enumerate(LABELS):
        labu = frozenset({STAR[Pp], STAR[Q]})
        pv = np.array([pval(labu, LAB[w]) for w in range(24)])
        lst = []
        for (e1, e2) in PAIRS:
            if mu[e1] == e2 or any(Nx[y, S] == 0 for y in (Pp, Q) for S in (e1, e2)): continue
            for (f1, f2) in PAIRS:
                if nu[f1] == f2 or any(Ny[y, T] == 0 for y in (Pp, Q) for T in (f1, f2)): continue
                if any(Kt[S, T] == 0 for S in (e1, e2) for T in (f1, f2)): continue
                adj = np.zeros(24, dtype=np.int64); adj[[e1, e2]] = 1; adj[[12 + f1, 12 + f2]] = 1
                b = (1 - 2 * adj - pv) % p
                lam = solve(G, b); okGram = lam is not None
                okLem = True
                for kv in K:
                    al, be = kv[:12], kv[12:]
                    c = lambda P_: (3 * al[P_] + al[P_ ^ 1] + 3 * be[P_] + be[P_ ^ 1]) % p
                    if (al[e1] + al[e2] + be[f1] + be[f2] + c(Pp) + c(Q)) % p: okLem = False; break
                nR += 1; Rdis += (okGram != okLem)
                if okGram and int(lam @ b) % p == 5: lst.append(((e1, e2, f1, f2), lam, b))
        opts[li] = lst
    cpp_opts = {}; cpp_c = {}
    for line in open(dumppath):
        t = line.split()
        if not t: continue
        if t[0] == 'L': cpp_opts[int(t[1])] = sorted(tuple(map(int, x.split(',')))[:4] for x in t[5:])
        if t[0] == 'C': cpp_c[(int(t[1]), int(t[2]))] = int(t[3])
    bad = sum(1 for li in opts if sorted(o[0] for o in opts[li]) != cpp_opts.get(li))
    badc = 0; checked = 0
    for l1 in range(60):
        for l2 in range(60):
            if l1 == l2: continue
            la = frozenset({STAR[LABELS[l1][0]], STAR[LABELS[l1][1]]}); lb = frozenset({STAR[LABELS[l2][0]], STAR[LABELS[l2][1]]})
            p0 = pval(la, lb); shl = len(set(LABELS[l1]) & set(LABELS[l2])); cnt = 0
            for (oa, lama, ba) in opts[l1]:
                for (ob, lamb, bb) in opts[l2]:
                    val = int(lama @ bb) % p
                    c = shl + len({oa[0], oa[1]} & {ob[0], ob[1]}) + len({oa[2], oa[3]} & {ob[2], ob[3]})
                    if (val == (1 - p0) % p and c <= 2) or (val == (-1 - p0) % p and c <= 1): cnt += 1
            checked += 1; badc += (cnt != cpp_c.get((l1, l2)))
    ok = Rdis == 0 and bad == 0 and badc == 0
    print(f'(c) relation test: Gram rows vs Lemma 10.4(c) disagree on {Rdis} of {nR} options; option lists differing '
          f'from C++: {bad} of 60; compatibility counts differing: {badc} of {checked} -> {"PASS" if ok else "FAIL"}')
    return ok


def check_d(instances=30, seed=3):
    """(d) The linear algebra of Theorem 10.8 on synthetic quadratic spaces over GF(7), independent of the 99-graph:
    rigid case (24 vectors spanning a non-degenerate 20-space) and the case of a span with a 1-dimensional radical
    (24 vectors spanning rho^perp, rho isotropic): predicted products z_u.z_u' from the Gram rows alone, against the
    true ones.  Radical case: t_u = b_u.kappa0, g_u = b_u - t_u c, a_u = (|z_u|^2 - g_u G^+ g_u)/(2 t_u),
    z_u.z_u' = g_u G^+ g_u' + a_u t_u' + t_u a_u'."""
    rng = np.random.default_rng(seed); n = 20; bad_r = bad_d = done = 0
    for _ in range(instances):
        while True:
            A = rng.integers(0, p, (n, n)); D = (A + A.T) % p
            if rank7(D) == n: break
        Z = rng.integers(0, p, (24, n)); G = Z @ D @ Z.T % p
        if rank7(G) == n:
            U = rng.integers(0, p, (6, n)); B = U @ D @ Z.T % p
            for i in range(6):
                lam = solve(G, B[i])
                for j in range(6): bad_r += (int(lam @ B[j]) - int(U[i] @ D @ U[j])) % p != 0
        while True:
            rho = rng.integers(0, p, n)
            if rho.any() and int(rho @ D @ rho) % p == 0: break
        Vb = np.array(nullspace_mod((D @ rho % p).reshape(1, -1)), dtype=np.int64) % p
        Z = rng.integers(0, p, (24, n - 1)) @ Vb % p
        if rank7(Z) != n - 1: continue
        G = Z @ D @ Z.T % p
        rel = np.array(nullspace_mod(Z.T), dtype=np.int64) % p; kerG = np.array(nullspace_mod(G), dtype=np.int64) % p
        k0 = next(v for v in kerG if rank7(np.vstack([rel, v])) > rank7(rel))
        c = solve(np.vstack([rel, k0]), np.array([0] * len(rel) + [1]))
        U = rng.integers(0, p, (6, n)); B = U @ D @ Z.T % p
        t = [int(B[i] @ k0) % p for i in range(6)]; gs = [(B[i] - t[i] * c) % p for i in range(6)]
        lam = [solve(G, g) for g in gs]
        a = [((int(U[i] @ D @ U[i]) - int(lam[i] @ gs[i])) * pow(2 * t[i] % p, -1, p)) % p if t[i] else None for i in range(6)]
        for i in range(6):
            for j in range(6):
                if a[i] is None or a[j] is None: continue
                bad_d += (int(lam[i] @ gs[j]) + a[i] * t[j] + t[i] * a[j] - int(U[i] @ D @ U[j])) % p != 0
        done += 1
    ok = bad_r == 0 and bad_d == 0
    print(f'(d) synthetic quadratic spaces ({done} instances): rigid products wrong {bad_r}, radical products wrong {bad_d} -> '
          f'{"PASS" if ok else "FAIL"}')
    return ok


if __name__ == '__main__':
    ok = check_d() and check_ab()
    if len(sys.argv) == 3: ok = check_c(sys.argv[1], sys.argv[2]) and ok
    print('ALL PASS' if ok else 'SOME CHECK FAILED')
