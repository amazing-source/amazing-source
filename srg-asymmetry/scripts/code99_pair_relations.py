"""CODE99.md §10.3: linear relations among the residuals of the two stars on a line (pair relations).

Checks, each printing PASS/FAIL:
 (a) the closed-form star equations E1, E2 of a sum-zero pair relation (alpha on X_x, beta on X_x') cut out
     exactly ker G_XX on sum-zero vectors, G_XX = (1 - 2A - P0) mod 7 (diagonal 5), on random (mu, nu, phi);
 (b) the 36 aggregate R-equations (M^T M) w = 0, with M^T M fixed by lambda/mu, are implied by E1, E2;
 (c) M^T M has rational rank 34 for every sampled (mu, nu, phi); its rank mod 7 is at most 34 - k, where k is
     the dimension of ker G_XX beyond the two star sums (so a relation must be a kernel vector killed by M);
 (d) on the real srg(243,22,1,2): the skeleton counts N_x, N_x', K and the pairwise common-neighbour bounds
     (same lambda = 1, mu = 2, diameter 2) hold for random vertices and lines.
Usage: python3 scripts/code99_pair_relations.py [trials]"""
import itertools, random, sys
import numpy as np
from code99_mech import p, rank_mod
from code99_two_star_rank import P0
from three_seven_243 import bvls


def randmatch(rng):
    idx = list(range(12)); rng.shuffle(idx); m = [0] * 12
    for k in range(6):
        a, b = idx[2 * k], idx[2 * k + 1]; m[a] = b; m[b] = a
    return m


def gram(mu, nu, phi):
    A = np.zeros((24, 24), dtype=np.int64)
    for P in range(12):
        A[P, mu[P]] = 1; A[12 + P, 12 + nu[P]] = 1; A[P, 12 + phi[P]] = A[12 + phi[P], P] = 1
    G = (1 - 2 * A - P0) % p
    np.fill_diagonal(G, 5)
    return G


def star_eqs(mu, nu, phi):
    """E1 at (x;P): a_mu(P) + a_P' + b_phi(P) + 3b_P + b_P' = 0; E2 at (x';P): b_nu(P) + b_P' + a_phi^-1(P) + 3a_P + a_P' = 0."""
    phinv = [0] * 12
    for P in range(12): phinv[phi[P]] = P
    R = []
    for P in range(12):
        r = [0] * 24; r[mu[P]] += 1; r[P ^ 1] += 1; r[12 + phi[P]] += 1; r[12 + P] += 3; r[12 + (P ^ 1)] += 1; R.append(r)
        r = [0] * 24; r[12 + nu[P]] += 1; r[12 + (P ^ 1)] += 1; r[phinv[P]] += 1; r[P] += 3; r[P ^ 1] += 1; R.append(r)
    return np.array(R) % p


def mtm(mu, nu, phi):
    """M^T M on the 36 points (12 label points, 12 X_x vertices, 12 X_x' vertices), forced by lambda/mu."""
    phinv = [0] * 12
    for P in range(12): phinv[phi[P]] = P
    G = np.zeros((36, 36), dtype=np.int64)
    for y in range(12):
        for z in range(12):
            G[y, z] = 10 if y == z else int(y // 2 != z // 2)
            G[12 + y, 12 + z] = 10 if y == z else 1 - int(mu[y] == z)
            G[24 + y, 24 + z] = 10 if y == z else 1 - int(nu[y] == z)
    for y in range(12):
        for S in range(12):
            if S == y:
                nx = ny = 1 - int(phi[S] == S)
            else:
                nx = 2 - int(S == (y ^ 1)) - int(mu[S] == y) - int(phi[S] == y)
                ny = 2 - int(S == (y ^ 1)) - int(nu[S] == y) - int(phinv[S] == y)
            G[y, 12 + S] = G[12 + S, y] = nx
            G[y, 24 + S] = G[24 + S, y] = ny
    for S in range(12):
        for T in range(12):
            K = 1 - int(S == T) if phi[S] == T else 2 - int(S == T) - int(phi[mu[S]] == T) - int(phi[S] == nu[T])
            G[12 + S, 24 + T] = G[24 + T, 12 + S] = K
    return G


def lmap():
    """w = (c, alpha, beta) on the 36 points as a linear function of gamma = (alpha, beta)."""
    L = np.zeros((36, 24), dtype=np.int64)
    for P in range(12):
        L[P, P] += 3; L[P, P ^ 1] += 1; L[P, 12 + P] += 3; L[P, 12 + (P ^ 1)] += 1
        L[12 + P, P] = 1; L[24 + P, 12 + P] = 1
    return L


def check_bvls(rng, trials=4):
    A = bvls(); n = len(A); N = [set(np.nonzero(A[i])[0]) for i in range(n)]
    third = lambda a, b: next(iter(N[a] & N[b]))
    bad = chk = 0
    for _ in range(trials):
        v = rng.randrange(n); x = rng.choice(sorted(N[v])); xp = third(v, x)
        Nv = N[v]; OTHER = sorted(Nv - {x, xp}); mate = {P: third(v, P) for P in Nv}
        D2 = [w for w in range(n) if w != v and w not in Nv]
        lab = {w: frozenset(N[w] & Nv) for w in D2}
        Xx = {next(iter(lab[w] - {x})): w for w in D2 if x in lab[w]}
        Xp = {next(iter(lab[w] - {xp})): w for w in D2 if xp in lab[w]}
        R = [w for w in D2 if x not in lab[w] and xp not in lab[w]]
        mu = {S: next(T for T in OTHER if Xx[T] in N[Xx[S]] and T != S) for S in OTHER}
        nu = {S: next(T for T in OTHER if Xp[T] in N[Xp[S]] and T != S) for S in OTHER}
        phi = {S: next(T for T in OTHER if Xp[T] in N[Xx[S]]) for S in OTHER}
        phinv = {b: a for a, b in phi.items()}
        pi = {u: frozenset(S for S in OTHER if Xx[S] in N[u]) for u in R}
        pip = {u: frozenset(S for S in OTHER if Xp[S] in N[u]) for u in R}
        NA = sorted(sorted(e) for e in itertools.combinations(OTHER, 2) if mu[e[0]] != e[1])
        NB = sorted(sorted(e) for e in itertools.combinations(OTHER, 2) if nu[e[0]] != e[1])
        chk += 2; bad += (sorted(map(sorted, pi.values())) != NA) + (sorted(map(sorted, pip.values())) != NB)
        for y in OTHER:
            for S in OTHER:
                nx = sum(1 for u in R if y in lab[u] and S in pi[u]); ny = sum(1 for u in R if y in lab[u] and S in pip[u])
                if S == y:
                    tx = ty = 1 - int(phi[S] == S)
                else:
                    tx = 2 - int(S == mate[y]) - int(mu[S] == y) - int(phi[S] == y)
                    ty = 2 - int(S == mate[y]) - int(nu[S] == y) - int(phi[y] == S)
                chk += 2; bad += (nx != tx) + (ny != ty)
        for S in OTHER:
            for T in OTHER:
                K = sum(1 for u in R if S in pi[u] and T in pip[u])
                t = 1 - int(S == T) if phi[S] == T else 2 - int(S == T) - int(phi[mu[S]] == T) - int(phi[S] == nu[T])
                chk += 1; bad += (K != t)
        inX = lambda u, S: int(S in pi[u]); inY = lambda u, S: int(S in pip[u])
        for u in R:
            for S in lab[u]:
                for val in (inX(u, S) + inY(u, phi[S]), inX(u, mu[S]) + inY(u, phi[S]),
                            inY(u, S) + inX(u, phinv[S]), inY(u, nu[S]) + inX(u, phinv[S]),
                            inX(u, S) + inY(u, S)):
                    chk += 1; bad += val > 1
        for i, u in enumerate(R):
            for u2 in R[i + 1:]:
                if lab[u] & lab[u2]:
                    chk += 1; bad += bool(pi[u] & pi[u2]) and bool(pip[u] & pip[u2])
    return bad, chk


if __name__ == '__main__':
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    rng = random.Random(1)
    S2 = np.zeros((2, 24), dtype=np.int64); S2[0, :12] = 1; S2[1, 12:] = 1
    L = lmap()
    ok_a = ok_b = ok_c = 0; kdist = {}; rq = set(); r7d = {}; nvalid = 0
    for t in range(trials):
        mu, nu = randmatch(rng), randmatch(rng); phi = list(range(12)); rng.shuffle(phi)
        G, E = gram(mu, nu, phi), star_eqs(mu, nu, phi)
        kG = rank_mod(np.vstack([G, S2])); kE = rank_mod(np.vstack([E, S2])); kGE = rank_mod(np.vstack([G, E, S2]))
        ok_a += (kG == kE == kGE)
        Mt = mtm(mu, nu, phi); Ag = (Mt % p) @ L % p
        ok_b += (rank_mod(np.vstack([E, Ag, S2])) == kE)
        if Mt.min() < 0:            # not a possible configuration (a forced count would be negative)
            continue
        nvalid += 1
        r7 = rank_mod(Mt % p); rQ = np.linalg.matrix_rank(Mt.astype(float)); rq.add(int(rQ))
        k = 24 - kE; kdist[k] = kdist.get(k, 0) + 1
        ok_c += (rQ == 34 and r7 <= 34 - k); r7d[(k, r7)] = r7d.get((k, r7), 0) + 1
    print(f'(a) E1,E2 = ker G_XX on sum-zero vectors: {ok_a}/{trials}', 'PASS' if ok_a == trials else 'FAIL')
    print(f'(b) aggregate R-equations implied by E1,E2: {ok_b}/{trials}', 'PASS' if ok_b == trials else 'FAIL')
    print(f'(c) rank_Q(M^T M) = 34 and rank_7(M^T M) <= 34 - k: {ok_c}/{nvalid} sign-valid configurations', 'PASS' if ok_c == nvalid else 'FAIL')
    print('    (k, rank_7 M^T M) counts:', sorted(r7d.items()))
    bad, chk = check_bvls(rng)
    print(f'(d) skeleton counts and pairwise bounds on srg(243,22,1,2): {chk - bad}/{chk}', 'PASS' if bad == 0 else 'FAIL')
