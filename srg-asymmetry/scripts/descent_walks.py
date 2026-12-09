"""DESCENT.md Part 2: the calibration walks in the 50-world (experiments, not proofs).

Integer V (50 x 50) with V^T V = 49 I; excess E(V) = sum |v|(|v| - 1); moves are integral reflections
(|r|^2 in {7, 14}, V^T r = 0 mod 7). Every state is re-checked exactly (V^T V = 49 I at the end of each walk);
move lists come from fpylll's enumeration (complete when rank_7 V >= 12) or a randomized Schnorr-Euchner search
(when the lattice is dense). The outcomes are observations, reported as such in DESCENT.md section 7.

  walk  SEED STEPS T0 T1 [CAP]    annealed excess descent from 7I (Boltzmann choice, tabu 12); CAP = rank cap
  phi   SEED STEPS T0 T1 BETA     the same with potential excess + BETA * rank_7
  kicks K1,K2,.. TRIALS           from the Paley matrix C: K random moves, then a cold descent (T 2 -> 0.2); back to 0?
  ascent SEED STEPS T             excess ascent from C (7I is the unique maximum, so success = monotone path)
  rank  SEED STEPS T              walk from C that minimizes rank_7 (only in-code moves can lower it)
  explore SEED ROUNDS             explore-and-quench from 7I
  keep  K1,K2,.. TRIALS           kicked states (same seeds as kicks): rank_7 and dim(C_V cap C_Paley)

Runs reported in DESCENT.md: walk 1 200 20 0.5; walk 2 200 20 0.5 16; phi 21 300 20 0.5 30; phi 22 300 20 0.5 80;
explore 11 150; explore 12 150; kicks 5,10,20,40 4; kicks 100,200,400 2 (only k = 100 complete); keep 5,10,20,40 4;
ascent 1 200 3.0; rank 1 80 0.3.
Needs fpylll (pip install fpylll) and python-flint.  Usage: python3 -I descent_walks.py walk 1 200 20 0.5
"""
import math
import random
import site
import sys
import time

sys.path.append(site.getusersitepackages())
import flint
import numpy as np
from fpylll import IntegerMatrix, GSO, Enumeration

P = 7
CAP = 400000


def paley_conference50():
    els = [(a, b) for a in range(7) for b in range(7)]
    def chi(z):
        a, b = z
        if a == 0 and b == 0:
            return 0
        n = pow((a * a + b * b) % 7, 3, 7)
        return 1 if n == 1 else -1
    Q = np.array([[chi(((y[0] - x[0]) % 7, (y[1] - x[1]) % 7)) for y in els] for x in els], dtype=np.int64)
    C = np.zeros((50, 50), dtype=np.int64)
    C[0, 1:] = 1; C[1:, 0] = 1; C[1:, 1:] = Q
    return C


def rank_mod(M, p=P):
    return flint.nmod_mat([[int(x) % p for x in row] for row in M], p).rank()


def kernel_mod(Mt, p=P):
    """basis (rows) of {r : Mt r = 0 mod p}, entries lifted to [-(p-1)/2, (p-1)/2]"""
    A = flint.nmod_mat([[int(x) % p for x in row] for row in Mt], p)
    X, nullity = A.nullspace()
    n = A.ncols()
    vecs = []
    for j in range(nullity):
        v = [int(X[i, j]) for i in range(n)]
        v = [x - p if x > p // 2 else x for x in v]
        vecs.append(v)
    return vecs


def lattice_basis(V, p=P):
    """LLL-reduced basis of L_V = {r in Z^n : V^T r = 0 mod p}"""
    n = V.shape[0]
    gens = kernel_mod(V.T, p) + [[p if i == j else 0 for j in range(n)] for i in range(n)]
    H = flint.fmpz_mat(gens).hnf()
    rows = [list(map(int, H.tolist()[i])) for i in range(H.nrows())]
    rows = [r for r in rows if any(r)]
    assert len(rows) == n
    B = flint.fmpz_mat(rows).lll()
    return np.array([[int(x) for x in row] for row in B.tolist()], dtype=np.int64)


def norm2(r):
    return int(np.dot(r, r))


def canon(r):
    r = np.asarray(r, dtype=np.int64)
    nz = np.nonzero(r)[0]
    if len(nz) and r[nz[0]] < 0:
        r = -r
    return tuple(int(x) for x in r)


def reflect(V, r):
    r = np.asarray(r, dtype=np.int64)
    n2 = norm2(r)
    w = V.T @ r
    assert np.all(w % 7 == 0) and n2 in (7, 14)
    u = w // 7
    return V - (14 // n2) * np.outer(r, u)


def excess(V):
    a = np.abs(V)
    return int(np.sum(a * (a - 1)))


def rand_enum(B, R2, rng, want=(7, 14), max_out=400, node_limit=200000):
    """randomized Schnorr-Euchner: collect lattice vectors with norm in `want` (up to sign)."""
    n = B.shape[0]
    Bf = B.astype(float)
    Bs = np.zeros_like(Bf); mu = np.zeros((n, n)); bn = np.zeros(n)
    for i in range(n):
        v = Bf[i].copy()
        for j in range(i):
            mu[i, j] = np.dot(Bf[i], Bs[j]) / bn[j]
            v -= mu[i, j] * Bs[j]
        Bs[i] = v; bn[i] = np.dot(v, v)
    out = set(); x = [0] * n; nodes = [0]; eps = 1e-6
    def rec(k, partial):
        if len(out) >= max_out or nodes[0] > node_limit:
            return
        nodes[0] += 1
        c = -sum(mu[i, k] * x[i] for i in range(k + 1, n))
        rem = R2 + eps - partial
        span = math.sqrt(max(rem, 0) / bn[k])
        lo, hi = math.ceil(c - span), math.floor(c + span)
        opts = list(range(lo, hi + 1)); rng.shuffle(opts)
        for xk in opts:
            x[k] = xk
            d = (xk - c) ** 2 * bn[k]
            if partial + d > R2 + eps:
                continue
            if k == 0:
                if any(x):
                    v = np.array(x, dtype=np.int64) @ B
                    if norm2(v) in want:
                        out.add(canon(v))
            else:
                rec(k - 1, partial + d)
            if len(out) >= max_out or nodes[0] > node_limit:
                break
        x[k] = 0
    rec(n - 1, 0.0)
    return out


def enum_short(B, R2=14):
    A = IntegerMatrix.from_matrix(B.tolist())
    M = GSO.Mat(A); M.update_gso()
    sols = Enumeration(M, nr_solutions=CAP).enumerate(0, A.nrows, R2 + 0.5, 0)
    if len(sols) >= CAP:
        return None
    C = np.array([[int(round(c)) for c in co] for _, co in sols], dtype=np.int64)
    return C @ B


def moves(V, rng):
    """all norm-7/14 reflection vectors (complete when the lattice is sparse), as an m x n array"""
    n = V.shape[0]
    B = lattice_basis(V)
    vecs = enum_short(B) if rank_mod(V) >= 12 else None
    complete = vecs is not None
    if vecs is None:
        perm = list(range(n)); rng.shuffle(perm)
        Bp = lattice_basis(V[perm])
        got = rand_enum(Bp, 14, rng, max_out=3000, node_limit=400000)
        for i in range(n):
            for j in range(i + 1, n):
                for s in (1, -1):
                    v = Bp[i] + s * Bp[j]
                    if norm2(v) in (7, 14): got.add(canon(v))
        vecs = np.zeros((len(got), n), dtype=np.int64)
        for k, g in enumerate(got):
            vecs[k, perm] = np.array(g)
    nn = np.einsum('ij,ij->i', vecs, vecs)
    vecs = vecs[(nn == 7) | (nn == 14)]
    # canonical sign, dedupe
    first = np.argmax(vecs != 0, axis=1)
    sg = np.sign(vecs[np.arange(len(vecs)), first])
    vecs = vecs * sg[:, None]
    vecs = np.unique(vecs, axis=0)
    return vecs, complete


def delta_excess_batch(V, R):
    """excess change for each reflection vector (rows of R)"""
    nn = np.einsum('ij,ij->i', R, R)
    c = (14 // nn)
    U = (R @ V) // 7                      # rows u^T = r^T V / 7
    out = np.zeros(len(R), dtype=np.int64)
    absV_rows = np.abs(V).sum(axis=1)
    for k in range(len(R)):
        rows = np.nonzero(R[k])[0]
        new = np.abs(V[rows] - c[k] * np.outer(R[k, rows], U[k])).sum()
        out[k] = absV_rows[rows].sum() - new
    return out


def in_code_mask(V, R):
    """True where r mod 7 lies in the column code of V (move keeps the code)"""
    K = kernel_mod(V.T)                  # basis of C_V^perp
    if not K:
        return np.ones(len(R), dtype=bool)
    Km = np.array(K, dtype=np.int64)
    return np.all((R @ Km.T) % 7 == 0, axis=1)


def walk(seed, steps, T0, T1, n=50, rho_cap=None, start=None, log_every=10, verbose=True):
    rng = random.Random(seed)
    V = 7 * np.eye(n, dtype=np.int64) if start is None else start.copy()
    best = (excess(V), 0, V.copy()); tabu = []
    for step in range(steps):
        T = T0 * (T1 / T0) ** (step / max(1, steps - 1))
        R, complete = moves(V, rng)
        if len(R) == 0:
            break
        keep = np.array([canon(r) not in tabu for r in R])
        if rho_cap is not None and rank_mod(V) >= rho_cap:
            keep &= in_code_mask(V, R)
        R = R[keep]
        if len(R) == 0:
            break
        ds = delta_excess_batch(V, R).astype(float)
        w = np.exp(-(ds - ds.min()) / T)
        i = rng.choices(range(len(R)), weights=w)[0]
        V = reflect(V, R[i]); tabu.append(canon(R[i])); tabu = tabu[-12:]
        e = excess(V)
        if e < best[0]:
            best = (e, step + 1, V.copy())
        if verbose and ((step + 1) % log_every == 0 or e == 0):
            print(f'  seed {seed} step {step+1}: excess {e}, best {best[:2]}, rank7 {rank_mod(V)}, '
                  f'#moves {len(R)}{"" if complete else "+"}, dE [{int(ds.min())},{int(ds.max())}], T {T:.2f}', flush=True)
        if e == 0:
            break
    assert np.array_equal(V.T @ V, 49 * np.eye(n, dtype=np.int64))
    return V, best


def walk_phi(seed, steps, T0, T1, beta, n=50, top=150, log_every=10):
    rng = random.Random(seed)
    V = 7 * np.eye(n, dtype=np.int64); rho = 0
    best = (excess(V), 0, V.copy()); tabu = []
    for step in range(steps):
        T = T0 * (T1 / T0) ** (step / max(1, steps - 1))
        R, complete = moves(V, rng)
        R = R[[canon(r) not in tabu for r in R]]
        if len(R) == 0: break
        dE = delta_excess_batch(V, R).astype(float)
        inc = in_code_mask(V, R)
        # exact rank change for the most promising candidates (by dE, in-code ones have drho = 0)
        order = np.argsort(dE)[:top]
        drho = np.full(len(R), np.nan)
        drho[inc] = 0
        for k in order:
            if np.isnan(drho[k]):
                drho[k] = rank_mod(reflect(V, R[k])) - rho
        ok = ~np.isnan(drho)
        Rk, phi = R[ok], dE[ok] + beta * drho[ok]
        w = np.exp(-(phi - phi.min()) / T)
        i = rng.choices(range(len(Rk)), weights=w)[0]
        V = reflect(V, Rk[i]); tabu.append(canon(Rk[i])); tabu = tabu[-12:]
        rho = rank_mod(V); e = excess(V)
        if e < best[0]: best = (e, step + 1, V.copy())
        if (step + 1) % log_every == 0 or e == 0:
            print(f'  seed {seed} beta {beta} step {step+1}: excess {e}, best {best[:2]}, rank7 {rho}, #moves {len(R)}, T {T:.2f}', flush=True)
        if e == 0: break
    assert np.array_equal(V.T @ V, 49 * np.eye(n, dtype=np.int64))
    return V, best


def ascent(seed, steps, T, start, log_every=5, strict=True):
    rng = random.Random(seed)
    V = start.copy(); tabu = []; path = [V.copy()]
    for step in range(steps):
        R, complete = moves(V, rng)
        R = R[[canon(r) not in tabu for r in R]]
        if len(R) == 0: break
        ds = delta_excess_batch(V, R).astype(float)   # excess change
        if strict:
            up = ds > 0
            if not up.any():
                print(f'  step {step}: no excess-increasing move ({len(R)} moves{"" if complete else "+"}); local max {excess(V)}', flush=True)
                break
            R, ds = R[up], ds[up]
        w = np.exp((ds - ds.max()) / T)
        i = rng.choices(range(len(R)), weights=w)[0]
        V = reflect(V, R[i]); tabu.append(canon(R[i])); tabu = tabu[-12:]
        path.append(V.copy())
        if (step + 1) % log_every == 0:
            print(f'  step {step+1}: excess {excess(V)} rank7 {rank_mod(V)} #moves {len(R)}{"" if complete else "+"} '
                  f'dE [{int(ds.min())},{int(ds.max())}]', flush=True)
        if excess(V) == 2100: print('  reached 2100 (7I up to signed permutation)'); break
    return V, path


def rank_walk(seed, steps, T, start, wE=0.01, log_every=5):
    rng = random.Random(seed)
    V = start.copy(); tabu = []; rho = rank_mod(V); best = (rho, 0)
    hist = []
    for step in range(steps):
        R, complete = moves(V, rng)
        R = R[[canon(r) not in tabu for r in R]]
        if len(R) == 0: print('  no moves'); break
        inc = in_code_mask(V, R)
        dE = delta_excess_batch(V, R).astype(float)
        # exact drho for in-code moves (0 or -1); out-of-code moves: drho in {0, +1}; sample a few exactly
        drho = np.full(len(R), np.nan)
        idx_in = np.nonzero(inc)[0]
        for k in idx_in: drho[k] = rank_mod(reflect(V, R[k])) - rho
        idx_out = np.nonzero(~inc)[0]
        if len(idx_out):
            sample = rng.sample(list(idx_out), min(60, len(idx_out)))
            for k in sample: drho[k] = rank_mod(reflect(V, R[k])) - rho
        ok = ~np.isnan(drho)
        Rk, phi = R[ok], drho[ok] + wE * dE[ok]
        w = np.exp(-(phi - phi.min()) / T)
        i = rng.choices(range(len(Rk)), weights=w)[0]
        V = reflect(V, Rk[i]); tabu.append(canon(Rk[i])); tabu = tabu[-20:]
        rho = rank_mod(V); hist.append((rho, excess(V)))
        if rho < best[0]: best = (rho, step + 1)
        if (step + 1) % log_every == 0 or rho == 0:
            print(f'  step {step+1}: rho {rho} excess {excess(V)} | #moves {len(R)}{"" if complete else "+"} '
                  f'in-code {len(idx_in)} (down {int(np.sum(drho[idx_in] < 0)) if len(idx_in) else 0}) | best rho {best}', flush=True)
        if rho == 0: break
    return V, hist


def kicks(ks, trials):
    C = paley_conference50()
    for k in ks:
        ok = 0
        for t in range(trials):
            rng = random.Random(7919 * k + t)
            V = C.copy()
            for _ in range(k):
                R, _ = moves(V, rng)
                V = reflect(V, R[rng.randrange(len(R))])
            e0, r0 = excess(V), rank_mod(V)
            t0 = time.time()
            V2, best = walk(seed=t, steps=2 * k + 30, T0=2.0, T1=0.2, start=V, verbose=False)
            ok += best[0] == 0
            print(f'k={k} trial {t}: kicked to excess {e0} (rank7 {r0}) -> best {best[0]} at step {best[1]}, '
                  f'final rank7 {rank_mod(V2)} ({time.time()-t0:.0f}s)', flush=True)
        print(f'k={k}: reached excess 0 in {ok}/{trials}', flush=True)


def keep(ks, trials):
    C = paley_conference50()
    rC = rank_mod(C)
    for k in ks:
        out = []
        for t in range(trials):
            rng = random.Random(7919 * k + t)
            V = C.copy()
            for _ in range(k):
                R, _ = moves(V, rng)
                V = reflect(V, R[rng.randrange(len(R))])
            rv = rank_mod(V)
            out.append((rv, rv + rC - rank_mod(np.hstack([V, C])), excess(V)))
        print(f'k={k}: (rank7, dim(C_V cap C_C), excess) = {out}', flush=True)


def explore(seed, rounds):
    V, best = walk(seed, 120, 20.0, 3.0, verbose=False)
    print(f'seed {seed}: after descent excess {excess(V)} rank7 {rank_mod(V)}', flush=True)
    t0 = time.time()
    qmins = []
    for r in range(rounds):
        V, _ = walk(seed * 1000 + r, 10, 3.0, 3.0, start=V, verbose=False)
        Q, qb = walk(seed * 7777 + r, 25, 0.3, 0.1, start=V, verbose=False)
        qmins.append(qb[0])
        print(f'  round {r}: explore excess {excess(V)} rank7 {rank_mod(V)} | quench min {qb[0]} | best so far {min(qmins)} '
              f'({time.time()-t0:.0f}s)', flush=True)
        if qb[0] == 0:
            print('FOUND EXCESS 0')
            break


def main():
    mode, a = sys.argv[1], sys.argv[2:]
    t = time.time()
    if mode == 'walk':
        cap = int(a[4]) if len(a) > 4 else None
        V, best = walk(int(a[0]), int(a[1]), float(a[2]), float(a[3]), rho_cap=cap)
        print(f'seed {a[0]} cap {cap}: best excess {best[0]} at step {best[1]} (rank7 {rank_mod(best[2])}), '
              f'final {excess(V)}, {time.time()-t:.0f}s')
    elif mode == 'phi':
        V, best = walk_phi(int(a[0]), int(a[1]), float(a[2]), float(a[3]), float(a[4]))
        print(f'seed {a[0]} beta {a[4]}: best excess {best[0]} at step {best[1]} (rank7 {rank_mod(best[2])}), '
              f'{time.time()-t:.0f}s')
    elif mode == 'kicks':
        kicks([int(x) for x in a[0].split(',')], int(a[1]))
    elif mode == 'ascent':
        V, path = ascent(int(a[0]), int(a[1]), float(a[2]), paley_conference50())
        ex = [excess(Pm) for Pm in path]
        print(f'seed {a[0]}: final excess {excess(V)} rank7 {rank_mod(V)}, max {max(ex)}, steps {len(path)-1}, '
              f'{time.time()-t:.0f}s')
    elif mode == 'rank':
        V, hist = rank_walk(int(a[0]), int(a[1]), float(a[2]), paley_conference50())
        print(f'seed {a[0]}: final rho {rank_mod(V)} excess {excess(V)}, min rho {min(h[0] for h in hist)}, '
              f'{time.time()-t:.0f}s')
    elif mode == 'explore':
        explore(int(a[0]), int(a[1]))
    elif mode == 'keep':
        keep([int(x) for x in a[0].split(',')], int(a[1]))
    else:
        sys.exit(__doc__)


if __name__ == '__main__':
    main()
