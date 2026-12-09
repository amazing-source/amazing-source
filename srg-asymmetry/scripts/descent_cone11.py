"""D12: the cone above the start of Part 10 (DESCENT.md Part 11).

Every check can fail; each line ends in PASS or FAIL and the script exits 1 on any FAIL. INFO lines are
observations.

Walks of norm-14 reflections from the starts of Part 10 are recorded in results/descent/cone11_walks.txt, step by
step (the vector of each step in the frame of the simplex it leaves). This script rebuilds the starts, replays every
walk, and checks at every simplex V_k (start V_0, frame distance d, 7-rank r):

(a) The starts. V of DESCENT.md §49 (rebuilt by D11), the lift of excess 2420 (results/descent/start11_V2420.txt), and
    the lift of excess 2288 found by CP-SAT (§56), rebuilt from its certificate (w_1, w_2) below: each has
    V^T V = 49(I + J), V = V^T, V 1 = -70 1, 7-rank 21.
(b) The steps. Each recorded step is a move (norm 14, V^T r = 0 mod 7) of the recorded direction (up exactly when
    r mod 7 is not in the code C_V), with the recorded excess and 7-rank after it. The hub classes stay (0, 99, 0).
(c) The start lies below (Corollary 24.2, Theorem 37.1). ker(V_k mod 7) is contained in ker(V_0 mod 7), and the
    frame distance is d(V_k, V_0) = r - 21: S = V_k V_0^T + 7 t 1^T (t the hub of V_k) is = 0 mod 7 and S/7 has
    7-rank r - 21 (Corollary 37.2(a); in the start's frame the rows of S/7 span the code I of Proposition 37.4).
(d) Down-moves (Lemmas 6.1, 31.1, 54.1). The complete list of norm-14 vectors of C_V + 7Z^99, by enumeration:
    - there are at least r - 21 of them (up to sign), and the word of each lies in B = V ker(V_0 mod 7), so each
      keeps the start below; an INFO line counts those beyond r - 21 (none on the recorded walks);
    - along a walk of up-steps the transported steps t_j = s_{r_k} ... s_{r_{j+1}}(r_j) are among them, and their
      words are independent mod 7.
(e) The start's frame (Lemma 54.2, Proposition 54.3). For every down-move and every recorded step rho at V_k, the
    vector x = Q^T rho with Q = V_k V_0^{-1} = (V_k V_0^T + 7 t 1^T)/49 is integral, has norm 14 and V_0^T x = 0
    mod 7: a move at the start. It is orthogonal mod 7 to the code I of (c). Moreover C_{V_0} + I is direct of
    dimension r; the pulled-back down-moves are exactly the norm-14 vectors of I + 7Z^99 (enumerated); an up-step
    pulls back outside C_{V_0} + I and a down-step into I. On the up-prefix of each walk the pulled-back steps q_j
    are pairwise orthogonal and V_k = V_0 - sum_j q_j (V_0^T q_j / 7)^T.
(f) Optional (--full, about 40 minutes): the complete list of moves at the simplex of 7-rank 24 where the walk of
    §50 stopped (2 203 365 up to sign; 3 down-moves; the best lowers the excess by 72), and Lemma 11.3 at one
    up-step from it: the moves after the step are exactly the reflected moves orthogonal mod 7 to the step.

Usage: python3 -I descent_cone11.py              (about 1.5 minutes)
       python3 -I descent_cone11.py --full       (adds (f))
       python3 -I descent_cone11.py walk START SEED N P_DOWN [P_RAND]
           a walk from START (V, V2420 or V2288): least excess change among the up-moves found by pair sums of short
           vectors of L_V and local search (§55) and the complete list of down-moves; tabu on the last 30 steps and
           on simplices already visited; with probability P_DOWN a random down-move, with probability P_RAND a
           random one of the ten best moves. Prints the walk in the format of results/descent/cone11_walks.txt.
       python3 -I descent_cone11.py cone WALK N_STEPS WIDTH BRANCH
           beam search over the up-walks from the simplex after the first N_STEPS steps of the recorded walk WALK:
           keeps the WIDTH walks of least excess, each extended by its BRANCH best up-moves, with complete move
           lists carried by Lemma 11.3 (§55). 'cone sec50 3 10 10' takes about 20 minutes (17 for the first list)
           and 5 GB, and prints the best walk in the format of results/descent/cone11_walks.txt (walk 'beam').
       python3 -I descent_cone11.py lift SECONDS WORKERS
           CP-SAT over the lifts (w_1, w_2) of the residue pair of D11, minimizing the excess of the start (§56);
           'lift 1500 1' reaches excess 2288 and the lower bound 1716.

Needs numpy, python-flint and fpylll (pip install fpylll); 'lift' needs ortools.
"""
import hashlib
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import descent_calibration as D  # noqa: E402
from descent_calibration import check, info  # noqa: E402
import descent_start11 as S11  # noqa: E402

RESULTS = os.path.join(HERE, '..', 'results', 'descent')
WALKS = os.path.join(RESULTS, 'cone11_walks.txt')
ONE = np.ones(99, dtype=np.int64)
# the lift of least excess found by CP-SAT (§56): column i, row j: (sign, exponents)
W2288 = [
    [(1, (0, 2, 5, 9, 10)), (0, ()), (1, (0, 1, 2, 4, 7)), (-1, (0,)), (-1, (0,)), (1, (0,)), (-1, (0,)),
     (-1, (0,)), (1, (0, 2, 5, 9, 10))],
    [(1, (10,)), (1, (0, 2, 4, 8)), (1, (9,)), (-1, (2, 3)), (-1, (1, 6)), (-1, (3,)), (-1, (3, 4)), (-1, (3, 6)),
     (1, (9,))],
]


# ---------------------------------------------------------------- starts

def quotient():
    v = np.array(S11.V_VEC, dtype=np.int64)
    E = 7 * np.eye(9, dtype=np.int64) - np.outer(v, v)
    return -E @ (np.eye(9, dtype=np.int64) + 1)


def start_from_W(data, Dm):
    Wc = [[S11.gr(s, e) for s, e in col] for col in data]
    if S11.gram_W(Wc) != [[14, 0], [0, 14]]:
        return None
    return S11.build_V(S11.X_from_W(Wc), Dm)


def load_matrix(path):
    return np.array([[int(x) for x in line.split()] for line in open(path) if not line.startswith('#')],
                    dtype=np.int64)


def is_start(V):
    return (np.array_equal(V.T @ V, 49 * (np.eye(99, dtype=np.int64) + 1)) and np.array_equal(V, V.T)
            and np.array_equal(V @ ONE, -70 * ONE))


def starts():
    Dm = quotient()
    out = {'V': S11.build_V(S11.X_from_W(S11.W_columns()), Dm),
           'V2420': load_matrix(os.path.join(RESULTS, 'start11_V2420.txt')),
           'V2288': start_from_W(W2288, Dm)}
    return out


def part_a():
    S = starts()
    for name, ex in (('V', 2596), ('V2420', 2420), ('V2288', 2288)):
        V = S[name]
        ok = V is not None and is_start(V)
        check(f'D12(a) start {name}: V^T V = 49(I + J), V = V^T, V 1 = -70 1, excess {ex}, 7-rank 21',
              ok and D.excess(V) == ex and D.rank7(V) == 21,
              f'excess {D.excess(V)}, 7-rank {D.rank7(V)}, entries {sorted(set(V.flatten().tolist()))}' if ok else '')
    return S


# ---------------------------------------------------------------- linear algebra mod 7

def rank7(M):
    M = np.asarray(M, dtype=np.int64)
    return D.rank7(M % 7) if M.size else 0


def kernel(V):
    return np.array(D.kernel7(V), dtype=np.int64).reshape(-1, 99)


def canon(v):
    v = np.asarray(v, dtype=np.int64)
    i = int(np.nonzero(v)[0][0])
    return tuple((v if v[i] > 0 else -v).tolist())


def hub_classes(V):
    m = np.mod((V @ ONE) // 10, 10)
    return (int(np.isin(m, (1, 9)).sum()), int(np.isin(m, (3, 7)).sum()), int((m == 5).sum()))


# ---------------------------------------------------------------- enumeration (fpylll)

def _enumerate(B, R2, batch=50000):
    """all vectors of norm <= R2 of the lattice spanned by the rows of B (one of each +- pair), as int64 rows"""
    from fpylll import IntegerMatrix, LLL, BKZ, GSO, Enumeration, EnumerationError
    from fpylll.algorithms.bkz2 import BKZReduction
    A = IntegerMatrix.from_matrix(B)
    LLL.reduction(A)
    BKZReduction(A)(BKZ.Param(block_size=20, max_loops=4, flags=BKZ.AUTO_ABORT | BKZ.MAX_LOOPS))
    n = A.nrows
    Bm = np.array([[A[i, j] for j in range(A.ncols)] for i in range(n)], dtype=np.int64)
    M = GSO.Mat(A)
    M.update_gso()
    buf, chunks = [], []

    def flush():
        if buf:
            chunks.append(np.rint(np.array(buf)).astype(np.int64) @ Bm)
            buf.clear()

    def cb(sol):
        buf.append(sol)
        if len(buf) >= batch:
            flush()
        return False
    try:
        Enumeration(M, 1, callbackf=cb).enumerate(0, n, R2 + 0.01, 0)
    except EnumerationError:
        pass
    flush()
    return np.vstack(chunks) if chunks else np.zeros((0, A.ncols), dtype=np.int64)


def down_moves(V):
    """the complete list of norm-14 vectors of C_V + 7 Z^99, one of each +- pair (Lemma 6.1)"""
    P = _enumerate(D.lattice_from_code(D.code_basis(V), 99), 14)
    P = P[(P * P).sum(1) == 14]
    return np.array(sorted({canon(p) for p in P}), dtype=np.int64).reshape(-1, 99)


def code_vectors14(G):
    """the complete list of norm-14 vectors of span(rows of G mod 7) + 7 Z^99, one of each +- pair"""
    basis = D.code_basis(np.asarray(G, dtype=np.int64).T % 7)
    if not basis:
        return np.zeros((0, 99), dtype=np.int64)
    P = _enumerate(D.lattice_from_code(basis, 99), 14)
    P = P[(P * P).sum(1) == 14]
    return np.array(sorted({canon(p) for p in P}), dtype=np.int64).reshape(-1, 99)


def all_moves(V):
    """the complete list of moves (norm-14 vectors of L_V), one of each +- pair"""
    P = _enumerate(D.reflection_lattice(V), 14)
    return P[(P * P).sum(1) == 14]


def short_vectors(V, R2):
    P = _enumerate(D.reflection_lattice(V), R2)
    return P[(P * P).sum(1) > 0]


# ---------------------------------------------------------------- excess changes and the move finder of §55

def fexc(x):
    a = np.abs(x)
    return a * (a - 1)


def delta_excess(V, R, chunk=20000):
    """excess(s_r V) - excess(V) for every row r of R (norm 14, so at most 14 nonzero entries)"""
    R = np.asarray(R, dtype=np.int64)
    out = np.empty(len(R), dtype=np.int64)
    F0 = fexc(V)
    for s in range(0, len(R), chunk):
        Rc = R[s:s + chunk]
        Wc = (Rc @ V) // 7
        idx = np.argsort(-np.abs(Rc), axis=1, kind='stable')[:, :14]
        coef = np.take_along_axis(Rc, idx, axis=1)
        new = V[idx] - coef[:, :, None] * Wc[:, None, :]
        out[s:s + chunk] = (fexc(new) - F0[idx]).sum((1, 2))
    return out


def canon_rows(R):
    R = np.asarray(R, dtype=np.int64)
    if not len(R):
        return R.reshape(0, 99)
    first = R[np.arange(len(R)), (R != 0).argmax(1)]
    return np.unique(R * np.where(first < 0, -1, 1)[:, None], axis=0)


def pair_sums14(S, cap, rng):
    """norm-14 vectors a + b, a - b with a, b short vectors of L_V (at most cap, sampled before they are built)"""
    if len(S) < 2:
        return np.zeros((0, 99), dtype=np.int64)
    n = (S * S).sum(1)
    I, J, G = [], [], []
    for s0 in range(0, len(S), 2000):
        Gc = S[s0:s0 + 2000] @ S.T
        for sgn in (1, -1):
            ii, jj = np.nonzero(n[s0:s0 + 2000, None] + n[None, :] + 2 * sgn * Gc == 14)
            ii = ii + s0
            m = ii < jj if sgn == 1 else ii != jj
            I.append(ii[m])
            J.append(jj[m])
            G.append(np.full(int(m.sum()), sgn))
    I, J, G = np.concatenate(I), np.concatenate(J), np.concatenate(G)
    if len(I) > cap:
        k = rng.choice(len(I), cap, replace=False)
        I, J, G = I[k], J[k], G[k]
    if not len(I):
        return np.zeros((0, 99), dtype=np.int64)
    return canon_rows(S[I] + G[:, None] * S[J])


def local_search(V, seeds, S, rounds=20, top=60):
    """hill-climb on the excess change, neighbours r + s with s in +-S and |r + s|^2 = 14"""
    SS = np.vstack([S, -S])
    ns = (SS * SS).sum(1)
    cur = canon_rows(seeds)
    if not len(cur):
        return cur, np.zeros(0, dtype=np.int64)
    d = delta_excess(V, cur)
    o = np.argsort(d, kind='stable')[:top]
    cur = cur[o]
    pool = {tuple(r): int(x) for r, x in zip(cur, d[o])}
    for _ in range(rounds):
        ii, jj = np.nonzero(2 * (cur @ SS.T) + ns[None, :] == 0)
        if not len(ii):
            break
        nb = np.array([r for r in canon_rows(cur[ii] + SS[jj]) if tuple(r) not in pool],
                      dtype=np.int64).reshape(-1, 99)
        if not len(nb):
            break
        for r, x in zip(nb, delta_excess(V, nb)):
            pool[tuple(r)] = int(x)
        newcur = np.array([k for k, _ in sorted(pool.items(), key=lambda kv: kv[1])[:top]], dtype=np.int64)
        if np.array_equal(newcur, cur):
            break
        cur = newcur
    items = sorted(pool.items(), key=lambda kv: kv[1])
    return (np.array([k for k, _ in items], dtype=np.int64).reshape(-1, 99),
            np.array([v for _, v in items], dtype=np.int64))


def up_moves_found(V, rng):
    S = short_vectors(V, 8)
    if len(S) < 60:
        S = short_vectors(V, 10)
    if len(S) > 4000:
        S = S[rng.choice(len(S), 4000, replace=False)]
    parts = [x for x in (pair_sums14(S, 100000, rng), np.array(D.pair_moves(V), dtype=np.int64).reshape(-1, 99))
             if len(x)]
    if not parts:
        return np.zeros((0, 99), dtype=np.int64), np.zeros(0, dtype=np.int64)
    seeds = canon_rows(np.vstack(parts))
    seeds = seeds[((seeds * seeds).sum(1) == 14) & np.all((seeds @ V) % 7 == 0, axis=1)]
    if not len(seeds):
        return seeds, np.zeros(0, dtype=np.int64)
    R, d = local_search(V, seeds, S)
    Kp = kernel(V.T)                       # rows span C_V^perp
    up = ~np.all((R @ Kp.T) % 7 == 0, axis=1)
    return R[up], d[up]


def key(V):
    return hashlib.sha1(np.ascontiguousarray(V).tobytes()).hexdigest()


def walk_main():
    name, seed, n, p_down = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
    p_rand = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
    V = starts()[name]
    rng = np.random.default_rng(seed)
    tabu, seen, prev = [], set(), None
    print(f'walk {name}_s{seed} {name}')
    for k in range(1, n + 1):
        seen.add(key(V))
        Ru, du = up_moves_found(V, rng)
        Rd = down_moves(V)
        dd = delta_excess(V, Rd) if len(Rd) else np.zeros(0, dtype=np.int64)
        tab = {canon(t) for t in tabu}
        good = []
        if len(Rd) and rng.random() < p_down:
            # a random down-step that does not just undo the last step
            good = [(int(d), 'down', r) for r, d in zip(Rd, dd) if key(D.reflect(V, r)) != prev]
            rng.shuffle(good)
        if not good:
            cand = sorted([(int(d), 'up', r) for r, d in zip(Ru, du)] + [(int(d), 'down', r) for r, d in zip(Rd, dd)],
                          key=lambda c: c[0])
            cand = [c for c in cand if canon(c[2]) not in tab]
            for c in cand[:40]:
                if key(D.reflect(V, c[2])) not in seen:
                    good.append(c)
                if len(good) >= 10:
                    break
        if not good:
            break
        prev = key(V)
        i = 0 if rng.random() >= p_rand else int(rng.integers(len(good)))
        d, kind, r = good[i]
        V = D.reflect(V, r)
        tabu = (tabu + [r])[-30:]
        print(f'step {k} {kind} {D.excess(V)} {D.rank7(V)} ' + ' '.join(str(int(x)) for x in r), flush=True)


# ---------------------------------------------------------------- the checks along recorded walks

def read_walks(path=WALKS):
    walks, cur = [], None
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if f[0] == 'walk':
            cur = {'name': f[1], 'start': f[2], 'steps': []}
            walks.append(cur)
        elif f[0] == 'step':
            cur['steps'].append((f[2], int(f[3]), int(f[4]), np.array([int(x) for x in f[5:]], dtype=np.int64)))
    return walks


def frame_distance(V, V0):
    """S = V V0^T + 7 t 1^T, the 49-fold change of frame (Corollary 37.2(a) with V0 1 = -70 1)"""
    t = (V @ ONE) // 10
    S = V @ V0.T + 7 * np.outer(t, ONE)
    if np.any(S % 7):
        return None, None
    return rank7(S // 7), S // 7


def pull_back(V, V0, rho):
    """Q^T rho with Q = V V0^{-1} = (V V0^T + 7 t 1^T)/49, if integral"""
    t = (V @ ONE) // 10
    y = V0 @ (V.T @ rho) + 7 * ONE * int(t @ rho)
    return None if np.any(y % 49) else y // 49


def check_walk(w, S, stats):
    V0 = S[w['start']]
    V = V0.copy()
    K0 = kernel(V0)
    r0 = D.rank7(V0)
    T = []                           # transported up-steps (in the current frame); None after a down-step
    ok_b = ok_c = ok_d = ok_dT = ok_e = ok_f = ok_q = True
    nsimp = nup_only = 0
    pure_up = True
    qs = []                          # pull-backs to the start's frame of the up-steps of the pure up-prefix
    for k in range(len(w['steps']) + 1):
        r = D.rank7(V)
        nsimp += 1
        # (c) the start lies below, and the frame distance
        Kk = kernel(V)
        below = rank7(np.vstack([K0, Kk])) == len(K0)
        dist, S7 = frame_distance(V, V0)
        ok_c &= below and dist == r - r0
        # (d) the down-moves
        Rd = down_moves(V)
        Bk = (V @ K0.T).T % 7
        dB = rank7(Bk)
        inB = all(rank7(np.vstack([Bk, x[None, :]])) == dB for x in Rd)
        ok_d &= dB == r - r0 and inB and len(Rd) >= r - r0
        stats['extra'] += len(Rd) - (r - r0)
        if pure_up:
            nup_only += 1
            sd, st = {canon(x) for x in Rd}, {canon(t) for t in T}
            ok_dT &= st <= sd and rank7(np.array(T).reshape(-1, 99)) == len(T)
            # the other down-moves: sums and differences of two transported steps with inner product -+7
            for x in sd - st:
                stats['extra_up'] += 1
                xs = np.array(x)
                stats['extra_pair'] += any(np.array_equal(xs, a + s * b) or np.array_equal(xs, -(a + s * b))
                                           for i, a in enumerate(T) for b in T[i + 1:] for s in (1, -1))
        # (e) pull-back of the down-moves and of the next step
        nxt = [w['steps'][k][3]] if k < len(w['steps']) else []
        for rho in list(Rd) + nxt:
            x = pull_back(V, V0, rho)
            ok_e &= (x is not None and int(x @ x) == 14 and not np.any((V0.T @ x) % 7)
                     and (S7 is None or not np.any((S7 @ x) % 7)))
            stats['pulled'] += 1
        # (e) in the start's frame: C_{V_0} + I is direct of dimension r, the down-moves are Q x for the norm-14
        # vectors x of I + 7Z^99, and the next step, if up, has its pull-back outside C_{V_0} + I (Proposition 54.3)
        if S7 is not None:
            dI = rank7(S7)
            A = np.vstack([V0 % 7, S7 % 7])
            ok_e4 = rank7(A) == r
            pulled = {canon(pull_back(V, V0, rho)) for rho in Rd}
            ok_e4 &= pulled == {canon(x) for x in code_vectors14(S7)}
            for rho in nxt:
                x = pull_back(V, V0, rho)
                if x is not None and w['steps'][k][0] == 'up':
                    ok_e4 &= rank7(np.vstack([A, x[None, :]])) == r + 1
                elif x is not None:
                    ok_e4 &= rank7(np.vstack([S7, x[None, :]])) == dI
            ok_f &= bool(ok_e4)
        else:
            ok_f = False
        stats['down'] += len(Rd)
        if k == len(w['steps']):
            break
        kind, ex, rk, rho = w['steps'][k]
        Kp = kernel(V.T)
        is_up = not np.all((Kp @ rho) % 7 == 0)
        okm = int(rho @ rho) == 14 and not np.any((V.T @ rho) % 7) and is_up == (kind == 'up')
        q = pull_back(V, V0, rho)
        if okm:
            V = D.reflect(V, rho)
            okm = D.excess(V) == ex and D.rank7(V) == rk and hub_classes(V) == (0, 99, 0)
        ok_b &= okm
        if not okm:
            break
        if kind == 'up' and pure_up:
            T = [t - (int(t @ rho) // 7) * rho if int(t @ rho) % 7 == 0 else None for t in T] + [rho.copy()]
            if any(t is None for t in T):
                ok_dT = False
                pure_up = False
            # in the start's frame: pairwise orthogonal pull-backs, and a product of commuting reflections
            if q is None:
                ok_q = False
            else:
                ok_q &= all(int(q @ p) == 0 for p in qs)
                qs.append(q)
                ok_q &= np.array_equal(V, V0 - sum(np.outer(p, V0.T @ p // 7) for p in qs))
        else:
            pure_up = False
        stats['up' if kind == 'up' else 'dn'] += 1
    stats['simplices'] += nsimp
    exs = [s[1] for s in w['steps']]
    lab = (f"walk {w['name']} from {w['start']}: {len(w['steps'])} steps, excess {D.excess(V0)} -> "
           f"{min(exs) if exs else D.excess(V0)}, 7-rank 21 -> {max(s[2] for s in w['steps']) if exs else 21} (max)")
    check(f'D12(b) {lab}: every step is a move of the recorded direction, excess and 7-rank as recorded, '
          f'hub classes (0, 99, 0)', ok_b)
    check(f'D12(c) {w["name"]}: the start lies below and d(V, V_0) = r - 21 at all {nsimp} simplices', ok_c)
    check(f'D12(d) {w["name"]}: at every simplex dim B = r - 21, at least r - 21 down-moves, and every down-move has '
          f'its word in B (keeps the start below)', ok_d)
    check(f'D12(d) {w["name"]}: on the first {nup_only} simplices (up-steps only) the transported steps are '
          f'independent mod 7 and are down-moves (Lemma 54.1)', ok_dT)
    check(f'D12(e) {w["name"]}: every down-move and every step pulls back to a move at the start, orthogonal mod 7 '
          f'to I (Lemma 54.2)', ok_e)
    check(f'D12(e) {w["name"]}: in the start\'s frame C_(V_0) + I is direct of dimension r, the down-moves are '
          f'exactly the norm-14 vectors of I + 7Z^99, and each up-step leaves C_(V_0) + I (Proposition 54.3)', ok_f)
    check(f'D12(e) {w["name"]}: the {len(qs)} up-steps of the up-prefix pull back to pairwise orthogonal moves q_j of '
          f'the start, and V_k = V_0 - sum_j q_j (V_0^T q_j / 7)^T (commuting reflections)', ok_q)


def part_walks(S):
    stats = {'simplices': 0, 'down': 0, 'pulled': 0, 'up': 0, 'dn': 0, 'extra': 0, 'extra_up': 0, 'extra_pair': 0}
    for w in read_walks():
        check_walk(w, S, stats)
    info(f"{stats['simplices']} simplices, {stats['up']} up-steps and {stats['dn']} down-steps; "
         f"{stats['down']} down-moves enumerated, {stats['pulled']} vectors pulled back")
    info(f"down-moves beyond r - 21: {stats['extra']} in all; {stats['extra_up']} on up-walks, of which "
         f"{stats['extra_pair']} are t_i + t_j or t_i - t_j for two transported steps")


# ---------------------------------------------------------------- (f) complete move lists

def pull(R, r):
    """Lemma 11.3: the moves after the up-step r are s_r(rho) for the moves rho with rho.r = 0 (mod 7)"""
    ip = R @ r
    keep = ip % 7 == 0
    return R[keep] - np.outer(ip[keep] // 7, r)


def part_full(S):
    w = [x for x in read_walks() if x['name'] == 'sec50'][0]
    V = S[w['start']]
    for kind, ex, rk, rho in w['steps']:
        V = D.reflect(V, rho)
    t0 = time.time()
    R = all_moves(V)
    Kp = kernel(V.T)
    down = np.all((R @ Kp.T) % 7 == 0, axis=1)
    d = delta_excess(V, R)
    vals, cnt = np.unique(d[~down], return_counts=True)
    check('D12(f) the simplex of 7-rank 24 where the walk of §50 stopped has 2 203 365 moves (up to sign), 3 of them '
          'down; the best lowers the excess by 72',
          len(R) == 2203365 and int(down.sum()) == 3 and int(vals[0]) == -72,
          f'{len(R)} moves, {int(down.sum())} down, best {list(zip(vals[:4].tolist(), cnt[:4].tolist()))}, '
          f'{time.time() - t0:.0f}s')
    # Lemma 11.3 at the best up-step
    r = R[~down][np.argmin(d[~down])]
    V1 = D.reflect(V, r)
    R1 = all_moves(V1)
    P = pull(R, r)
    same = {canon(x) for x in P} == {canon(x) for x in R1}
    check('D12(f) Lemma 11.3 after the best up-step: the moves are exactly the reflected moves orthogonal mod 7 to the '
          'step', same, f'{len(R1)} moves = {len(R1) / len(R):.4f} of the moves before')


# ---------------------------------------------------------------- the beam search of §55

def cone_main():
    name, nsteps, width, branch = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    S = starts()
    w = [x for x in read_walks() if x['name'] == name][0]
    V = S[w['start']]
    for kind, ex, rk, rho in w['steps'][:nsteps]:
        V = D.reflect(V, rho)
    t0 = time.time()
    R = all_moves(V).astype(np.int8)  # entries of a move are at most 3 in size; int8 keeps the beam in memory
    print(f'{len(R)} moves at excess {D.excess(V)}, 7-rank {D.rank7(V)} ({time.time() - t0:.0f}s)', flush=True)
    beam = [(D.excess(V), V, R, [])]
    best = beam[0]
    while beam:
        cands, stats, nd, nup = [], [], [], []
        for ex, W, R, hist in beam:
            Rl = R.astype(np.int64)
            down = np.all((Rl @ kernel(W.T).T) % 7 == 0, axis=1)
            up = Rl[~down]
            d = delta_excess(W, up) if len(up) else np.zeros(0, dtype=np.int64)
            stats.append(f'[{ex} r={D.rank7(W)} moves={len(R)} down={int(down.sum())} '
                         f'best={int(d.min()) if len(d) else None}]')
            for i in np.argsort(d, kind='stable')[:branch]:
                cands.append((ex + int(d[i]), W, R, hist, up[i]))
            nd.append(int(down.sum()) - (D.rank7(W) - 21))
            nup.append(len(up))
        print(f'level {len(beam[0][3])}: {len(beam)} simplices, down-moves minus (r - 21) in {sorted(set(nd))}, '
              f'up-moves from {min(nup)} to {max(nup)}; ' + ' '.join(stats[:6]), flush=True)
        cands.sort(key=lambda c: c[0])
        seen, beam = set(), []
        for exn, W, R, hist, r in cands:
            Wn = D.reflect(W, r)
            h = key(np.sort(np.abs(Wn), axis=None))
            if h in seen:
                continue
            seen.add(h)
            beam.append((exn, Wn, pull(R, r).astype(np.int8), hist + [r]))
            if len(beam) >= width:
                break
        if beam and beam[0][0] < best[0]:
            best = beam[0]
    print(f'best excess {best[0]} at 7-rank {D.rank7(best[1])}')
    W = S[w['start']]
    for kind, ex, rk, rho in w['steps'][:nsteps]:
        W = D.reflect(W, rho)
    for k, r in enumerate(best[3], nsteps + 1):
        W = D.reflect(W, r)
        print(f'step {k} up {D.excess(W)} {D.rank7(W)} ' + ' '.join(str(int(x)) for x in r))


# ---------------------------------------------------------------- the lift of least excess (§56)

def lift_main():
    """CP-SAT over the lifts (w_1, w_2) of the residue pair (u_1, u_2) of D11, minimizing the excess of the start"""
    from ortools.sat.python import cp_model
    secs, workers = float(sys.argv[2]), int(sys.argv[3])
    m, A = S11.lift_model(True)
    Dm = quotient()
    U =[[int(S11.gr(s, e).sum()) % 11 for s, e in col] for col in S11.W_DATA]
    ut = [[S11.BAL[x] for x in col] for col in U]
    F = [abs(x) * (abs(x) - 1) for x in range(-12, 13)]
    cache, obj = {}, []

    def prod(x, y):
        k = (min(id(x), id(y)), max(id(x), id(y)))
        if k not in cache:
            z = m.NewBoolVar('')
            if x is y:
                m.Add(z == x)
            else:
                m.AddMultiplicationEquality(z, [x, y])
            cache[k] = z
        return cache[k]
    # entry s of the circulant block (a, b) of V, as a linear expression in the exponent indicators; the excess of V
    # is 11 times the weighted sum of |x|(|x| - 1) over these entries
    for a in range(9):
        for b in range(a, 9):
            mab = (int(Dm[a, b]) - sum(ut[i][a] * ut[i][b] for i in range(2)) + (7 if a == b else 0)) // 11
            for s in range(11):
                if a == b and s > 5:
                    continue
                terms = []
                for i in range(2):
                    if A[i][a] is None or A[i][b] is None:
                        continue
                    sg = A[i][a][0] * A[i][b][0]
                    for t in range(11):
                        terms.append(sg * prod(A[i][a][1][t], A[i][b][1][(t - s) % 11]))
                val = m.NewIntVar(-12, 12, '')
                m.Add(val == mab - (7 if (a == b and s == 0) else 0) + sum(terms))
                fv = m.NewIntVar(0, max(F), '')
                m.AddElement(val + 12, F, fv)
                obj.append((1 if (a == b and s == 0) else 2) * fv)
    m.Minimize(sum(obj))
    sv = cp_model.CpSolver()
    sv.parameters.max_time_in_seconds = secs
    sv.parameters.num_workers = workers

    class CB(cp_model.CpSolverSolutionCallback):
        def __init__(self):
            super().__init__()
            self.t0 = time.time()

        def on_solution_callback(self):
            print(f'  {time.time() - self.t0:6.0f}s  excess {11 * self.ObjectiveValue():.0f}', flush=True)
    st = sv.Solve(m, CB())
    print(f'status {sv.StatusName(st)}: best excess {11 * sv.ObjectiveValue():.0f}, '
          f'lower bound {11 * sv.BestObjectiveBound():.0f}')
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        Wc = S11.W_from_solution(A, sv.Value)
        V = S11.build_V(S11.X_from_W(Wc), Dm)
        print(f'start: is a start {is_start(V)}, excess {D.excess(V)}, 7-rank {D.rank7(V)}')
        print('W', [[(int(np.sign(e.sum())) if e.any() else 0, tuple(np.nonzero(e)[0].tolist())) for e in col]
                    for col in Wc])


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'walk':
        walk_main()
        return
    if len(sys.argv) > 1 and sys.argv[1] == 'cone':
        cone_main()
        return
    if len(sys.argv) > 1 and sys.argv[1] == 'lift':
        lift_main()
        return
    t0 = time.time()
    print('D12: the cone above the start of Part 10 (DESCENT.md Part 11)')
    S = part_a()
    part_walks(S)
    if '--full' in sys.argv:
        part_full(S)
    print(('ALL CHECKS PASS' if not D.FAILS else f'{len(D.FAILS)} CHECKS FAILED') + f'  ({time.time() - t0:.0f}s)')
    sys.exit(1 if D.FAILS else 0)


if __name__ == '__main__':
    main()
