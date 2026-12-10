"""D14: the ratchet breaks (DESCENT.md Part 13).

Every check can fail; each line ends in PASS or FAIL and the script exits 1 on any FAIL. INFO lines are
observations.

(a) A rotation at the start V of Part 10 (excess 2596, 7-rank 21): two orthogonal moves q, x of norm 14 whose sum
    c = q + x is a vector of norm 28 of the code lattice C_V + 7Z^99. q mod 7 is outside C_V (an up-move).
(b) V1 = s_q V is a simplex of 7-rank 22. x is still a move at V1 (q.x = 0) and now a down-move: x mod 7 lies in
    C_{V1} = C_V + <q> because x = c - q with c in C_V. V2 = s_x V1 is a simplex: symmetric, V2 1 = -70 1,
    7-rank 21, excess 2592.
(c) The start no longer lies below: rank([V2; V] mod 7) = 22 > 21, and dim(C_V + C_{V2}) = 22. So Conjecture 54.4
    (the ratchet) is false, and Corollary 54.5 and the count of §57 do not apply to walks that rotate.
(d) The residue-forced bound (Proposition 64.1): E(W) >= 2 #{entries = +-2 mod 7} + 6 #{entries = +-3 mod 7}, on
    the starts of Part 10 and on V1, V2.
(e) Optional (--full, needs fpylll): the code lattice C_V + 7Z^99 has exactly 110 vectors of norm 28 up to sign and
    none of smaller nonzero norm, as found by agents BR2 and IM6.

The rotation (q, x) was found by agent BR2 (meet-in-the-middle splits of the 110 words of norm 28); the same mechanism
was found independently by agent BR1.

Usage: python3 -I descent_rotation.py          (a few seconds)
       python3 -I descent_rotation.py --full   (adds (e))
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import descent_calibration as D  # noqa: E402
import descent_cone11 as C11  # noqa: E402

FAILS = []
Q_SUPPORT = [(7, -1), (12, 1), (13, 1), (20, 1), (26, -1), (31, 1), (49, -1), (52, 1), (60, -1), (67, 1), (77, 1),
             (82, -1), (84, -1), (90, -1)]
X_SUPPORT = [(1, 1), (14, -1), (15, -1), (18, -1), (34, 1), (37, -1), (39, -1), (43, 1), (44, 1), (46, -1), (55, 1),
             (66, -1), (79, 1), (95, 1)]


def check(label, ok, extra=''):
    print(f'  [{"PASS" if ok else "FAIL"}] {label}{(": " + extra) if extra else ""}', flush=True)
    if not ok:
        FAILS.append(label)


def info(s):
    print(f'  [INFO] {s}', flush=True)


def vec(support):
    v = np.zeros(99, dtype=np.int64)
    for i, s in support:
        v[i] = s
    return v


def reflect(V, r):
    """s_r applied to the columns of V, for a move r of norm 14 (V^T r = 0 mod 7)."""
    w = V.T @ r
    assert np.all(w % 7 == 0)
    return V - np.outer(r, w // 7)


def is_simplex(V):
    return np.array_equal(V.T @ V, 49 * (np.eye(99, dtype=np.int64) + 1))


def code_rank(rows):
    return D.rank7(np.asarray(rows, dtype=np.int64) % 7)


def residue_bound(W):
    r = W % 7
    return 2 * int(np.isin(r, (2, 5)).sum()) + 6 * int(np.isin(r, (3, 4)).sum())


def main():
    full = '--full' in sys.argv
    S = C11.starts()
    V = S['V']
    one = np.ones(99, dtype=np.int64)
    q, x = vec(Q_SUPPORT), vec(X_SUPPORT)
    c = q + x
    print('D14(a) the rotation at the start V')
    CV = np.array(D.code_basis(V), dtype=np.int64).reshape(-1, 99)
    r0 = D.rank7(V)
    check('start V: simplex, symmetric, V 1 = -70 1, excess 2596, 7-rank 21',
          is_simplex(V) and np.array_equal(V, V.T) and np.array_equal(V @ one, -70 * one) and D.excess(V) == 2596
          and r0 == 21 and len(CV) == 21)
    check('q, x have norm 14, q.x = 0, and both are moves at V (V^T q = V^T x = 0 mod 7)',
          int(q @ q) == 14 and int(x @ x) == 14 and int(q @ x) == 0 and np.all((V.T @ q) % 7 == 0)
          and np.all((V.T @ x) % 7 == 0))
    check('c = q + x has norm 28 and lies in C_V + 7Z^99', int(c @ c) == 28 and code_rank(np.vstack([CV, c])) == 21)
    check('q mod 7 is outside C_V (q is an up-move)', code_rank(np.vstack([CV, q])) == 22)
    print('D14(b) up along q, then down along x')
    V1 = reflect(V, q)
    C1 = np.array(D.code_basis(V1), dtype=np.int64).reshape(-1, 99)
    check('V1 = s_q V is a simplex of 7-rank 22', is_simplex(V1) and D.rank7(V1) == 22 and len(C1) == 22,
          f'excess {D.excess(V1)}')
    check('x is a move at V1 and a down-move there (x mod 7 in C_{V1})',
          np.all((V1.T @ x) % 7 == 0) and code_rank(np.vstack([C1, x])) == 22)
    V2 = reflect(V1, x)
    check('V2 = s_x V1: simplex, symmetric, V2 1 = -70 1, 7-rank 21, excess 2592',
          is_simplex(V2) and np.array_equal(V2, V2.T) and np.array_equal(V2 @ one, -70 * one) and D.rank7(V2) == 21
          and D.excess(V2) == 2592, f'excess {D.excess(V2)}, 7-rank {D.rank7(V2)}')
    print('D14(c) the start no longer lies below')
    C2 = np.array(D.code_basis(V2), dtype=np.int64).reshape(-1, 99)
    check('rank([V2; V] mod 7) = 22 > 21 = rank V2 (ker V2bar not inside ker Vbar)',
          D.rank7(np.vstack([V2, V]) % 7) == 22)
    check('dim(C_V + C_{V2}) = 22: the walk gave back part of the start code', code_rank(np.vstack([CV, C2])) == 22)
    print('D14(d) the residue-forced bound E >= 2 #(+-2) + 6 #(+-3)')
    rows = [('V', V), ('V2420', S['V2420']), ('V2288', S['V2288']), ('V1', V1), ('V2', V2)]
    ok = True
    for name, W in rows:
        E, F = D.excess(W), residue_bound(W)
        info(f'{name}: excess {E}, residue-forced part {F} ({100 * F / E:.0f}%)')
        ok &= E >= F
    check('E >= F on all five simplices', ok)
    if full:
        print('D14(e) short vectors of the code lattice at V')
        P = C11._enumerate(D.lattice_from_code(D.code_basis(V), 99), 28)
        norms = (P * P).sum(1)
        n28 = len({C11.canon(p) for p in P[norms == 28]})
        small = int(((norms > 0) & (norms < 28)).sum())
        check('C_V + 7Z^99 has 110 vectors of norm 28 up to sign and none of smaller nonzero norm',
              n28 == 110 and small == 0, f'{n28} of norm 28, {small} smaller')
    print('D14:', 'ALL CHECKS PASS' if not FAILS else f'{len(FAILS)} FAILED: {FAILS}')
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
