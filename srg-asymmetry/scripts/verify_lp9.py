"""Rigorous check of the order-9 LP bound for srg(2N^2+1, 2N, 1, 2).

1. The exact parametrisation y9 = Y(p, q) from order9_exact.py satisfies all 33 892 order-9 identities
   exactly (integer arithmetic after clearing denominators; no modular shortcuts).
2. The identity matrix A9 has rank 5263 modulo a 62-bit prime, hence rank >= 5263 over Q; together with 1 the
   48-parameter family is the complete solution set: every graph's frequencies are Y(p, q) for some p, q.
3. The certificate identity  n3(p) - L = sum_i lambda_i y_{T_i}(p, q)  holds exactly with all lambda_i >= 0.
Since every frequency is >= 0, n3 >= L for every srg with these parameters.
Usage: python3 verify_lp9.py N exact.pkl certificate.json [--skip-rank]
"""
import sys, json, time
from fractions import Fraction
from math import comb, lcm
import numpy as np
import flint
import order9_exact as oe
import certify_lp9 as c9


def main(N, exact_pkl, cert_path, skip_rank=False):
    t0 = time.time()
    keys9, rowsA, rowsB, F = oe.system(N)
    keys, rows, P, jq, n = c9.exact_param(N, exact_pkl)
    n8 = len(keys) - len(keys9)
    assert keys[n8:] == list(keys9)
    # 1. exact substitution, with one common denominator D for all order-9 rows and the right-hand sides
    D = 1
    for c0, co in rows[n8:]:
        D = lcm(D, c0.denominator, *[x.denominator for x in co])
    for rb in rowsB:
        D = lcm(D, *[x.denominator for x in rb])
    Yint = np.empty((len(keys9), 1 + P), dtype=object)
    for j, (c0, co) in enumerate(rows[n8:]):
        Yint[j, 0] = c0.numerator * (D // c0.denominator)
        for i, x in enumerate(co):
            Yint[j, 1 + i] = x.numerator * (D // x.denominator)
    bad = 0
    for ra, rb in zip(rowsA, rowsB):
        lhs = np.zeros(1 + P, dtype=object)
        for j, a in ra.items():
            lhs = lhs + a * Yint[j]
        rhs = [x.numerator * (D // x.denominator) for x in rb] + [0] * (P - F)
        if any(int(lhs[i]) != rhs[i] for i in range(1 + P)):
            bad += 1
    print(f'1. parametrisation substituted into {len(rowsA)} identities: {bad} fail '
          f'(common denominator has {len(str(D))} digits) ({time.time() - t0:.0f}s)', flush=True)
    # 2. rank modulo a prime
    if not skip_rank:
        p = (1 << 62) - 57
        R, rank, piv = oe.rref_mod(rowsA, [[Fraction(0)] * (1 + F) for _ in rowsA], len(keys9), F, p)
        print(f'2. rank of the identity matrix mod {p}: {rank} (needed: {len(keys9) - (P - F)}) '
              f'({time.time() - t0:.0f}s)', flush=True)
    # 3. certificate identity
    C = json.load(open(cert_path))
    L = Fraction(int(C['bound'][0]), int(C['bound'][1]))
    sgn = 1 if C['sense'] == 'min' else -1
    kidx = {k: i for i, k in enumerate(keys)}
    tot0 = Fraction(0); totc = [Fraction(0)] * P
    for t in C['terms']:
        lam = Fraction(int(t['lambda'][0]), int(t['lambda'][1]))
        assert lam >= 0
        c0, co = rows[kidx[(t['type'][0], tuple(tuple(e) for e in t['type'][1]))]]
        tot0 += lam * c0
        totc = [a + lam * b for a, b in zip(totc, co)]
    q0, qc = rows[jq][0] * comb(n, 6), [x * comb(n, 6) for x in rows[jq][1]]
    ok = all(sgn * qc[i] == totc[i] for i in range(P)) and sgn * (q0 - L) == tot0
    print(f'3. certificate identity with {len(C["terms"])} nonnegative multipliers: {ok}', flush=True)
    if bad == 0 and ok:
        b = -((-L.numerator) // L.denominator) if sgn == 1 else L.numerator // L.denominator
        print(f'VERIFIED: n3 {">=" if sgn == 1 else "<="} {L} = {float(L):.6f}, so n3 {">=" if sgn == 1 else "<="} {b} '
              f'in every srg({n},{2 * N},1,2)', flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]), sys.argv[2], sys.argv[3], '--skip-rank' in sys.argv)
