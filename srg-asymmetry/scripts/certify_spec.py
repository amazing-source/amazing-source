"""Exact certificate for the spectral order-8 bound on n3 in srg(2N^2+1, 2N, 1, 2).

Constraints: the exact order-8 local-counting solution (9 parameters, local_counting.py), y_T >= 0, standard flag
blocks, and linear spectral blocks with root-vector rows for both eigenvalues (kernel_blocks.py, counts=True).
Floating cutting planes give eigenvector cuts v; each cut v^T M v >= 0 is valid for every v, so we rebuild it in
exact rational arithmetic from the integer configuration counts, then find an exact nonnegative dual basis.
Usage: python3 certify_spec.py N [rounds]
"""
import sys, time, json, os
from fractions import Fraction
from math import comb
from collections import defaultdict
import numpy as np
import flint
from scipy.optimize import linprog
import order9_sdp as o9
import kernel_blocks as kb
import spectral_blocks as sb
import sdp_core as core
from certify_twist import exact_affine


def cos_exact(N, which):
    n, k = 2 * N * N + 1, 2 * N
    rt = int(round((8 * N - 7) ** 0.5)); assert rt * rt == 8 * N - 7
    th = (-1 + rt) // 2 if which == 'r' else (-1 - rt) // 2
    return Fraction(th, k), Fraction(-1 - th, n - k - 1)


def main(N, rounds=300, M=8):
    t0 = time.time()
    types8, allkeys8, idx8, aff, F, q6, n = exact_affine(N, M)
    types, allkeys, sblocks = o9.build_blocks(M, verbose=False)
    _, _, kblocks = kb.build_kernel_blocks(N, M, types=types, smin=1, ext=True, counts=True, verbose=False)
    pos = {key: i for i, key in enumerate(allkeys)}
    nT = len(allkeys)
    order = np.array([key[0] for key in allkeys])
    Yex = [None] * nT
    for j, key in enumerate(allkeys8):
        Yex[pos[key]] = aff[j]
    Y = np.array([[float(Yex[i][0])] + [float(x) for x in Yex[i][1]] for i in range(nT)])
    ops = core.make_ops(sblocks, n, order, nT, None, 'std')
    spec = {}
    for which in 'rs':
        u1, u2 = cos_exact(N, which)
        conv = {key: (fl, a, b, T, V[:, 0], V[:, 1], V[:, 2]) for key, (fl, a, b, T, V) in kblocks.items()}
        o = core.make_ops(conv, n, order, nT, None, ('spec', float(u1), float(u2)))
        ops += [(('spec' + which,) + key[1:], d, S) for key, d, S in o]
        spec[which] = (u1, u2)
    print(f'N = {N}: {len(ops)} block operators ({time.time() - t0:.0f}s)', flush=True)
    Yu, lo, span = core.box_rescale(Y)
    jq = pos[q6]
    record = []
    res = core.cutting_plane(Yu, jq, n, ops, rounds=rounds, senses=('min',), record=record, verbose=True, log_every=10)
    print(f'floating bound: {res["min"][:2]}, {len(record)} cuts ({time.time() - t0:.0f}s)', flush=True)
    # exact cut functionals in the 9 parameters
    exact_cuts, meta = [], []
    for sense, key, v in record:
        kind, t, s, skey = key
        if kind == 'std':
            fl, a, b, T, c = sblocks[(t, s, skey)]
            wnum = [int(x) for x in c]; wden = 1
        else:
            fl, a, b, T, V = kblocks[(t, s, skey)]
            u1, u2 = spec[kind[-1]]
            q = u1.denominator * u2.denominator
            wnum = [int(V[e, 0]) * q + int(u1 * q) * int(V[e, 1]) + int(u2 * q) * int(V[e, 2]) for e in range(len(T))]
            wden = q
        vf = [Fraction(float(x)) for x in v]
        D = max(x.denominator for x in vf)
        vi = [int(x * D) for x in vf]
        acc = defaultdict(int)
        for e in range(len(T)):
            acc[int(T[e])] += vi[a[e]] * vi[b[e]] * wnum[e]
        c0 = Fraction(0); co = [Fraction(0)] * F
        base = comb(n, t + 2 * s) * D * D * wden
        for j, val in acc.items():
            if val == 0:
                continue
            g = Fraction(val * comb(n, allkeys[j][0]), base)
            c0 += g * Yex[j][0]
            for i in range(F):
                co[i] += g * Yex[j][1][i]
        exact_cuts.append((c0, co)); meta.append((key, vf))
    print(f'exact cut functionals built ({time.time() - t0:.0f}s)', flush=True)
    G = [(Yex[j][0], Yex[j][1]) for j in range(nT)] + exact_cuts
    q0, qc = Yex[jq][0] * comb(n, 6), [x * comb(n, 6) for x in Yex[jq][1]]
    Gc = np.array([[float(x) for x in co] for _, co in G]); G0 = np.array([float(c) for c, _ in G])
    Gcu = Gc * span; G0u = G0 + Gc @ lo
    nr = np.abs(Gcu).max(1) + np.abs(G0u); live = nr > 0; nr[~live] = 1
    qcu = np.array([float(x) for x in qc]) * span; q0u = float(q0) + np.array([float(x) for x in qc]) @ lo
    r = linprog(qcu, A_ub=-(Gcu[live] / nr[live, None]), b_ub=G0u[live] / nr[live], bounds=[(-0.5, 1.5)] * F,
                method='highs')
    duals = np.zeros(len(G)); duals[live] = -r.ineqlin.marginals / nr[live]
    print(f'floating LP on exact cuts: n3 >= {r.fun + q0u:.4f}', flush=True)
    u = r.x
    slack = (Gcu @ u + G0u) / nr
    ordr = sorted(range(len(G)), key=lambda j: (-duals[j], slack[j]))
    tight = [j for j in ordr if live[j] and (duals[j] > 1e-9 * duals.max() or slack[j] < 1e-7)]

    def exact_try(J):
        A = flint.fmpq_mat(F, F); bvec = flint.fmpq_mat(F, 1)
        for i in range(F):
            for c, j in enumerate(J):
                x = G[j][1][i]; A[i, c] = flint.fmpq(x.numerator, x.denominator)
            bvec[i, 0] = flint.fmpq(qc[i].numerator, qc[i].denominator)
        if A.rank() < F:
            return None
        lam = A.solve(bvec)
        return [Fraction(int(lam[c, 0].p), int(lam[c, 0].q)) for c in range(F)]
    J = []
    for j in tight:
        cand = J + [j]
        M_ = np.array([[float(x) for x in G[jj][1]] for jj in cand])
        if np.linalg.matrix_rank(M_ * span, tol=1e-12) == len(cand):
            J = cand
        if len(J) == F:
            break
    best = None
    if len(J) == F:
        lam = exact_try(J); tries = 0
        while lam is not None and min(lam) < 0 and tries < 300:
            neg = min(range(F), key=lambda c: lam[c]); swapped = False
            for j in tight:
                if j in J:
                    continue
                J2 = J[:neg] + [j] + J[neg + 1:]
                lam2 = exact_try(J2)
                if lam2 is not None and sum(1 for x in lam2 if x < 0) < sum(1 for x in lam if x < 0):
                    J, lam, swapped = J2, lam2, True; break
            tries += 1
            if not swapped:
                break
        if lam is not None and min(lam) >= 0:
            best = lam
    if best is None:
        print('no nonnegative exact basis found'); return None
    L = q0 - sum(l * G[j][0] for l, j in zip(best, J))
    ok = all(qc[i] == sum(l * G[j][1][i] for l, j in zip(best, J)) for i in range(F))
    kinds = []
    for j in J:
        kinds.append('density' if j < nT else meta[j - nT][0][0])
    print(f'CERTIFIED: n3 >= {float(L):.6f} for every srg({n},{2 * N},1,2)  [identity exact: {ok}; multipliers >= 0; '
          f'basis: {kinds}]', flush=True)
    cert = {'N': N, 'M': M, 'n': n, 'bound': [str(L.numerator), str(L.denominator)], 'terms': []}
    for l, j in zip(best, J):
        if j < nT:
            cert['terms'].append({'kind': 'density', 'type': [allkeys[j][0], [list(e) for e in allkeys[j][1]]],
                                  'lambda': [str(l.numerator), str(l.denominator)]})
        else:
            key, vf = meta[j - nT]
            kind, t, s, skey = key
            fl = (sblocks if kind == 'std' else kblocks)[(t, s, skey)][0]
            cert['terms'].append({'kind': kind, 't': t, 's': s, 'root': repr(skey),
                                  'vector': [[repr(fl[a]), str(x.numerator), str(x.denominator)]
                                             for a, x in enumerate(vf) if x != 0],
                                  'lambda': [str(l.numerator), str(l.denominator)]})
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'code99',
                       f'spectral_certificate_{N}_{M}.json')
    json.dump(cert, open(out, 'w'))
    print('certificate written to', os.path.normpath(out), flush=True)
    return L


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 300)
