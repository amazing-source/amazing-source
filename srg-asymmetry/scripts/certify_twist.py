"""Exact lower bound for n3 (total transport twist) in srg(2N^2+1, 2N, 1, 2) from the order-M flag SDP.

1. Exact affine parametrisation of all induced densities y_T (orders <= M) by the free parameters (flint rref).
2. Floating cutting planes (as in flag_cuts.py) give cut vectors v for PSD blocks M_sigma.
3. Each v is rounded to an integer vector; v^T M_sigma(p) v >= 0 is a valid inequality for every real graph,
   whatever v is.  Its coefficients are recomputed exactly from integer flag counts.
4. The LP  min n3(p)  s.t.  y_T(p) >= 0, v^T M v >= 0  is solved in floating point; the active constraints are
   then solved exactly for nonnegative multipliers lambda with  n3(p) - L = sum lambda_j g_j(p)  identically.
   This certifies n3 >= L for every srg(2N^2+1, 2N, 1, 2).
Usage: python3 certify_twist.py N M
"""
import sys, itertools, time
from math import comb
from fractions import Fraction
from collections import defaultdict
import numpy as np
from scipy.optimize import linprog
import flint
import igraph as ig
import local_counting as lc
import flag_sdp as fs


def exact_affine(N, M):
    types, allkeys, idx, R, rank, pivots, free, consistent, q6, pr, n, k = lc.solve(N, M)
    nv = len(allkeys); F = len(free)
    fpos = {j: t for t, j in enumerate(free)}
    aff = {}                                      # var index -> (const, [coef_i]) exact
    for r, p in enumerate(pivots):
        if p == nv:
            continue
        coef = [Fraction(0)] * F
        for j in free:
            v = R[r, j]
            if v != 0:
                coef[fpos[j]] = -Fraction(int(v.p), int(v.q))
        v = R[r, nv]
        aff[p] = (Fraction(int(v.p), int(v.q)), coef)
    for j in free:
        coef = [Fraction(0)] * F; coef[fpos[j]] = Fraction(1)
        aff[j] = (Fraction(0), coef)
    return types, allkeys, idx, aff, F, q6, n


def exact_cut_values(types, M, block_key, vint_list):
    """For one block (sigma, s) and integer vectors (indexed by flag keys), return per cut: dict T -> Q(T)."""
    skey, s = block_key
    t = skey[0]
    out = [defaultdict(int) for _ in vint_list]
    for w in range(0, s + 1):
        m = t + 2 * s - w
        if m > M or m < t + s:
            continue
        for keyT, (adj, _) in types[m].items():
            V = range(m)
            for S in itertools.combinations(V, t):
                sub = [sum(1 << b for b, x in enumerate(S) if (adj[u] >> x) & 1) for u in S]
                sk2, g = lc.canon(sub, t)
                if sk2 != skey:
                    continue
                radj = types[t][skey][0]
                rg = ig.Graph(n=t, edges=[(a, b) for a in range(t) for b in range(a + 1, t) if (radj[a] >> b) & 1])
                for iso in rg.get_isomorphisms_vf2(g):
                    inv = [0] * t
                    for x in range(t):
                        inv[iso[x]] = x
                    theta = tuple(S[inv[i]] for i in range(t))
                    rest = [x for x in V if x not in theta]
                    for U in itertools.combinations(rest, s):
                        others = [x for x in rest if x not in U]
                        for W in itertools.combinations(U, w):
                            Up = tuple(sorted(others + list(W)))
                            fa = fs.flag_key(adj, theta, U); fb = fs.flag_key(adj, theta, Up)
                            for c, vint in enumerate(vint_list):
                                out[c][keyT] += vint.get(fa, 0) * vint.get(fb, 0)
    return out


def main(N, M, D=10 ** 6):
    t0 = time.time()
    types, allkeys, idx, aff, F, q6, n = exact_affine(N, M)
    nv = len(allkeys)
    const = np.array([float(aff[j][0]) for j in range(nv)])
    lin = np.array([[float(x) for x in aff[j][1]] for j in range(nv)])
    blocks = fs.blocks_affine(types, M, idx, const, lin, n)
    flags = dict(fs.FLAGS)
    # floating cutting planes in original parameters (scaled per block)
    jq = idx[q6]
    obj = lin[jq] * comb(n, 6); obj0 = const[jq] * comb(n, 6)
    # rescale variables for conditioning
    lo = np.zeros(F); hi = np.zeros(F)
    for i in range(F):
        c = np.zeros(F); c[i] = 1
        lo[i] = linprog(c, A_ub=-lin, b_ub=const, bounds=[(None, None)] * F, method='highs').fun
        hi[i] = -linprog(-c, A_ub=-lin, b_ub=const, bounds=[(None, None)] * F, method='highs').fun
    span = np.where(hi - lo > 0, hi - lo, 1.0)
    blist = []
    for key, (C0, CL) in blocks.items():
        C0u = C0 + np.tensordot(lo, CL, axes=1); CLu = CL * span[:, None, None]
        sc = max(np.abs(C0u).max(), np.abs(CLu).max(), 1e-300)
        blist.append((key, (C0u + C0u.T) / (2 * sc), (CLu + CLu.transpose(0, 2, 1)) / (2 * sc)))
    linu = lin * span; constu = const + lin @ lo
    rs = np.abs(linu).max(1) + np.abs(constu); rs[rs == 0] = 1
    A0 = -(linu / rs[:, None]); b0 = constu / rs
    cuts = []                                          # (block key, float vector in flag order)
    cA, cb = [], []
    for rnd in range(500):
        A = np.vstack([A0] + cA) if cA else A0
        b = np.concatenate([b0, np.array(cb)]) if cb else b0
        r = linprog(obj * span, A_ub=A, b_ub=b, bounds=[(-0.5, 1.5)] * F, method='highs')
        u = r.x; added = 0
        for key, C0u, CLu in blist:
            w, V = np.linalg.eigh(C0u + np.tensordot(u, CLu, axes=1))
            for e in range(len(w)):
                if w[e] >= -1e-10:
                    break
                v = V[:, e]
                g = np.array([v @ CLu[i] @ v for i in range(F)])
                cA.append(-g[None, :]); cb.append(v @ C0u @ v); cuts.append((key, v)); added += 1
        if added == 0:
            break
    fval = obj0 + obj @ (lo + span * u)
    print(f'floating bound n3 >= {fval:.4f} with {len(cuts)} cuts ({time.time() - t0:.0f}s)', flush=True)
    # exact cut functions
    byblock = defaultdict(list)
    for key, v in cuts:
        vint = {flags[key][a]: Fraction(float(v[a])) for a in range(len(v)) if v[a] != 0.0}
        byblock[key].append(vint)
    exact_cuts = []                                     # (const, coef) exact affine functions >= 0
    cut_meta = []                                       # (block key, exact vector) per exact cut
    for key, vints in byblock.items():
        vals = exact_cut_values(types, M, key, vints)
        for vint in vints:
            cut_meta.append((key, vint))
        for Q in vals:
            c0 = Fraction(0); co = [Fraction(0)] * F
            for keyT, q in Q.items():
                if q == 0:
                    continue
                j = idx[keyT]; zf = comb(n, keyT[0]) * q
                c0 += zf * aff[j][0]
                for i in range(F):
                    co[i] += zf * aff[j][1][i]
            exact_cuts.append((c0, co))
    print(f'exact cut functions built ({time.time() - t0:.0f}s)', flush=True)
    # all constraints g(p) >= 0: densities and cuts (exact)
    G = [(aff[j][0], aff[j][1]) for j in range(nv)] + exact_cuts
    q0, qc = aff[jq][0] * comb(n, 6), [x * comb(n, 6) for x in aff[jq][1]]
    # floating LP on the exact data, in rescaled coordinates p = lo + span*u, to find the active set
    Gc = np.array([[float(x) for x in co] for _, co in G]); G0 = np.array([float(c) for c, _ in G])
    Gcu = Gc * span; G0u = G0 + Gc @ lo
    nr = np.abs(Gcu).max(1) + np.abs(G0u); nr[nr == 0] = 1
    qcu = np.array([float(x) for x in qc]) * span; q0u = float(q0) + np.array([float(x) for x in qc]) @ lo
    r = linprog(qcu, A_ub=-(Gcu / nr[:, None]), b_ub=G0u / nr, bounds=[(-0.5, 1.5)] * F, method='highs')
    duals = -r.ineqlin.marginals / nr                    # multipliers for the unnormalised rows
    print(f'floating LP on exact cuts: n3 >= {r.fun + q0u:.4f}', flush=True)
    # exact dual from a basis: 9 constraints, tight at the floating optimum, with independent gradients.
    # Any lambda >= 0 with sum_j lambda_j grad g_j = grad n3 gives n3(p) = L + sum_j lambda_j g_j(p) >= L.
    u = r.x
    slack = (Gcu @ u + G0u) / nr
    order = sorted(range(len(G)), key=lambda j: (-duals[j], slack[j]))
    tight = [j for j in order if duals[j] > 1e-9 * duals.max() or slack[j] < 1e-7]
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
    # greedy independent basis from the tight list, then local swaps to remove negative multipliers
    J = []
    for j in tight:
        cand = J + [j]
        M_ = np.array([[float(x) for x in G[jj][1]] for jj in cand])
        if np.linalg.matrix_rank(M_ * span, tol=1e-12) == len(cand):
            J = cand
        if len(J) == F:
            break
    print(f'basis candidates: {len(tight)} tight constraints, basis size {len(J)}', flush=True)
    best = None
    if len(J) == F:
        lam = exact_try(J)
        tries = 0
        while lam is not None and min(lam) < 0 and tries < 200:
            neg = min(range(F), key=lambda c: lam[c])
            swapped = False
            for j in tight:
                if j in J:
                    continue
                J2 = J[:neg] + [j] + J[neg + 1:]
                lam2 = exact_try(J2)
                if lam2 is not None and sum(1 for x in lam2 if x < 0) < sum(1 for x in lam if x < 0):
                    J, lam, swapped = J2, lam2, True
                    break
            tries += 1
            if not swapped:
                break
        if lam is not None and min(lam) >= 0:
            best = lam
    if best is None:
        print('no nonnegative exact basis found'); return None
    L = q0 - sum(l * G[j][0] for l, j in zip(best, J))
    ok = all(qc[i] == sum(l * G[j][1][i] for l, j in zip(best, J)) for i in range(F))
    kinds = ['density' if j < nv else 'PSD cut' for j in J]
    print(f'CERTIFIED: n3 >= {float(L):.6f} for every srg({n},{2*N},1,2)  [exact rational bound; identity exact: {ok}; '
          f'multipliers >= 0; basis: {kinds.count("density")} density constraints, {kinds.count("PSD cut")} PSD cuts]',
          flush=True)
    import json, os
    cert = {'N': N, 'M': M, 'n': n, 'bound': [str(L.numerator), str(L.denominator)], 'terms': []}
    for l, j in zip(best, J):
        if j < nv:
            cert['terms'].append({'kind': 'density', 'type': [allkeys[j][0], [list(e) for e in allkeys[j][1]]],
                                  'lambda': [str(l.numerator), str(l.denominator)]})
        else:
            key, vint = cut_meta[j - nv]
            (skey, s) = key
            cert['terms'].append({'kind': 'psd_cut', 'sigma': [skey[0], [list(e) for e in skey[1]]], 's': s,
                                  'vector': [[repr(f), str(x.numerator), str(x.denominator)] for f, x in vint.items()],
                                  'lambda': [str(l.numerator), str(l.denominator)]})
            print(f'  PSD cut in the certificate: root graph on {skey[0]} vertices with edges {list(skey[1])}, '
                  f's = {s}, multiplier {float(l):.3e}', flush=True)
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'code99', f'twist_certificate_{N}_{M}.json')
    json.dump(cert, open(out, 'w'))
    print('certificate written to', os.path.normpath(out), flush=True)
    return L


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
