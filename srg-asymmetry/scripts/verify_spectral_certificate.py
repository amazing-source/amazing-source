"""Independent exact check of results/code99/spectral_certificate_N_M.json.

Recomputes every term of the certificate from scratch, in exact rational arithmetic, without the block builders:
  * densities y_T as exact affine functions of the 9 free order-8 parameters (local_counting.solve);
  * each PSD cut v^T B v as a linear form in the induced counts, by direct enumeration of ordered root embeddings
    (all permutations, no isomorphism lists) and of pairs of extension sets, with the pair weight
    1 (standard block) or 1 / theta/k / (-1-theta)/(n-k-1) for u = w / u ~ w / u !~ w (spectral block),
    including root-vector rows;
and checks the identity  n3(p) - L = sum_i lambda_i g_i(p)  coefficient by coefficient, with lambda_i >= 0.
Since every g_i >= 0 on every srg(2N^2+1, 2N, 1, 2), this proves n3 >= L.
Usage: python3 verify_spectral_certificate.py [path.json]
"""
import sys, os, json, itertools, ast
from fractions import Fraction
from math import comb, isqrt
import local_counting as lc
from order9_sdp import canon_flag_raw


def frac(pair):
    return Fraction(int(pair[0]), int(pair[1]))


def main(path):
    C = json.load(open(path))
    N, M, n = C['N'], C['M'], C['n']
    k = 2 * N
    L = frac(C['bound'])
    types, allkeys, idx, R, rank, pivots, free, consistent, q6, pr, n_, k_ = lc.solve(N, M, verbose=False)
    assert consistent and n_ == n
    nv = len(allkeys); F = len(free); fpos = {j: i for i, j in enumerate(free)}
    aff = {}
    for r, p in enumerate(pivots):
        if p == nv:
            continue
        coef = [Fraction(0)] * F
        for j in free:
            v = R[r, j]
            if v != 0:
                coef[fpos[j]] = -Fraction(int(v.p), int(v.q))
        aff[p] = (Fraction(int(R[r, nv].p), int(R[r, nv].q)), coef)
    for j in free:
        coef = [Fraction(0)] * F; coef[fpos[j]] = Fraction(1); aff[j] = (Fraction(0), coef)
    rt = isqrt(8 * N - 7); assert rt * rt == 8 * N - 7
    cosines = {}
    for name, th in (('r', (-1 + rt) // 2), ('s', (-1 - rt) // 2)):
        cosines[name] = (Fraction(th, k), Fraction(-1 - th, n - k - 1))

    def cut_form(term):
        t, s = term['t'], term['s']
        skey = ast.literal_eval(term['root'])
        radj = types[t][skey][0]
        vec = {}
        for fr, a, b in term['vector']:
            vec[ast.literal_eval(fr)] = Fraction(int(a), int(b))
        if term['kind'] == 'std':
            wfun = lambda ce, ca, cn: Fraction(1)          # all-ones kernel on pairs of sets (U, W)
        else:
            u1, u2 = cosines[term['kind'][-1]]
            wfun = lambda ce, ca, cn: ce + u1 * ca + u2 * cn
        Q = {}
        for m in range(t, t + 2 * s + 1):
            for keyT, (adj, _) in types[m].items():
                tot = Fraction(0)
                for theta in itertools.permutations(range(m), t):
                    if any(((adj[theta[i]] >> theta[j]) & 1) != ((radj[i] >> j) & 1)
                           for i in range(t) for j in range(i + 1, t)):
                        continue
                    rest = [x for x in range(m) if x not in theta]

                    def flag(U):
                        masks = tuple(sum(1 << i for i, x in enumerate(theta) if (adj[u] >> x) & 1) for u in U)
                        inner = tuple((adj[U[p]] >> U[q]) & 1 for p in range(s) for q in range(p + 1, s))
                        return canon_flag_raw(masks, inner, s)

                    def pairw(Us, Ws):
                        ce = ca = cn = 0
                        for u in Us:
                            for w in Ws:
                                if u == w:
                                    ce += 1
                                elif (adj[u] >> w) & 1:
                                    ca += 1
                                else:
                                    cn += 1
                        return wfun(ce, ca, cn)
                    # flag-flag pairs (U, W): U u W = rest
                    if t + s <= m <= t + 2 * s:
                        for U in itertools.combinations(rest, s):
                            vu = vec.get(flag(U), 0)
                            if vu == 0:
                                continue
                            for W in itertools.combinations(rest, s):
                                if set(U) | set(W) != set(rest):
                                    continue
                                vw = vec.get(flag(W), 0)
                                if vw:
                                    tot += vu * vw * pairw(U, W)
                    # root rows (spectral blocks only)
                    if term['kind'] != 'std':
                        if m == t + s:
                            U = tuple(rest)
                            vu = vec.get(flag(U), 0)
                            if vu:
                                for i in range(t):
                                    vr = vec.get(('root', i), 0)
                                    if vr:
                                        tot += 2 * vr * vu * pairw((theta[i],), U)
                        if m == t:
                            for i in range(t):
                                for j in range(t):
                                    vi, vj = vec.get(('root', i), 0), vec.get(('root', j), 0)
                                    if vi and vj:
                                        tot += vi * vj * pairw((theta[i],), (theta[j],))
                if tot:
                    Q[keyT] = tot
        c0 = Fraction(0); co = [Fraction(0)] * F
        for keyT, q in Q.items():
            g = q * comb(n, keyT[0]) / comb(n, t + 2 * s)
            j = idx[keyT]
            c0 += g * aff[j][0]
            for i in range(F):
                co[i] += g * aff[j][1][i]
        return c0, co
    tot0 = Fraction(0); totc = [Fraction(0)] * F
    for term in C['terms']:
        lam = frac(term['lambda'])
        assert lam >= 0
        if term['kind'] == 'density':
            key = (term['type'][0], tuple(tuple(e) for e in term['type'][1]))
            c0, co = aff[idx[key]]
        else:
            c0, co = cut_form(term)
            print(f'  recomputed {term["kind"]} cut: root on {term["t"]} vertices, s = {term["s"]}', flush=True)
        tot0 += lam * c0
        for i in range(F):
            totc[i] += lam * co[i]
    jq = idx[q6]
    q0 = aff[jq][0] * comb(n, 6); qc = [x * comb(n, 6) for x in aff[jq][1]]
    ok_lin = all(qc[i] == totc[i] for i in range(F))
    ok_const = (q0 - L == tot0)
    print(f'identity n3(p) - L = sum lambda_i g_i(p): linear part {ok_lin}, constant {ok_const}')
    print(f'L = {L} = {float(L):.6f}; hence n3 >= {-((-L.numerator) // L.denominator)} in every srg({n},{k},1,2)'
          if ok_lin and ok_const else 'CERTIFICATE FAILED')


if __name__ == '__main__':
    p = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..',
                                                           'results', 'code99', 'spectral_certificate_7_8.json')
    main(p)
