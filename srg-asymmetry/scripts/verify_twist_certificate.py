"""Check a twist certificate exactly (no floating point, no optimisation).

The certificate (results/code99/twist_certificate_N_M.json) lists nonnegative rationals lambda_j and terms g_j:
  - density terms g_j = y_T (induced density of a graph type T, >= 0 in every graph);
  - PSD cuts g_j = v^T M_sigma v for an explicit rational vector v (>= 0 in every graph, M_sigma being a
    sum of rank-one matrices).
All g_j and n3 are affine functions of the free parameters of the order-M local-counting solution.  The
certificate is valid iff  n3 - L = sum_j lambda_j g_j  identically; then n3 >= L in every srg(2N^2+1,2N,1,2).
Usage: python3 verify_twist_certificate.py results/code99/twist_certificate_7_8.json
"""
import sys, json, ast
from math import comb
from fractions import Fraction
import certify_twist as ct


def main(path):
    cert = json.load(open(path))
    N, M, n = cert['N'], cert['M'], cert['n']
    L = Fraction(int(cert['bound'][0]), int(cert['bound'][1]))
    types, allkeys, idx, aff, F, q6, n_ = ct.exact_affine(N, M)
    assert n_ == n
    jq = idx[q6]
    lhs_c = aff[jq][0] * comb(n, 6) - L
    lhs = [x * comb(n, 6) for x in aff[jq][1]]
    rhs_c = Fraction(0); rhs = [Fraction(0)] * F
    for term in cert['terms']:
        lam = Fraction(int(term['lambda'][0]), int(term['lambda'][1]))
        assert lam >= 0, 'negative multiplier'
        if term['kind'] == 'density':
            key = (term['type'][0], tuple(tuple(e) for e in term['type'][1]))
            c0, co = aff[idx[key]]
        else:
            skey = (term['sigma'][0], tuple(tuple(e) for e in term['sigma'][1]))
            vint = {ast.literal_eval(f): Fraction(int(a), int(b)) for f, a, b in term['vector']}
            Q = ct.exact_cut_values(types, M, (skey, term['s']), [vint])[0]
            c0 = Fraction(0); co = [Fraction(0)] * F
            for keyT, q in Q.items():
                zf = comb(n, keyT[0]) * q
                c0 += zf * aff[idx[keyT]][0]
                for i in range(F):
                    co[i] += zf * aff[idx[keyT]][1][i]
        rhs_c += lam * c0
        for i in range(F):
            rhs[i] += lam * co[i]
    ok = (lhs_c == rhs_c) and all(a == b for a, b in zip(lhs, rhs))
    print(f'certificate {path}: N = {N}, order {M}, {len(cert["terms"])} terms; identity holds exactly: {ok}')
    if ok:
        print(f'  => n3 >= {L} = {float(L):.6f} in every srg({n},{2 * N},1,2); since n3 is an integer, n3 >= {-(-L.numerator // L.denominator)}')
    return ok


if __name__ == '__main__':
    main(sys.argv[1])
