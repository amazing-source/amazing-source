"""For every feasible SRG parameter set, which values of alpha (edges inside the common neighbourhood
of an edge) are compatible with the 4-vertex condition?
Constraints used (all necessary):
  * 0 <= alpha <= C(lam,2); the local graph has k*alpha/3 triangles, so 3 | k*alpha;
  * beta = mu*(C(lam,2) - alpha)/(k - lam - 1) must be an integer in [0, C(mu,2)]  (mean-value identity);
  * local spectral window: the k-1 nontrivial eigenvalues of each local graph lie in [s, r] (positive
    semidefiniteness of E_r, E_s restricted to a neighbourhood), have sum -lam and sum of squares
    k*lam - lam^2; hence 2k*alpha - lam^3 = sum theta^3 lies in [Cmin, Cmax] (computed exactly by
    KKT enumeration: values at the two bounds plus at most two interior levels);
  * the mu-set of a non-edge is a mu-subset of a local graph inducing beta edges:
    2*beta in [lam*mu^2/k + s*(mu - mu^2/k), lam*mu^2/k + r*(mu - mu^2/k)].
Classifies each parameter set: 'none' (no 4VC graph possible), 'PQ only' (alpha = C(lam,2)),
'K4-free only' (alpha = 0), 'PQ or K4-free', or 'intermediate allowed' (lists the alphas).
usage: fourvc_params.py NMAX
"""
import sys, math, itertools

def feasible(nmax):
    out = []
    for n in range(5, nmax + 1):
        for k in range(2, n - 2):
            for lam in range(0, k - 1):
                num = k * (k - lam - 1)
                if num % (n - k - 1): continue
                for mu in [num // (n - k - 1)]:
                    if mu < 1 or mu >= k: continue
                    D = (lam - mu) ** 2 + 4 * (k - mu)
                    sq = math.sqrt(D)
                    r = ((lam - mu) + sq) / 2; s = ((lam - mu) - sq) / 2
                    t = 2 * k + (n - 1) * (lam - mu)
                    f2 = (n - 1) - t / sq; g2 = (n - 1) + t / sq     # 2f, 2g
                    if abs(f2 - round(f2)) > 1e-9 or abs(g2 - round(g2)) > 1e-9: continue
                    f, g = round(f2) / 2, round(g2) / 2
                    if f != int(f) or g != int(g) or f <= 0 or g <= 0: continue
                    if (r + 1) * (k + r + 2 * r * s) > (k + r) * (s + 1) ** 2 + 1e-9: continue
                    if (s + 1) * (k + s + 2 * r * s) > (k + s) * (r + 1) ** 2 + 1e-9: continue
                    if n > f * (f + 3) / 2 or n > g * (g + 3) / 2: continue
                    out.append((n, k, lam, mu, r, s))
    return out

def cube_range(m, lo, hi, S, Q):
    best, worst = -1e18, 1e18
    def consider(val):
        nonlocal best, worst
        best = max(best, val); worst = min(worst, val)
    for a in range(m + 1):
        for b in range(m + 1 - a):
            rest = m - a - b
            s1 = S - a * hi - b * lo; q1 = Q - a * hi * hi - b * lo * lo
            if rest == 0:
                if abs(s1) < 1e-7 and abs(q1) < 1e-7: consider(a * hi ** 3 + b * lo ** 3)
                continue
            for c1 in range(1, rest + 1):
                c2 = rest - c1
                if c2 == 0:
                    u = s1 / c1
                    if abs(c1 * u * u - q1) < 1e-7 and lo - 1e-9 <= u <= hi + 1e-9: consider(a * hi ** 3 + b * lo ** 3 + c1 * u ** 3)
                    continue
                A = c1 + c1 * c1 / c2; B = -2 * s1 * c1 / c2; C = s1 * s1 / c2 - q1
                disc = B * B - 4 * A * C
                if disc < -1e-9: continue
                disc = max(disc, 0.0)
                for u in ((-B + math.sqrt(disc)) / (2 * A), (-B - math.sqrt(disc)) / (2 * A)):
                    v = (s1 - c1 * u) / c2
                    if lo - 1e-9 <= u <= hi + 1e-9 and lo - 1e-9 <= v <= hi + 1e-9:
                        consider(a * hi ** 3 + b * lo ** 3 + c1 * u ** 3 + c2 * v ** 3)
    return worst, best

def main():
    nmax = int(sys.argv[1]); rows = []
    for n, k, lam, mu, r, s in feasible(nmax):
        if k > 90: continue
        C2 = lam * (lam - 1) // 2
        cmin, cmax = cube_range(k - 1, s, r, -lam, k * lam - lam * lam)
        ok = []
        for alpha in range(C2 + 1):
            if (k * alpha) % 3: continue
            if (mu * (C2 - alpha)) % (k - lam - 1): continue
            beta = mu * (C2 - alpha) // (k - lam - 1)
            if beta < 0 or beta > mu * (mu - 1) // 2: continue
            c = 2 * k * alpha - lam ** 3
            if c < cmin - 1e-6 or c > cmax + 1e-6: continue
            lo_b = lam * mu * mu / k + s * (mu - mu * mu / k); hi_b = lam * mu * mu / k + r * (mu - mu * mu / k)
            if 2 * beta < lo_b - 1e-6 or 2 * beta > hi_b + 1e-6: continue
            ok.append(alpha)
        if not ok: cls = 'none'
        elif all(a == C2 for a in ok): cls = 'PQ only'
        elif all(a == 0 for a in ok): cls = 'K4-free only'
        elif all(a in (0, C2) for a in ok): cls = 'PQ or K4-free'
        else: cls = 'intermediate: ' + ','.join(map(str, [a for a in ok if a not in (0, C2)]))
        rows.append((n, k, lam, mu, cls, ok))
        print(f'({n},{k},{lam},{mu}) {cls}  allowed alpha {ok}', flush=True)

if __name__ == '__main__':
    main()
