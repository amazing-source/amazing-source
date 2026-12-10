# Real (archimedean) norm filter on outer-vertex options of a line pair.
# K_s = 27I - 9A + J = 63 P_s (PSD, rank 44): norm 28, adjacent -8, non-adjacent 1.
# K_r = 44I + 11A - 2J = 77 P_r (PSD, rank 54): norm 42, adjacent 9, non-adjacent -2.
# For outer u with option (e in X_x, e' in X_x'), its row b_u against H = N[v] u X_x u X_x' is fixed;
# projection norm p_u = b_u^T K_HH^+ b_u must be <= diagonal (28 resp. 42).
import numpy as np, sys, itertools
cfgs = [list(map(int, l.split()))[-36:] for l in open(sys.argv[1]) if l.strip()][:int(sys.argv[2])]
# H indices: v=0, x=1, x'=2, P: 3..14, (x;P): 15..26, (x';P): 27..38
def adjH(mu, nu, phi):
    A = np.zeros((39,39), int)
    def e(a,b): A[a,b]=A[b,a]=1
    e(0,1); e(0,2); e(1,2)
    for P in range(12):
        e(0,3+P); e(3+P,3+(P^1)); e(1,15+P); e(2,27+P); e(3+P,15+P); e(3+P,27+P)
        e(15+P,15+mu[P]); e(27+P,27+nu[P]); e(15+P,27+phi[P])
    return A
labels = [(P,Q) for P in range(12) for Q in range(P+1,12) if P//2 != Q//2]
for cfg in cfgs:
    mu, nu, phi = cfg[:12], cfg[12:24], cfg[24:]
    A = adjH(mu, nu, phi); J = np.ones((39,39))
    out = []
    for name, (d, adjv, nonv) in {"s": (28, -8, 1), "r": (42, 9, -2)}.items():
        K = d*np.eye(39) + (adjv-nonv)*A + nonv*(J-np.eye(39))   # diag d, adj adjv, non-adj nonv
        ev = np.linalg.eigvalsh(K); rk = int(np.sum(ev > 1e-8)); Kp = np.linalg.pinv(K, rcond=1e-10)
        tot = ok = 0; okl = []
        eX = [(a,b) for a in range(12) for b in range(a+1,12) if mu[a] != b]
        fX = [(a,b) for a in range(12) for b in range(a+1,12) if nu[a] != b]
        for (P,Q) in labels:
            c = 0
            for (a,b) in eX:
                for (c1,d1) in fX:
                    bu = np.full(39, float(nonv)); 
                    for i in (3+P, 3+Q, 15+a, 15+b, 27+c1, 27+d1): bu[i] = adjv
                    p = bu @ Kp @ bu; tot += 1
                    if p <= d + 1e-7: ok += 1; c += 1
            okl.append(c)
        out.append(f"{name}: rank {rk}, min eig {ev[0]:.2e}, options with p<=diag: {ok}/{tot} ({ok/tot:.3%}), per label min/med/max {min(okl)}/{int(np.median(okl))}/{max(okl)}")
    print(" | ".join(out)); sys.stdout.flush()
