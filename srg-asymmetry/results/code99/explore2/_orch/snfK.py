import sys, numpy as np, flint
cfgs = [list(map(int, l.split()))[-36:] for l in open(sys.argv[1]) if l.strip()][:int(sys.argv[2])]
def adjH(mu, nu, phi):
    A = np.zeros((39,39), int)
    def e(a,b): A[a,b]=A[b,a]=1
    e(0,1); e(0,2); e(1,2)
    for P in range(12):
        e(0,3+P); e(3+P,3+(P^1)); e(1,15+P); e(2,27+P); e(3+P,15+P); e(3+P,27+P)
        e(15+P,15+mu[P]); e(27+P,27+nu[P]); e(15+P,27+phi[P])
    return A
def snf_diag(M):
    # Smith invariants via determinantal divisors is too slow; use flint fmpz_mat hnf + iterative approach
    F = flint.fmpz_mat(M.tolist())
    try:
        S = F.snf()
        return [int(S[i,i]) for i in range(min(S.nrows(), S.ncols()))]
    except AttributeError:
        return None
from collections import Counter
for cfg in cfgs:
    mu, nu, phi = cfg[:12], cfg[12:24], cfg[24:]
    A = adjH(mu, nu, phi); J = np.ones((39,39), int)
    K = 27*np.eye(39, dtype=int) - 9*A + J
    d = snf_diag(K)
    if d is None: print("no snf in flint"); break
    nz = [x for x in d if x != 0]
    print(len(nz), Counter(nz).most_common(8))
