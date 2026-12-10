import numpy as np, random, sys
rng = random.Random(1)
def rand_match():
    p = list(range(12)); rng.shuffle(p); m = [0]*12
    for i in range(0,12,2): m[p[i]] = p[i+1]; m[p[i+1]] = p[i]
    return m
def H(mu, nu, phi):
    # v=0, x=1, x'=2, P: 3..14, (x;P): 15..26, (x';P): 27..38
    n = 39; A = np.zeros((n,n), int)
    def e(a,b): A[a,b]=A[b,a]=1
    e(0,1); e(0,2); e(1,2)
    for P in range(12):
        e(0,3+P); e(3+P,3+(P^1)); e(1,15+P); e(2,27+P); e(3+P,15+P); e(3+P,27+P)
        e(15+P,15+mu[P]); e(27+P,27+nu[P]); e(15+P,27+phi[P])
    return A
cnt = 0; bad2 = 0; badmin = 0; l2s=[]; lmins=[]
for t in range(20000):
    mu, nu = rand_match(), rand_match(); phi = list(range(12)); rng.shuffle(phi)
    ev = np.linalg.eigvalsh(H(mu,nu,phi))
    l2s.append(ev[-2]); lmins.append(ev[0])
    if ev[-2] > 3 + 1e-9: bad2 += 1
    if ev[0] < -4 - 1e-9: badmin += 1
print("lambda2>3:", bad2, " lambdamin<-4:", badmin, " of 20000")
print("lambda2 range", min(l2s), max(l2s), " lmin range", min(lmins), max(lmins))
from collections import Counter
c = Counter()
for t in range(3000):
    mu, nu = rand_match(), rand_match(); phi = list(range(12)); rng.shuffle(phi)
    ev = np.linalg.eigvalsh(H(mu,nu,phi))
    c[(int(np.sum(abs(ev-3)<1e-7)), int(np.sum(abs(ev+4)<1e-7)), int(np.sum(ev>3+1e-7)))] += 1
print("(mult3, mult-4, #>3):", c.most_common(10))
