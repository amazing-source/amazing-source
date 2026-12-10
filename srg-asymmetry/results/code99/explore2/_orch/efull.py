import numpy as np, random
from collections import Counter
rng = random.Random(5)
def rand_match():
    p = list(range(12)); rng.shuffle(p); m = [0]*12
    for i in range(0,12,2): m[p[i]] = p[i+1]; m[p[i+1]] = p[i]
    return m
B = np.zeros((12,12)); 
for P in range(12): B[P,P^1] = 1
I = np.eye(12); J = np.ones((12,12))
u = np.ones(24); w = np.r_[np.ones(12), -np.ones(12)]
c = Counter(); mx = 0
for t in range(20000):
    mu, nu = rand_match(), rand_match(); phi = list(range(12)); rng.shuffle(phi)
    Mm = np.zeros((12,12)); Mn = np.zeros((12,12)); F = np.zeros((12,12))
    for P in range(12): Mm[P,mu[P]] = 1; Mn[P,nu[P]] = 1; F[P,phi[P]] = 1
    E = np.block([[Mm+B, F+3*I+B],[F.T+3*I+B, Mn+B]])
    Ef = E + 7*np.eye(24) + 2*np.outer(u,u) + np.outer(w,w)
    ev = np.linalg.eigvalsh(Ef)
    k = int(np.sum(ev > 7 + 1e-9)); c[k] += 1
print("number of eigenvalues > 7 of E_full|pair (allowed <= 14):", sorted(c.items()))
