import random, numpy as np
from collections import Counter
from flint import fmpz_mat
rng=random.Random(5)
def rand_match():
    p=list(range(12)); rng.shuffle(p); m=[0]*12
    for i in range(0,12,2): m[p[i]]=p[i+1]; m[p[i+1]]=p[i]
    return m
def H(mu,nu,phi):
    n=39; A=np.zeros((n,n),dtype=np.int64)
    def e(a,b): A[a,b]=A[b,a]=1
    e(0,1);e(0,2);e(1,2)
    for P in range(12):
        e(0,3+P);e(3+P,3+(P^1));e(1,15+P);e(2,27+P);e(3+P,15+P);e(3+P,27+P)
        e(15+P,15+mu[P]);e(27+P,27+nu[P]);e(15+P,27+phi[P])
    return A
def vp(n,p):
    k=0
    while n%p==0: n//=p;k+=1
    return k
def pval(M,p):
    S=fmpz_mat(M.tolist()).snf(); n=S.nrows()
    return tuple(sorted(Counter(vp(int(S[i,i]),p) if int(S[i,i]) else 99 for i in range(n)).items()))
I=np.eye(39,dtype=np.int64)
res={}
for t in range(300):
    mu,nu=rand_match(),rand_match(); phi=list(range(12)); rng.shuffle(phi)
    A=H(mu,nu,phi)
    for lab,M in (('A',A),('A-3I',A-3*I),('A+4I',A+4*I)):
        for p in (2,3,7,11):
            res.setdefault((lab,p),Counter())[pval(M,p)]+=1
for k,v in sorted(res.items()): print(k,v.most_common(4))
# rank statistic: also E (24x24) of pair gram at p=2,3,11
