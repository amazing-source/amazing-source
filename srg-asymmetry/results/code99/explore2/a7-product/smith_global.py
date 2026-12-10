import sys, numpy as np
sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts')
from three_seven_243 import bvls
from flint import fmpz_mat
from collections import Counter
def snf_inv(M):
    S=fmpz_mat(M.tolist()).snf(); n=min(S.nrows(),S.ncols())
    return [int(S[i,i]) for i in range(n)]
def fac(n):
    out={};p=2
    n=abs(n)
    while n>1 and p*p<=n:
        while n%p==0: out[p]=out.get(p,0)+1; n//=p
        p+=1
    if n>1: out[n]=out.get(n,0)+1
    return out
def vp(n,p):
    k=0
    while n%p==0: n//=p;k+=1
    return k
def report(name,A,r,s,primes):
    n=len(A); I=np.eye(n,dtype=np.int64)
    print('==',name,'n',n)
    for lab,M in (('A',A),('A-rI',A-r*I),('A-sI',A-s*I)):
        d=snf_inv(M); nz=[x for x in d if x]
        print(lab,'rank',len(nz),'| nonzero invariants (value:count) ',dict(Counter(nz)) if len(set(nz))<12 else '...')
        for p in primes:
            print('   p=%d valuation multiset'%p,dict(sorted(Counter(vp(x,p) for x in nz).items())))
    # Paley(9)
# Paley(9)=K3 box K3
P=np.zeros((9,9),dtype=np.int64)
for a in range(9):
    for b in range(9):
        if a!=b and (a//3==b//3 or a%3==b%3): P[a,b]=1
report('Paley9',P,1,-2,[2,3])
A=bvls()
report('BvLS',A.astype(np.int64),4,-5,[2,3,5,11])
