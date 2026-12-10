# Test of the local-determinant prediction on BvLS (p=3 plays the role of 7): predicted vs directly computed det L_r(v), det L_s(v)
import sys, numpy as np, sympy as sp
sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts')
from three_seven_243 import bvls
from flint import fmpz_mat
from collections import Counter
def fac(n):
    out={};p=2
    while n>1 and p*p<=n:
        while n%p==0: out[p]=out.get(p,0)+1; n//=p
        p+=1
    if n>1: out[n]=out.get(n,0)+1
    return out
A=bvls().astype(np.int64); n=len(A); v=0
Nv=[u for u in range(n) if A[v,u]]; D2=[u for u in range(n) if u!=v and not A[v,u]]
idx={u:i for i,u in enumerate(D2)}; A2=A[np.ix_(D2,D2)]; k=22
M=np.zeros((len(D2),k),dtype=np.int64)
for j,P in enumerate(Nv):
    for u in D2:
        if A[P,u]: M[idx[u],j]=1
# B: matching on neighbours (same line)
B=np.zeros((k,k),dtype=np.int64)
for i,P in enumerate(Nv):
    for j,Q in enumerate(Nv):
        if A[P,Q]: B[i,j]=1
C=np.ones((k,k),dtype=np.int64)-B-np.eye(k,dtype=np.int64)
print('A2 M = M C ?',bool((A2@M==M@C).all()), ' B degrees',set(B.sum(1)))
def zkernel(Mat,K=10**6):
    r,c=Mat.shape
    big=np.hstack([K*Mat.T.astype(object),np.eye(c,dtype=object)])
    L=fmpz_mat(big.tolist()).lll()
    out=[]
    for i in range(L.nrows()):
        row=[int(L[i,j]) for j in range(L.ncols())]
        if all(x==0 for x in row[:r]): out.append(row[r:])
    return out
I=np.eye(len(D2),dtype=np.int64)
for lam in (4,-5):
    Kmat=np.vstack([M.T,A2-lam*I])
    Lb=zkernel(Kmat)
    Lm=fmpz_mat(Lb); d=int((Lm*Lm.transpose()).det())
    print('lambda',lam,'rank',len(Lb),'det L(v)=',d,fac(d),flush=True)
import math
print('--- LLL-reduced basis norms vs det^(1/rank)')
for lam in (4,-5):
    Lb=zkernel(np.vstack([M.T,A2-lam*I]))
    Lm=fmpz_mat(Lb).lll(); rows=[[int(Lm[i,j]) for j in range(Lm.ncols())] for i in range(Lm.nrows())]
    norms=sorted(sum(x*x for x in r) for r in rows)
    d=int((fmpz_mat(rows)*fmpz_mat(rows).transpose()).det())
    print('lambda',lam,'rank',len(rows),'min norms',norms[:6],'geo-mean norm %.3f'%math.exp(sum(math.log(x) for x in norms)/len(norms)),' det^(1/rank)= %.3f'%math.exp(math.log(d)/len(rows)))
