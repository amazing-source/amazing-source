import sys; sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts'); sys.path.insert(0,'.')
import numpy as np, itertools
import code99_twisted147 as T
from flint import fmpz_mat
# build Cayley graph
els=[T.E1]; idx={T.E1:0}; q=[T.E1]
while q:
    a=q.pop()
    for x in T.X:
        b=T.mul(a,x)
        if b not in idx: idx[b]=len(els); els.append(b); q.append(b)
n=len(els); A=np.zeros((n,n),int)
for a in els:
    for x in T.X: A[idx[a],idx[T.mul(a,x)]]=1
A=np.maximum(A,A.T); print(n,A.sum(1).min(),A.sum(1).max())
def rk(B,c):
    m=len(B); return fmpz_mat(m,m,[int(B[i,j])+(c if i==j else 0) for i in range(m) for j in range(m)]).rank()
def rep(S,tag):
    S=sorted(S); B=A[np.ix_(S,S)]; h=len(S); ev=np.linalg.eigvalsh(B)
    return (tag,h,round(ev[-2],3),round(ev[0],3),'m3',h-rk(B,-3),'need',h-45,'m-4',h-rk(B,4),'need',h-55)
v=0; Nv=list(np.nonzero(A[v])[0])
lines=[];seen=set()
for a in Nv:
    if a in seen: continue
    b=[z for z in Nv if A[a,z]][0]; seen|={a,b}; lines.append((a,b))
def cl(cs):
    S={v}|set(Nv)
    for c in cs: S|=set(np.nonzero(A[c])[0])
    return S
print(rep(cl(lines[0]),'pair'))
for k in (3,):
    for j in range(1,3):
        pass
print(rep(cl(list(lines[0])+[lines[1][0]]),'3star'))
print(rep(cl(list(lines[0])+list(lines[1])),'2lines'))
print(rep(cl([c for l in lines[:3] for c in l]),'3lines'))
# all 3-star at v: counts
res=[]
for L in range(7):
    for y in range(7):
        if y==L: continue
        for yy in lines[y]:
            S=sorted(cl(list(lines[L])+[yy])); B=A[np.ix_(S,S)]; ev=np.linalg.eigvalsh(B); res.append((round(ev[-2],3),len(S)-rk(B,-3)))
from collections import Counter; print(Counter(res))
