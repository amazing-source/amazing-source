import sys; sys.path.insert(0,'.'); sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts')
import numpy as np
from three_seven_243 import bvls
from flint import fmpz_mat
A=bvls().astype(int); n=len(A); print(n,A.sum(1)[:3])
def rk(B,c):
    m=len(B); return fmpz_mat(m,m,[int(B[i,j])+(c if i==j else 0) for i in range(m) for j in range(m)]).rank()
v=0; Nv=list(np.nonzero(A[v])[0])
# lines through v
x=Nv[0]; xp=[z for z in Nv if A[x,z]][0]; 
y=[z for z in Nv if not A[x,z] and z!=x][0]
def cl(*cs):
    S={v}|set(Nv)
    for c in cs: S|=set(np.nonzero(A[c])[0])
    return sorted(S)
for name,cs in [('pair',[x,xp]),('3star',[x,xp,y])]:
    S=cl(*cs); B=A[np.ix_(S,S)]; h=len(S); ev=np.linalg.eigvalsh(B)
    print(name,h,'l2',round(ev[-2],4),'lmin',round(ev[0],4),'mult4',h-rk(B,-4),'need',h-111,'mult-5',h-rk(B,5),'need',h-133)
# bigger: v + several lines
import random
rng=random.Random(1)
lines=[]; seen=set()
for a in Nv:
    if a in seen: continue
    b=[z for z in Nv if A[a,z]][0]; seen|={a,b}; lines.append((a,b))
for k in (3,4,5):
    S=cl(*[c for l in lines[:k] for c in l]); B=A[np.ix_(S,S)]; h=len(S); ev=np.linalg.eigvalsh(B)
    print(k,'lines h',h,'l2',round(ev[-2],4),'lmin',round(ev[0],4),'mult4',h-rk(B,-4),'need',h-111,'mult-5',h-rk(B,5),'need',h-133)
