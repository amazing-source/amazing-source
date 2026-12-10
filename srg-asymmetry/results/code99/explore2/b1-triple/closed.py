import sys; sys.path.insert(0,'.')
from triple import *
import numpy as np
def Mmat(labels):
    # 34 x 14 incidence; columns: x,x',P0..P11 ; mate perm
    M=np.zeros((len(labels),14),dtype=np.int64)
    ci=lambda p: 0 if p==X else 1 if p==XP else 2+p
    for k,(a,b) in enumerate(labels): M[k,ci(a)]=1; M[k,ci(b)]=1
    Bm=np.zeros((14,14),dtype=np.int64); Bm[0,1]=Bm[1,0]=1
    for P in range(12): Bm[2+P,2+(P^1)]=1
    return M,Bm
for line in list(open('t20.txt'))[:5]:
    cfg=parse(line.partition('#')[0]); labels,A,Ql,T=build(cfg); G=gram(labels,A)
    M,Bm=Mmat(labels); n=34
    Z=(-2*(A+4*np.eye(n,dtype=np.int64)) -2*M@(3*np.eye(14,dtype=np.int64)+Bm)@M.T+4*np.ones((n,n),dtype=np.int64))%7
    print('Z==G',np.array_equal(Z,G))
    E=(A+4*np.eye(n,dtype=np.int64)+M@(3*np.eye(14,dtype=np.int64)+Bm)@M.T)
    print('rowsum E-without-J, classes:',sorted(set(E.sum(1)[:12])),sorted(set(E.sum(1)[12:24])),sorted(set(E.sum(1)[24:])), 'shared',E.sum(1)[cfg[3]],E.sum(1)[12+cfg[3]])
