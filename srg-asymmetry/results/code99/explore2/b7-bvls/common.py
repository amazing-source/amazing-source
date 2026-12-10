import sys, numpy as np
REPO='/home/user/amazing-source/srg-asymmetry'
sys.path.insert(0, REPO+'/scripts')
from three_seven_243 import bvls
p=3
def rank_mod(M,p=3):
    M=np.array(M,dtype=np.int64)%p; rows,cols=M.shape; rk=0
    for c in range(cols):
        nz=np.nonzero(M[rk:,c])[0]
        if len(nz)==0: continue
        pv=rk+nz[0]; M[[rk,pv]]=M[[pv,rk]]; M[rk]=M[rk]*pow(int(M[rk,c]),-1,p)%p
        for i in np.nonzero(M[:,c])[0]:
            if i!=rk: M[i]=(M[i]-M[i,c]*M[rk])%p
        rk+=1
        if rk==rows: break
    return rk
def solve_mod(G,B,p=3):
    """return X with G X = B mod p (any solution) or None"""
    G=np.array(G)%p;B=np.array(B)%p
    n=G.shape[0];k=B.shape[1]
    M=np.hstack([G,B])%p;rk=0;piv=[]
    for c in range(n):
        nz=np.nonzero(M[rk:,c])[0]
        if len(nz)==0: continue
        pv=rk+nz[0]; M[[rk,pv]]=M[[pv,rk]]; M[rk]=M[rk]*pow(int(M[rk,c]),-1,p)%p
        for i in np.nonzero(M[:,c])[0]:
            if i!=rk: M[i]=(M[i]-M[i,c]*M[rk])%p
        piv.append(c); rk+=1
        if rk==n: break
    if M[rk:,n:].any(): return None
    X=np.zeros((n,k),dtype=np.int64)
    for i,c in enumerate(piv): X[c]=M[i,n:]
    return X
def nullspace_mod(M,p=3):
    M=np.array(M,dtype=np.int64)%p; rows,cols=M.shape; piv=[]; rk=0
    for c in range(cols):
        nz=np.nonzero(M[rk:,c])[0]
        if len(nz)==0: continue
        pv=rk+nz[0]; M[[rk,pv]]=M[[pv,rk]]; M[rk]=M[rk]*pow(int(M[rk,c]),-1,p)%p
        for i in np.nonzero(M[:,c])[0]:
            if i!=rk: M[i]=(M[i]-M[i,c]*M[rk])%p
        piv.append(c); rk+=1
        if rk==rows: break
    free=[c for c in range(cols) if c not in piv]; out=np.zeros((len(free),cols),dtype=np.int64)
    for t,fc in enumerate(free):
        out[t,fc]=1
        for i,c in enumerate(piv): out[t,c]=(-M[i,fc])%p
    return out
