import sys, numpy as np
sys.path.insert(0,'.')
from val_mat import *
import flint
from flint import fmpz_mat, fmpq_mat, fmpq
def Ks(H): 
    return fmpz_mat((27*np.eye(49,dtype=int)-9*H+np.ones((49,49),dtype=int)).tolist())
cnt=0
for l in sys.stdin:
    if not l.startswith('WIT'): continue
    cfg=triple.parse(l[3:]); H=full49(cfg); K=Ks(H)
    print("rank49",K.rank(), "rank39", fmpz_mat(K.tolist()).rank() if False else None)
    # exact schur: rows/cols of H subset (39) rank
    Kl=[[int(K[i,j]) for j in range(49)] for i in range(49)]
    KH=fmpz_mat([r[:39] for r in Kl[:39]])
    print("rankHH",KH.rank())
    # choose independent subset of 36 via nullspace: pivot columns by fmpq rref
    Q=fmpq_mat(KH)
    R,rk=Q.rref(); piv=[]; 
    for i in range(rk):
        for j in range(39):
            if R[i,j]!=0: piv.append(j);break
    Bq=fmpq_mat([[Kl[i][j] for j in piv] for i in piv]); 
    Binv=Bq.inv()
    cols=piv
    Kyh=fmpq_mat([[Kl[39+a][j] for j in cols] for a in range(10)])
    C=fmpq_mat([[Kl[39+a][39+b] for b in range(10)] for a in range(10)])-Kyh*Binv*Kyh.transpose()
    dens=[int(C[a,b].q) for a in range(10) for b in range(10)]
    import math
    L=1
    for d in dens: L=L*d//math.gcd(L,d)
    print("C row sums zero?", all(sum((C[a,b] for b in range(10)),fmpq(0))==0 for a in range(10)), "lcm den",L, "rank C", C.rank() if hasattr(C,'rank') else None)
    print("diag", [str(C[a,a]) for a in range(10)])
    cnt+=1
    if cnt>=3: break
