import sys; sys.path.insert(0,'.')
from lat import *
import sympy, math
def Mlab(N):
    pts=range(2*N); lab=[(P,Q) for P in pts for Q in pts if P<Q and P//2!=Q//2]
    M=np.zeros((len(lab),2*N),dtype=object)
    for i,(P,Q) in enumerate(lab): M[i,P]=1; M[i,Q]=1
    return lab,M
def smith_inv(M):
    # smith form diagonal via fmpz_mat.snf()
    S=tonp(tomat(M).snf()); return [int(S[i,i]) for i in range(min(S.shape))]
for N in (7,11):
    lab,M=Mlab(N)
    MtM=M.T.dot(M); d=int(tomat(MtM).det())
    inv=smith_inv(M); prod=1
    for x in inv: prod*=x
    dU=d//prod**2
    print('N',N,'rows',len(lab),'det MtM',d,factor(d),'Smith invs of M',{x:inv.count(x) for x in set(inv)},'det U_Z',dU,factor(dU))
