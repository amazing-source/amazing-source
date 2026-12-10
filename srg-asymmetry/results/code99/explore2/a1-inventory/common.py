import sys, numpy as np
REPO='/home/user/amazing-source/srg-asymmetry'
sys.path.insert(0, REPO+'/scripts')
from flint import fmpz_mat
from collections import Counter
def paley9():
    V=[(i,j) for i in range(3) for j in range(3)]
    A=np.zeros((9,9),dtype=np.int64)
    for a,u in enumerate(V):
        for b,w in enumerate(V):
            if a!=b and (u[0]==w[0] or u[1]==w[1]): A[a,b]=1
    return A
def bvls_A():
    from three_seven_243 import bvls
    return np.array(bvls(),dtype=np.int64)
def fm(M): return fmpz_mat(M.shape[0],M.shape[1],[int(x) for x in M.flatten()])
def snf_diag(M):
    S=fm(M).snf(); n=min(M.shape)
    return [int(S[i,i]) for i in range(n)]
def vp(x,p):
    if x==0: return 10**9
    v=0
    while x%p==0: x//=p; v+=1
    return v
def pdist(d,p): return Counter(vp(x,p) for x in d if x!=0), sum(1 for x in d if x==0)
def sat_det_sq(M):
    """M integer matrix; returns det^2 (Fraction) of ker_Z(M) lattice with standard form"""
    from fractions import Fraction
    X,nul=fm(M).nullspace()
    X=np.array([[int(X[i,j]) for j in range(nul)] for i in range(M.shape[1])],dtype=object)
    Xf=fmpz_mat(X.shape[0],nul,[int(x) for x in X.flatten()])
    G=Xf.transpose()*Xf
    dG=int(G.det())
    d=snf_diag_f(Xf)
    prod=1
    for x in d:
        prod*=x
    return Fraction(dG,prod*prod), nul
def snf_diag_f(Xf):
    S=Xf.snf(); n=min(Xf.nrows(),Xf.ncols())
    return [int(S[i,i]) for i in range(n)]
