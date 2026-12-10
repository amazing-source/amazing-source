import sys, numpy as np, flint
from flint import fmpz_mat, fmpz
sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts')
def tomat(a): return fmpz_mat([[int(x) for x in r] for r in a])
def tonp(m): return np.array([[int(m[i,j]) for j in range(m.ncols())] for i in range(m.nrows())],dtype=object)
def kernel_sat(K):
    """saturated integer basis (rows) of {x: K x = 0}; K numpy int array r x n"""
    K=np.array(K,dtype=object); r,n=K.shape
    big=np.hstack([K.T, np.eye(n,dtype=object)])
    H=tonp(tomat(big).hnf())
    rows=[H[i,r:] for i in range(n) if all(H[i,j]==0 for j in range(r)) and any(H[i,r:])]
    return np.array(rows,dtype=object)
def gram_det(B):
    B=np.array(B,dtype=object)
    G=tomat(B.dot(B.T)); return int(G.det())
def factor(n):
    n=abs(int(n)); 
    if n==0: return {}
    import sympy; return sympy.factorint(n)
def lll(B): return tonp(tomat(B).lll())
def info(name,B):
    if len(B)==0:
        print(name,': rank 0'); return B
    B=lll(B); d=gram_det(B)
    norms=sorted(int(sum(x*x for x in row)) for row in B)
    print(f'{name}: rank {B.shape[0]}, gramdet = {d} = {factor(d)}; LLL norms min {norms[:6]} max {norms[-1]}')
    return B
