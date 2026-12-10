import numpy as np, sympy as sp
from flint import fmpz_mat
from collections import Counter
Gm=sp.Matrix(np.load('Gm.npy',allow_pickle=True).tolist()); T=sp.Matrix(np.load('Tt.npy',allow_pickle=True).tolist())
Tt=T.T; I=sp.eye(14)
Q=(Tt-3*I)*(Tt+4*I)
chk=(Gm.inv()*Q)
print('(T-3)(T+4) kills disc group:', all(x.is_integer for x in chk))
print('T self-adjoint wrt Gm:', Gm*T==T.T*Gm)
print('T eigenvalues',sp.Matrix(T).eigenvals())
def snf(Mt):
    S=fmpz_mat([[int(x) for x in row] for row in Mt.tolist()]).snf(); return [int(S[i,i]) for i in range(min(S.nrows(),S.ncols()))]
SD=snf(Gm); print('disc group Smith (Lambda)',Counter(SD))
for lam in (3,-4,12,-2,0):
    big=sp.Matrix.hstack(Gm,Tt-lam*I)
    inv=snf(big); print('lambda',lam,'coker invariants',Counter(x for x in inv if x!=1))
