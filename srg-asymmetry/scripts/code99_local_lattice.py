# CODE99 §10 ("Levers tested", local determinants). The combinatorial lattice at a vertex v of a putative
# 99-graph: M (84x14) is the incidence of distance-2 vertices and stars, V = ker M^T (zero star sums),
# Lambda = saturation of col M. Prints det(V cap Z^84) = det(Lambda) = 2^21 3^8 5^6; with Theorem 10.9 this gives
# det L_{-4}(v) = 2^21 7^m and det L_3(v) = 3^8 5^6 7^m (m = g - 14), as explained in CODE99 §10.
import itertools, numpy as np, sympy as sp
from flint import fmpz_mat, fmpq_mat
from collections import Counter
pts=list(range(14))            # point 2j,2j+1 on line j
labels=[(a,b) for a in pts for b in pts if a<b and a//2!=b//2]
assert len(labels)==84
M=np.zeros((84,14),dtype=np.int64)
for i,(a,b) in enumerate(labels): M[i,a]=1;M[i,b]=1
B=np.zeros((14,14),dtype=np.int64)
for j in range(7): B[2*j,2*j+1]=B[2*j+1,2*j]=1
J=np.ones((14,14),dtype=np.int64); I=np.eye(14,dtype=np.int64)
C=J-B-I        # A2 M = M C
MtM=M.T@M
print('MtM eigs',sorted(Counter(np.round(np.linalg.eigvalsh(MtM.astype(float)),6)).items()))
S=fmpz_mat(M.tolist()).snf(); print('Smith M:',Counter(int(S[i,i]) for i in range(14)))
G=fmpz_mat(MtM.tolist()); print('det MtM',G.det())
# T = action of A2 on Lambda in basis M-columns (rational) : C. Disc group of Lambda' = M Z^14 (sublattice) vs saturation
# saturation: Lambda = {x in Z^84 in colspace}. index = product of Smith of M.
idx=1
for i in range(14): idx*=int(S[i,i])
print('index [Lambda: M Z^14] =',idx,' det Lambda =',int(G.det())//idx**2)
# Build Lambda basis: kernel of kernel via LLL trick
def zkernel(Mat):
    # integer kernel basis (saturated) of Mat (rows x cols): vectors x in Z^cols with Mat x =0
    r,c=Mat.shape; K=10**6
    big=np.hstack([K*Mat.T.astype(object), np.eye(c,dtype=object)])
    L=fmpz_mat(big.tolist()).lll()
    out=[]
    for i in range(L.nrows()):
        row=[int(L[i,j]) for j in range(L.ncols())]
        if all(x==0 for x in row[:r]): out.append(row[r:])
    return np.array(out,dtype=object)
Vb=zkernel(M.T.astype(object)); print('dim V',len(Vb))
Lb=zkernel(Vb.astype(object)); print('dim Lambda',len(Lb))
Lm=fmpz_mat(Lb.tolist()); Gm=Lm*Lm.transpose(); print('det Lambda (direct)',Gm.det())
print('det V', (fmpz_mat(Vb.tolist())*fmpz_mat(Vb.tolist()).transpose()).det())
# express A2 on Lambda: x = M c  => c = solve ; A2 x = M C c
Mq=sp.Matrix(M.tolist()); 
Lb_s=sp.Matrix(Lb.tolist())   # 14 x 84, rows basis
# c for each basis row: solve M c = row^T
Cs=sp.Matrix(C.tolist())
coef=[]
for i in range(14):
    sol=(Mq.T*Mq).inv()*(Mq.T*Lb_s[i,:].T)
    coef.append(sol)
Cm=sp.Matrix.hstack(*coef)      # columns c_i : x_i = M c_i
# A2 x_i = M C c_i ; need in basis x: M C c_i = sum_j t_ji x_j  => (M Cm_basis) ; M*Cm = X^T (X = Lb_s) => M = X^T Cm^{-1}
T = Cm.inv()*Cs*Cm
assert all(x.is_integer for x in T), 'T not integral'
Tt=np.array(T.tolist(),dtype=object)
print('A2 acts on Lambda by an integral matrix T (A2 M = M (J - I - B))')

assert int(G.det())//idx**2 == 2**21 * 3**8 * 5**6
print('det(V cap Z^84) = det(Lambda) = 2^21 * 3^8 * 5^6: PASS')
