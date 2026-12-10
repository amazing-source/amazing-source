import sys, numpy as np
sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts')
from three_seven_243 import bvls
A=bvls().astype(float); n=len(A); S=np.ones((n,n))-np.eye(n)-2*A
v=0; Nv=[u for u in range(n) if A[v,u]]; D2=[u for u in range(n) if u!=v and not A[v,u]]
N1=[v]+Nv  # 23 vertices
SNN=S[np.ix_(N1,N1)]; print('cond S_NN',np.linalg.cond(SNN), 'rank',np.linalg.matrix_rank(SNN))
SDN=S[np.ix_(D2,N1)]
Z=S[np.ix_(D2,D2)]-SDN@np.linalg.pinv(SNN)@SDN.T      # real residual Gram (Schur complement, over Q)
idx={u:i for i,u in enumerate(D2)}
M=np.zeros((220,22)); 
for j,P in enumerate(Nv):
    for u in D2:
        if A[P,u]: M[idx[u],j]=1
Bm=np.zeros((22,22))
for j,P in enumerate(Nv):
    for j2,Q in enumerate(Nv):
        if A[P,Q]: Bm[j,j2]=1
A2=A[np.ix_(D2,D2)]
print('A2 M = M(J-I-B):',np.abs(A2@M-M@(np.ones((22,22))-np.eye(22)-Bm)).max())
basis=[A2,np.eye(220),np.ones((220,220)),M@M.T,M@Bm@M.T]
X=np.stack([b.ravel() for b in basis],1)
coef,res,rk,sv=np.linalg.lstsq(X,Z.ravel(),rcond=None)
print('fit coefs [A2,I,J,MM^T,MBM^T]:',np.round(coef,6),'max resid',np.abs(X@coef-Z.ravel()).max())
# and the analogue of the 99-graph Z=-2(A2+4I)-2M(3I+B)M^T+4J ... print the integer-ish ratio
