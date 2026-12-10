import numpy as np, itertools
V=[(i,j) for i in range(3) for j in range(3)]
A=np.array([[1.0 if (a!=b and (a[0]==b[0] or a[1]==b[1])) else 0 for b in V] for a in V]); n=9
S=np.ones((n,n))-np.eye(n)-2*A
v=0; Nv=[u for u in range(n) if A[v,u]]; D2=[u for u in range(n) if u!=v and not A[v,u]]
N1=[v]+Nv
SNN=S[np.ix_(N1,N1)]; print(np.linalg.matrix_rank(SNN),len(N1))
SDN=S[np.ix_(D2,N1)]
Z=S[np.ix_(D2,D2)]-SDN@np.linalg.pinv(SNN)@SDN.T
idx={u:i for i,u in enumerate(D2)}
M=np.zeros((len(D2),4))
for j,P in enumerate(Nv):
    for u in D2:
        if A[P,u]: M[idx[u],j]=1
Bm=np.zeros((4,4))
for j,P in enumerate(Nv):
    for j2,Q in enumerate(Nv):
        if A[P,Q]: Bm[j,j2]=1
A2=A[np.ix_(D2,D2)]
print(np.abs(A2@M-M@(np.ones((4,4))-np.eye(4)-Bm)).max())
basis=[A2,np.eye(4),np.ones((4,4)),M@M.T,M@Bm@M.T]
X=np.stack([b.ravel() for b in basis],1)
coef=np.linalg.lstsq(X,Z.ravel(),rcond=None)[0]
print(np.round(coef,5),np.abs(X@coef-Z.ravel()).max(), 'rank X',np.linalg.matrix_rank(X))
