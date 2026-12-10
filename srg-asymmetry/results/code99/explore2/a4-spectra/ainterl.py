import numpy as np, collections
d=np.load('bv_data.npy',allow_pickle=True).item(); A2,M,B=d['A2'],d['M'],d['B']
import sys; sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts')
from three_seven_243 import bvls
A=bvls().astype(int); v=0; Nv=[u for u in range(243) if A[v,u]]; D2=[u for u in range(243) if u!=v and not A[v,u]]
line=[(i,int(np.nonzero(B[i])[0][0])) for i in range(22) if i<np.nonzero(B[i])[0][0]]
for j in (3,4,5):
    pts=[p for l in line[:j] for p in l]; X=sorted(set(np.nonzero(M[:,pts].sum(1))[0].tolist()))
    H=[v]+Nv+[D2[i] for i in X]; AH=A[np.ix_(H,H)].astype(float); ev=np.linalg.eigvalsh(AH)
    h=len(H); print(j,"lines |X|=",len(X),"h=",h," mult4=",int((abs(ev-4)<1e-7).sum()),"forced>=",h-111," mult-5=",int((abs(ev+5)<1e-7).sum()),"forced>=",h-132)
