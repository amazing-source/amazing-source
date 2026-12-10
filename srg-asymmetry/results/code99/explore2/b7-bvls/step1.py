import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from common import *
A=bvls(); n=243
S=(np.ones((n,n),dtype=np.int64)-np.eye(n,dtype=np.int64)-2*A)
print('S^2 mod 3 nonzero?', ((S@S)%3).any(), ' S^2 =?', np.unique(S@S))
G=S%3
print('rank3 S',rank_mod(G),' rank3(A-I)',rank_mod((A-np.eye(n,dtype=np.int64))%3))
v=0;Nv=[u for u in range(n) if A[v,u]]
W=[v]+Nv
GW=G[np.ix_(W,W)]
print('rank Gram N[v]',rank_mod(GW),'size',len(W))
print('relation:',nullspace_mod(GW))
print('rad vectors count', len(nullspace_mod(GW)))
