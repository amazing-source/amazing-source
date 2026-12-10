import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from common import *
A=bvls(); n=243
G=(np.ones((n,n),dtype=np.int64)-np.eye(n,dtype=np.int64)-2*A)%3
v=0;Nv=[u for u in range(n) if A[v,u]];W=[v]+Nv
print('dim W (rank rows N[v] of full Gram)',rank_mod(G[W,:]))
D2=[u for u in range(n) if u!=v and not A[v,u]]
print('rank rows D2',rank_mod(G[D2,:]),' rank rows N[v]+D2',rank_mod(G[W+D2,:]))
# rank of Gram restricted to D2 x D2
print('rank G[D2,D2]',rank_mod(G[np.ix_(D2,D2)]))
# vectors in W-perp: combos c over all vertices with G[W,:]c=0 ... image dims
