import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from setup import *
d=build(0,0); G=d['G']; v=d['v']; A=d['A']
W=[v]+d['Nv']
# choose nondegenerate W0 greedily: set of vertices of W whose Gram is nonsingular rank 13
import random
random.seed(1)
while True:
    W0=random.sample(W,13)
    if rank_mod(G[np.ix_(W0,W0)])==13: break
G0=G[np.ix_(W0,W0)]; print('rank G0',rank_mod(G0))
D2=d['D2']
B=G[np.ix_(W0,D2)]
X=solve_mod(G0,B)           # G0^{-1} B
Z=(G[np.ix_(D2,D2)]-B.T@X)%3
print('rank Z (D2)',rank_mod(Z))
print('Z diag values',np.unique(np.diag(Z),return_counts=True))
# all residual of W vertices too (radical R): residuals of all N[v] vertices
BW=G[np.ix_(W0,W)]; XW=solve_mod(G0,BW); ZW=(G[np.ix_(W,W)]-BW.T@XW)%3
print('residuals of N[v] Gram rank',rank_mod(ZW),' nonzero entries',int((ZW!=0).sum()))
idx={u:i for i,u in enumerate(D2)}
sx=[idx[d['star_x'][P]] for P in range(20)]; sxp=[idx[d['star_xp'][P]] for P in range(20)]
XX=sx+sxp
print('rank Z star x',rank_mod(Z[np.ix_(sx,sx)]),' pair',rank_mod(Z[np.ix_(XX,XX)]))
# products among star vertices: distribution
print('Z on star x values',np.unique(Z[np.ix_(sx,sx)],return_counts=True))
