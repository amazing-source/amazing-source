import sys, pickle, time
sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts')
import numpy as np
from math import comb
from scipy.optimize import linprog
import local_counting as lc
N=int(sys.argv[1]); M=int(sys.argv[2])
types, allkeys, idx, R, rank, pivots, free, consistent, q6, pr, n, k = lc.solve(N,M)
nv=len(allkeys); F=len(free); fpos={j:t for t,j in enumerate(free)}
expr={}
for r,p in enumerate(pivots):
    if p==nv: continue
    coef=np.zeros(F)
    for j in free:
        v=R[r,j]
        if v!=0: coef[fpos[j]]=-float(v.p)/float(v.q)
    expr[p]=(float(R[r,nv].p)/float(R[r,nv].q),coef)
for j in free:
    c=np.zeros(F); c[fpos[j]]=1.0; expr[j]=(0.0,c)
A_ub=np.array([-expr[j][1] for j in range(nv)]); b_ub=np.array([expr[j][0] for j in range(nv)])
out=[]
for j,key in enumerate(allkeys):
    m=key[0]
    if m<5: continue
    const,coef=expr[j]; sc=comb(n,m)
    if not coef.any(): out.append((key,const*sc,const*sc)); continue
    rmax=linprog(-coef,A_ub=A_ub,b_ub=b_ub,bounds=[(None,None)]*F,method='highs')
    rmin=linprog(coef,A_ub=A_ub,b_ub=b_ub,bounds=[(None,None)]*F,method='highs')
    out.append((key,(const+rmin.fun)*sc,(const-rmax.fun)*sc))
pickle.dump(out,open(f'types_lp_N{N}_M{M}.pkl','wb'))
print(len(out))
