import sys, flint
f=open('/home/user/amazing-source/srg-asymmetry/results/code99/rigidity/rank22_random800.txt')
def leg(a): return 1 if a%7 in (1,2,4) else -1
res=[]
for line in f:
    v=list(map(int,line.split()))
    if len(v)!=36: continue
    mu,nu,phi=v[:12],v[12:24],v[24:]
    E=[[0]*24 for _ in range(24)]
    for P in range(12):
        E[P][mu[P]]+=1;E[P][P^1]+=1;E[12+P][12+nu[P]]+=1;E[12+P][12+(P^1)]+=1
        E[P][12+phi[P]]+=1;E[12+phi[P]][P]+=1
        E[P][12+P]+=3;E[12+P][P]+=3;E[P][12+(P^1)]+=1;E[12+(P^1)][P]+=1
    w=[1]*12+[-1]*12
    G=[[(-2*(E[i][j]+w[i]*w[j]))%7 for j in range(24)] for i in range(24)]
    M=flint.nmod_mat(24,24,[x for r in G for x in r],7)
    R,rk=M.rref()
    # pivot columns
    piv=[]; 
    Rl=R.tolist()
    for i in range(rk):
        piv.append(next(j for j in range(24) if int(Rl[i][j])!=0))
    sub=flint.nmod_mat(rk,rk,[G[i][j] for i in piv for j in piv],7)
    res.append((rk,leg(int(sub.det()))))
open('file_py.txt','w').write('\n'.join('CFG %d %d %d'%(i,r,c) for i,(r,c) in enumerate(res)))
from collections import Counter; print(Counter(res))
