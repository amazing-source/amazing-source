import sys; sys.path.insert(0,'.')
from common import *
import numpy as np, re
line=open(sys.argv[1]).read()
def grab(tag,n,nxt):
    m=re.search(tag+r' (.*?) '+nxt,line,re.S); return m.group(1)
mu=list(map(int,grab('mu',12,'nu').split())); nu=list(map(int,grab('nu',12,'phi').split())); phi=list(map(int,grab('phi',12,'p1').split()))
p1=[tuple(map(int,t.split(','))) for t in grab('p1',10,'p2').split()]
p2=[tuple(map(int,t.split(','))) for t in grab('p2',10,'rho').split()]
rho=list(map(int,line.split('rho')[1].split())); y=int(re.search(r'y (\d+)',line).group(1))
Qs=[Q for Q in range(12) if Q not in (y,y^1)]
# 34 vertices
lab=[]
for P in range(12): lab.append(((0,0),(P//2+1,P%2)))
for P in range(12): lab.append(((0,1),(P//2+1,P%2)))
for Q in Qs: lab.append(((y//2+1,y%2),(Q//2+1,Q%2)))
A=np.zeros((34,34),int)
def e(a,b): A[a,b]=A[b,a]=1
for P in range(12): e(P,mu[P]); e(12+P,12+nu[P]); e(P,12+phi[P])
for u in range(10):
    for k in range(2): e(24+u,p1[u][k]); e(24+u,12+p2[u][k])
vid=lambda t: y if t==0 else (12+y if t==1 else 24+t-2)
for t in range(12): e(vid(t),vid(rho[t]))
G=gram(lab,lambda i,j:int(A[i,j]))
print('rank',rank7(G),'symmetric',all(G[i][j]==G[j][i] for i in range(34) for j in range(34)))
# H graph
H=np.zeros((49,49),int)
def eh(a,b): H[a,b]=H[b,a]=1
for p in range(1,15): eh(0,p)
for P in range(0,12,2): eh(1+P,2+P)
eh(13,14)
for i in range(34):
    for j in range(34):
        if A[i,j]: eh(15+i,15+j)
    for (l,s) in lab[i]: eh(15+i, 13+s if l==0 else 1+2*(l-1)+s)
print('deg max',H.sum(1).max(),'edges',H.sum()//2)
cn=H@H; bad=[(i,j) for i in range(49) for j in range(i+1,49) if cn[i,j]>(1 if H[i,j] else 2)]
print('lambda/mu violations',len(bad))
ev=np.linalg.eigvalsh(H.astype(float)); 
print('mult(3)',sum(abs(ev-3)<1e-6),'mult(-4)',sum(abs(ev+4)<1e-6),'lam2',sorted(ev)[-2],'lammin',ev.min(),'lam1',ev.max())
# star-sum kernel
for nm,idx in [('Xx',range(12)),("Xx'",range(12,24)),('Xy',[y,12+y]+list(range(24,34)))]:
    ind=np.zeros(34,int); ind[list(idx)]=1
    print(nm,'in kernel:',all(sum(G[i][j]*ind[j] for j in range(34))%7==0 for i in range(34)))
# stabiliser inside S6 wr Z2 x Z2 acting on pair part (brute force over point perms preserving pairing and optional swap)
import itertools
cnt=0
mset=set(frozenset((P,mu[P])) for P in range(12)); nset=set(frozenset((P,nu[P])) for P in range(12)); fset=set((P,phi[P]) for P in range(12))
for perm in itertools.permutations(range(6)):
    for fl in range(64):
        s=[2*perm[P//2]+((P%2)^((fl>>(P//2))&1)) for P in range(12)]
        for tau in (0,1):
            if tau==0:
                ok=all(frozenset((s[a],s[b])) in mset for a,b in map(tuple,mset)) and all(frozenset((s[a],s[b])) in nset for a,b in map(tuple,nset)) and all((s[a],s[b]) in fset for a,b in fset)
            else:
                ok=all(frozenset((s[a],s[b])) in nset for a,b in map(tuple,mset)) and all(frozenset((s[a],s[b])) in mset for a,b in map(tuple,nset)) and all((s[b],s[a]) in fset for a,b in fset)
            if ok: cnt+=1
print('pair stabiliser order in S6wrZ2 x <swap>:',cnt)
