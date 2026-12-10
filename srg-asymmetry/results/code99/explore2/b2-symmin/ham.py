import sys; sys.path.insert(0,".")
from common import *
import itertools
# Hamming H(7,3): coords 0..6, vals 0..2. v=0. points (j,s), s in {1,2}
def d2(): 
    out=[]
    for a,b in itertools.combinations(range(7),2):
        for s in (1,2):
            for t in (1,2):
                w=[0]*7; w[a]=s; w[b]=t; out.append(tuple(w))
    return out
def label(w): return tuple((j,w[j]-1) for j in range(7) if w[j])
def adjH(w,u): return sum(1 for a,b in zip(w,u) if a!=b)==1
D=d2()
def star(pt):
    j,s=pt; return [w for w in D if w[j]==s+1]
def run(stars):
    V=[]; 
    for pt in stars:
        for w in star(pt):
            if w not in V: V.append(w)
    G=gram([label(w) for w in V],lambda i,j:int(adjH(V[i],V[j])))
    return len(V),rank7(G)
x=(0,0);xp=(0,1)
print('pair',run([x,xp]))
for y in [(1,0)]: print('triple',run([x,xp,y]))
print('four',run([x,xp,(1,0),(1,1)]))
print('three non-concurrent-line? all lines',run([(0,0),(0,1),(1,0),(1,1),(2,0),(2,1)]))
print('full',run([(j,s) for j in range(7) for s in (0,1)]))
V=[]
for pt in [x,xp,(1,0)]:
    for w in star(pt):
        if w not in V: V.append(w)
G=gram([label(w) for w in V],lambda i,j:int(adjH(V[i],V[j])))
for pt in [x,xp,(1,0)]:
    ind=[1 if w[pt[0]]==pt[1]+1 else 0 for w in V]
    print(pt,[sum(G[i][j]*ind[j] for j in range(34))%7 for i in range(34)][:34])
