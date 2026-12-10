import sys,os,collections; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from setup import *
c=collections.Counter(); c2=collections.Counter()
for vt,li,yi in [(0,0,0),(0,3,5),(7,2,9),(100,10,4),(200,6,13),(150,1,17)]:
    d=build(vt,li); A=d['A'];G=d['G']; W=[d['v']]+d['Nv']
    Xx=[d['star_x'][P] for P in range(20)]; Xp=[d['star_xp'][P] for P in range(20)]
    y=d['pts'][yi]; Xy=[u for u in d['D2'] if A[y,u]]
    T=list(dict.fromkeys(W+Xx+Xp+Xy))
    c[rank_mod(G[np.ix_(T,T)])]+=1; c2[rank_mod(G[np.ix_(W+Xx+Xp,W+Xx+Xp)])]+=1
print('true 3-star Gram rank',dict(c),'true pair rank',dict(c2))
