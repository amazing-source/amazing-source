import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from setup import *
d=build(0,0); G=d['G']; W=[d['v']]+d['Nv']
Xx=[d['star_x'][P] for P in range(20)]; Xp=[d['star_xp'][P] for P in range(20)]
def info(T,name):
    T=list(T); print(name,'|T|',len(T),'rank Gram',rank_mod(G[np.ix_(T,T)]),' dim span (rank rows)',rank_mod(G[T,:]))
info(W,'N[v]'); info(W+Xx,'N[v]+Xx'); info(W+Xx+Xp,'pair')
# third star: point y = pts[0]... star of y = D2 vertices adjacent to y
A=d['A']; pts=d['pts']
for yi in [0,2]:
    y=pts[yi]; Xy=[u for u in d['D2'] if A[y,u]]
    info(W+Xx+Xp+Xy,'pair+X_y(%d)'%yi)
# two lines: 4 stars
y=pts[0]; y2=pts[1]
Xy=[u for u in d['D2'] if A[y,u]];Xy2=[u for u in d['D2'] if A[y2,u]]
info(W+Xx+Xp+Xy+Xy2,'pair+two stars on a 2nd line')
