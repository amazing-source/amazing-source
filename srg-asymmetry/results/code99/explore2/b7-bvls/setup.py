import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from common import *
def inv_mod(G,p=3):
    n=G.shape[0]; return solve_mod(G,np.eye(n,dtype=np.int64))
_C={}
def build(vtx=0, line_idx=0):
    if not _C:
        _C['A']=bvls()
        n=243; _C['G']=(np.ones((n,n),dtype=np.int64)-np.eye(n,dtype=np.int64)-2*_C['A'])%3
    A=_C['A'];G=_C['G'];n=243
    v=vtx; Nv=[u for u in range(n) if A[v,u]]
    # lines through v
    lines=[]; seen=set()
    for a in Nv:
        if a in seen: continue
        b=[c for c in Nv if A[a,c]][0]; lines.append((a,b)); seen|={a,b}
    x,xp=lines[line_idx]
    others=[l for i,l in enumerate(lines) if i!=line_idx]
    pts=[p for l in others for p in l]            # P index 0..19, P'=P^1
    D2=[u for u in range(n) if u!=v and not A[v,u]]
    lab={}
    for u in D2:
        nb=[i for i,pt in enumerate(pts) if A[u,pt]]
        lab[u]=(A[u,x]==1,A[u,xp]==1,tuple(nb))
    star_x={nb[0]:u for u,(a,b,nb) in lab.items() if a}
    star_xp={nb[0]:u for u,(a,b,nb) in lab.items() if b}
    assert len(star_x)==20 and len(star_xp)==20
    mu=[None]*20; nu=[None]*20; phi=[None]*20
    for P in range(20):
        for Q in range(20):
            if A[star_x[P],star_x[Q]]: mu[P]=Q
            if A[star_xp[P],star_xp[Q]]: nu[P]=Q
            if A[star_x[P],star_xp[Q]]: phi[P]=Q
    outer={nb:u for u,(a,b,nb) in lab.items() if not a and not b}
    assert len(outer)==180
    return dict(A=A,G=G,v=v,x=x,xp=xp,pts=pts,lines=lines,star_x=star_x,star_xp=star_xp,mu=mu,nu=nu,phi=phi,outer=outer,Nv=Nv,D2=D2,lab=lab)
if __name__=='__main__':
    d=build()
    print('mu',d['mu']);print('nu',d['nu']);print('phi',d['phi'])
    assert all(d['mu'][d['mu'][P]]==P for P in range(20)) and all(m is not None for m in d['mu'])
    # is mu pairing on points same as lines? mu(P) vs B
    print('mu(P)==P^1 count',sum(d['mu'][P]==P^1 for P in range(20)))
