import sys,os,random,collections; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from three import *
def rand_matching(n,rng):
    l=list(range(n)); rng.shuffle(l); m=[None]*n
    for i in range(0,n,2): m[l[i]]=l[i+1]; m[l[i+1]]=l[i]
    return m
def rand_H(left,right,dl,dr,forb_left,forb_right,rng,tries=3000):
    """left,right: vertex id lists; dl,dr: degree dicts; forb_left(u,w1,w2) true if bad pair of nbrs; returns edge list or None"""
    sl=[u for u in left for _ in range(dl[u])]; sr=[w for w in right for _ in range(dr[w])]
    if len(sl)!=len(sr): return None
    for _ in range(tries):
        rng.shuffle(sr); E=list(zip(sl,sr))
        if len(set(E))<len(E): continue
        nl=collections.defaultdict(list); nr=collections.defaultdict(list)
        for u,w in E: nl[u].append(w); nr[w].append(u)
        if any(len(vs)==2 and forb_left(u,vs[0],vs[1]) for u,vs in nl.items()): continue
        if any(len(vs)==2 and forb_right(w,vs[0],vs[1]) for w,vs in nr.items()): continue
        return E
    return None
def gen(rng):
    while True:
        mu=rand_matching(20,rng); nu=rand_matching(20,rng)
        phi=list(range(20)); rng.shuffle(phi)
        muy=rand_matching(20,rng)
        if (muy[0]==1)!=(phi[0]==0): continue
        # H_xy
        P0=phi.index(0)
        dl={P:2-(P==1)-(mu[P]==0) for P in range(1,20)}
        dr={j:(1 if j==1 else 2)-(muy[j]==0) for j in range(1,20)}
        if P0!=0:
            dl[P0]-=1; dr[1]=0
            if dl[P0]<0: continue
        Hxy=rand_H(list(range(1,20)),list(range(1,20)),dl,dr,lambda u,a,b: muy[a]==b, lambda w,a,b: mu[a]==b,rng)
        if Hxy is None: continue
        if P0!=0: Hxy=Hxy+[(P0,1)]
        dl2={P:2-(P==1)-(nu[P]==0)-(P==phi[0]) for P in range(1,20)}
        rj=[0]+list(range(2,20))
        dr2={j:(0 if j==0 else 2-(muy[j]==1)) for j in rj}
        Hxpy=rand_H(list(range(1,20)),rj,dl2,dr2,lambda u,a,b: muy[a]==b, lambda w,a,b: nu[a]==b,rng)
        if Hxpy is None: continue
        # forced edge c'=(x';0)~(x;phi^-1(0)) : j=1 side in Hxy when phi(0)!=0
        return mu,nu,phi,muy,Hxy,Hxpy
if __name__=='__main__':
    N=int(sys.argv[1]); rng=random.Random(int(sys.argv[2]))
    legal=collections.Counter(); cnt=collections.Counter(); sub=collections.Counter()
    for t in range(N):
        mu,nu,phi,muy,Hxy,Hxpy=gen(rng)
        # add forced edge for c'
        A=build_AT(mu,nu,phi,muy,Hxy,Hxpy)
        C=A@A; off=~np.eye(NT,dtype=bool)
        bad=((C>2)&(A==0)&off).any() or ((C>1)&(A==1)).any()
        legal[bad]+=1
        G=gram(A)
        cnt[rank_mod(G)]+=1
        # pair-only sub-gram: v,N(v),X_x,X_x' = first 63
        sub[rank_mod(G[:63,:63])]+=1
    print('local-srg violations inside T (True=violating):',dict(legal))
    print('rank of Gram(N[v]+3 stars, |T|=81), random configs:',sorted(cnt.items()))
    print('rank of Gram(pair, |T|=63):',sorted(sub.items()))
