import sys,os,random,collections; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from three import *
from randtest import rand_matching
OFF=~np.eye(NT,dtype=bool)
def violates(A):
    C=A@A
    return bool((((C>2)&(A==0)&OFF)|((C>1)&(A==1))).any())
B=[P^1 for P in range(20)]
def gen_legal(rng,mode='random',maxrestart=400):
    while True:
        mu=rand_matching(20,rng); nu=rand_matching(20,rng)
        phi=list(range(20)); rng.shuffle(phi); muy=rand_matching(20,rng)
        if mode in('flatpair','flatall'): mu=list(B);nu=list(B);phi=list(range(20))
        if mode=='flatall': muy=list(B)
        if (muy[0]==1)!=(phi[0]==0): continue
        A0=build_AT(mu,nu,phi,muy,[],[])
        if violates(A0): continue
        P0=phi.index(0)
        # degree bookkeeping
        dlx={P:2-(P==1)-(mu[P]==0) for P in range(1,20)}
        drx={j:(1 if j==1 else 2)-(muy[j]==0) for j in range(1,20)}
        forced=[]
        if P0!=0: dlx[P0]-=1; drx[1]=0; forced=[(P0,1)]
        if min(dlx.values())<0: continue
        rj=[0]+list(range(2,20))
        dlp={P:2-(P==1)-(nu[P]==0)-(P==phi[0]) for P in range(1,20)}
        drp={j:(0 if j==0 else 2-(muy[j]==1)) for j in rj}
        if min(dlp.values())<0 or min(drp.values())<0: continue
        for r in range(maxrestart):
            A=A0.copy()
            for P,j in forced: A[idx_x(P),idx_y(j)]=A[idx_y(j),idx_x(P)]=1
            if violates(A): break
            L=dict(dlx); R=dict(drx); L2=dict(dlp); R2=dict(drp); ok=True; Hx=list(forced); Hp=[]
            total=sum(L.values())+sum(L2.values())
            for step in range(total):
                # pick random left vertex among those with remaining degree, from either side-structure
                cands=[('x',P) for P,d in L.items() if d>0]+[('p',P) for P,d in L2.items() if d>0]
                kind,P=rng.choice(cands)
                rights=[j for j,d in (R if kind=='x' else R2).items() if d>0]
                rng.shuffle(rights); placed=False
                for j in rights:
                    a=idx_x(P) if kind=='x' else idx_xp(P); b=idx_y(j)
                    if A[a,b]: continue
                    A[a,b]=A[b,a]=1
                    if violates(A): A[a,b]=A[b,a]=0; continue
                    (L if kind=='x' else L2)[P]-=1; (R if kind=='x' else R2)[j]-=1
                    (Hx if kind=='x' else Hp).append((P,j)); placed=True; break
                if not placed: ok=False; break
            if ok: return mu,nu,phi,muy,Hx,Hp,A
if __name__=='__main__':
    N=int(sys.argv[1]); rng=random.Random(int(sys.argv[2])); mode=sys.argv[3] if len(sys.argv)>3 else 'random'
    cnt=collections.Counter(); sub=collections.Counter(); pairs=[]
    for t in range(N):
        mu,nu,phi,muy,Hx,Hp,A=gen_legal(rng,mode)
        G=gram(A); cnt[rank_mod(G)]+=1; sub[rank_mod(G[:63,:63])]+=1
        None
    print(mode,'3-star legal random rank dist (|T|=81):',sorted(cnt.items()))
    print('pair part (|T|=63):',sorted(sub.items()))
