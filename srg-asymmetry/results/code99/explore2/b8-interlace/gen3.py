"""Random legal three-star configurations (N=7). usage: python3 -I gen3.py nconf seed [timelimit]
vertex order: v=0,x=1,x'=2, P:3..14, (x;P):15..26, (x';P):27..38, u_Q (Q=2..11): 39..48 ; y=point0 (vertex 3), y'=point1.
Output: json lines with edge lists (49 vertices) in OUT/three_star.jsonl
Legality constraints (all necessary in any srg(99,14,1,2)): adjacent pair <=1 common nbr, nonadjacent <=2 inside H;
for pairs involving a 'full' vertex (v,x,x',y: whole nbhd inside H) the count is exact (1 / 2); X_y induced degree 1; deg<=14.
"""
import sys, random, json
from ortools.sat.python import cp_model
NN=7; M=2*(NN-1)

def base(mu,nu,phi):
    n=1+2+M+2*M+(M-2)
    F=[[0]*n for _ in range(n)]
    def e(a,b): F[a][b]=F[b][a]=1
    e(0,1);e(0,2);e(1,2)
    for P in range(M):
        e(0,3+P);e(3+P,3+(P^1));e(1,3+M+P);e(2,3+2*M+P);e(3+P,3+M+P);e(3+P,3+2*M+P)
        e(3+M+P,3+M+mu[P]);e(3+2*M+P,3+2*M+nu[P]);e(3+M+P,3+2*M+phi[P])
    return F
def rand_match(rng):
    p=list(range(M)); rng.shuffle(p); m=[0]*M
    for i in range(0,M,2): m[p[i]]=p[i+1]; m[p[i+1]]=p[i]
    return m
def solve(mu,nu,phi,seed,tl=20,cuts=False,maxr=60):
    F=base(mu,nu,phi); n=len(F); rng=random.Random(seed)
    y=3; X0=3+M; X1=3+2*M; U=list(range(3+3*M,n))   # u_Q = 3+3M+(Q-2)
    mdl=cp_model.CpModel(); adj={}
    for a in range(n):
        for b in range(a+1,n): adj[a,b]=F[a][b]
    for i,u in enumerate(U):
        Q=i+2; adj[min(u,y),max(u,y)]=1; adj[min(u,3+Q),max(u,3+Q)]=1
    xy=X0+0; xpy=X1+0   # (x;y),(x';y)
    Xy=[xy,xpy]+U
    unk=[]
    for u in U:
        for w in range(n):
            if w==u or (min(u,w),max(u,w)) in [(a,b) for (a,b) in []]: continue
    fixed_u=set()
    for i,u in enumerate(U):
        Q=i+2
        for w in range(0,3+M): adj[min(u,w),max(u,w)]=1 if w in (y,3+Q) else 0
    # unknown: u with X_x, X_x', other u
    var={}
    def A(a,b):
        k=(min(a,b),max(a,b)); return adj[k]
    for u in U:
        for w in list(range(X0,X1+M))+U:
            if w==u: continue
            k=(min(u,w),max(u,w))
            if k in var: continue
            var[k]=mdl.NewBoolVar('e%d_%d'%k); adj[k]=var[k]
    # X_y induced degree 1 : u~(x;y) edge in var already
    for a in Xy:
        mdl.Add(sum(A(a,b) for b in Xy if b!=a)==1)
    full=[0,1,2,y]
    prods={}
    def prod(l1,l2):
        if isinstance(l1,int) and isinstance(l2,int): return l1*l2
        if isinstance(l1,int): return l2 if l1 else 0
        if isinstance(l2,int): return l1 if l2 else 0
        k=(l1.Index(),l2.Index())
        if k not in prods:
            z=mdl.NewBoolVar(''); mdl.AddBoolAnd([l1,l2]).OnlyEnforceIf(z); mdl.AddBoolOr([l1.Not(),l2.Not()]).OnlyEnforceIf(z.Not()); prods[k]=z
        return prods[k]
    for a in range(n):
        for b in range(a+1,n):
            terms=[prod(A(a,c),A(b,c)) for c in range(n) if c!=a and c!=b]
            if a in full or b in full:
                s=sum(terms); ab=adj[a,b]
                mdl.Add(s==2-ab)
            else:
                # only constrain pairs where something is unknown
                if isinstance(adj[a,b],int) and all(isinstance(A(a,c),int) and isinstance(A(b,c),int) for c in range(n) if c not in(a,b)): 
                    continue
                mdl.Add(sum(terms)<=2-adj[a,b])
    for a in range(n): mdl.Add(sum(A(a,b) for b in range(n) if b!=a)<=14)
    mdl.Maximize(sum(rng.randint(-3,3)*v for v in var.values()))
    import numpy as np
    s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=tl; s.parameters.random_seed=seed; s.parameters.num_workers=1
    rounds=0
    T=mdl.NewIntVar(-10**9,10**9,'T') if cuts else None
    if cuts: mdl.Minimize(T)
    while True:
        r=s.Solve(mdl)
        if r not in (cp_model.OPTIMAL,cp_model.FEASIBLE): return (r==cp_model.INFEASIBLE and 'infeasible' or None) if not cuts else (('cutinf',rounds) if r==cp_model.INFEASIBLE else None)
        G=[[0]*n for _ in range(n)]
        for (a,b),l in adj.items():
            val=l if isinstance(l,int) else s.Value(l)
            G[a][b]=G[b][a]=val
        if not cuts: return G
        Am=np.array(G,float); Q=27*np.eye(n)-9*Am+1
        w,V=np.linalg.eigh(Q)
        bad=[i for i in range(n) if w[i]<-1e-6]
        if not bad: return ('ok',rounds,G)
        if rounds>0 and s.ObjectiveValue()/1e5>1: return ('cutinf',rounds,G)
        rounds+=1
        print('round',rounds,'minev',round(w[0],3),'LB',s.ObjectiveValue()/1e5 if rounds>1 else None,flush=True)
        if rounds>maxr: return ('maxr',rounds,G)
        for i in bad[:6]:
            f=V[:,i]; SC=10**5
            # f^T Q f = 27|f|^2 + (sum f)^2 - 9*sum_{a,b}A_ab f_a f_b >=0 ; A part: fixed + var terms (each edge counted twice)
            const=0.0; terms=[]
            for (a,b),l in adj.items():
                c=2*f[a]*f[b]*9
                if isinstance(l,int): const+=c*l
                else: terms.append((int(round(c*SC)),l))
            rhs=(27*(f@f)+f.sum()**2-const)
            # violation = -(f^T Q f) = -(rhs) + sum c l (scaled) <= T
            mdl.Add(sum(c*l for c,l in terms) - int(rhs*SC) <= T)
if __name__=='__main__':
    N=int(sys.argv[1]); seed=int(sys.argv[2]); tl=float(sys.argv[3]) if len(sys.argv)>3 else 20
    rng=random.Random(seed); out=open(sys.argv[4] if len(sys.argv)>4 else 'three_star.jsonl','a')
    inf=0;to=0
    for t in range(N):
        mu,nu=rand_match(rng),rand_match(rng); phi=list(range(M)); rng.shuffle(phi)
        G=solve(mu,nu,phi,rng.randrange(10**6),tl)
        if G=='infeasible': inf+=1; continue
        if G is None: to+=1; continue
        out.write(json.dumps({'mu':mu,'nu':nu,'phi':phi,'A':[''.join(map(str,r)) for r in G]})+'\n'); out.flush()
    print('done infeasible',inf,'timeout',to)
