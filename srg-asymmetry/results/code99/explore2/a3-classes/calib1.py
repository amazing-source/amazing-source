import sys, numpy as np, networkx as nx
sys.path.insert(0,'.')
from jordan import jordan, legendre
REPO='/home/user/amazing-source/srg-asymmetry'
def int_kernel(Mint):
    M = [list(map(int, r)) for r in Mint]; m, n = len(M), len(M[0])
    rows = [[M[i][j] for i in range(m)] + [1 if k == j else 0 for k in range(n)] for j in range(n)]
    r = 0
    for c in range(m):
        while True:
            nz = [i for i in range(r, n) if rows[i][c]]
            if not nz: break
            i0 = min(nz, key=lambda i: abs(rows[i][c])); rows[r], rows[i0] = rows[i0], rows[r]
            done = True
            for i in range(r + 1, n):
                if rows[i][c]:
                    q = rows[i][c] // rows[r][c]; rows[i] = [a - q * b for a, b in zip(rows[i], rows[r])]
                    if rows[i][c]: done = False
            if done: break
        if any(rows[i][c] for i in range(r, n)): r += 1
    return [row[m:] for row in rows[r:]]
def gram(L): return [[sum(a*b for a,b in zip(x,y)) for y in L] for x in L]
def symclass(Sm,p):
    """rank and class of the nondegenerate quotient of symmetric matrix mod p"""
    n=len(Sm); G=[[x%p for x in r] for r in Sm]; act=list(range(n)); d=1; rk=0
    while True:
        pv=next((i for i in act if G[i][i]),None)
        if pv is None:
            pr=next(((i,j) for i in act for j in act if i<j and G[i][j]),None)
            if pr is None: break
            a,b=pr
            for t in range(n): G[a][t]=(G[a][t]+G[b][t])%p
            for t in range(n): G[t][a]=(G[t][a]+G[t][b])%p
            pv=a
        dd=G[pv][pv]; d=d*legendre(dd,p); rk+=1; iv=pow(dd,-1,p)
        for i in act:
            if i!=pv and G[i][pv]:
                f=G[i][pv]*iv%p
                for j in range(n): G[i][j]=(G[i][j]-f*G[pv][j])%p
                for j in range(n): G[j][i]=(G[j][i]-f*G[j][pv])%p
        act.remove(pv)
    return rk,d
def run(A,p,r,s,name):
    n=len(A); I=np.eye(n,dtype=np.int64); J=np.ones((n,n),dtype=np.int64)
    Ls=int_kernel((A-s*I).tolist()); Lr=int_kernel((A-r*I).tolist())
    js=jordan(gram(Ls),p); jr=jordan(gram(Lr),p)
    S=(J-I-2*A); g,cV=symclass(S.tolist(),p)
    print(name,'p=%d g=%d'%(p,g),'| Ls Jordan {val:(rank,cls)}',js,'| Lr',jr,'| class(V=S quotient)=%+d'%cV)
    return g,js,jr,cV
if __name__=='__main__':
    P=nx.to_numpy_array(nx.petersen_graph(),dtype=np.int64)
    run(P,3,1,-2,'Petersen')
    for t,l in enumerate(open(REPO+'/results/fourvc/g6/26-10-3-4.g6')):
        A=nx.to_numpy_array(nx.from_graph6_bytes(l.strip().encode()),dtype=np.int64)
        run(A,5,2,-3,'srg26#%d'%(t+1))
