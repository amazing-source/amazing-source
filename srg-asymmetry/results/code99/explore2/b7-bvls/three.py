import sys,os,random; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from setup import *
NT=81
def idx_x(P): return 23+P
def idx_xp(P): return 43+P
def idx_y(j): return 23 if j==0 else (43 if j==1 else 63+j-2)   # y-star position j: 0=c,1=c',2..19 -> new
def build_AT(mu,nu,phi,muy,Hxy,Hxpy):
    """Hxy: list of (P, j) edges between (x;P) and X_y position j; Hxpy likewise for x'."""
    A=np.zeros((NT,NT),dtype=np.int64)
    def e(a,b): A[a,b]=A[b,a]=1
    # N[v]
    for i in range(1,23): e(0,i)
    e(1,2)
    for i in range(10): e(3+2*i,4+2*i)
    # vertices: adjacency to N(v)
    xs,xps=1,2
    for P in range(20):
        e(idx_x(P),xs); e(idx_x(P),3+P); e(idx_xp(P),xps); e(idx_xp(P),3+P)
    # X_y: y=3+0 ; position j: Q = x (j=0), x'(j=1), pts j  (j>=2)
    for j in range(2,20):
        e(idx_y(j),3); e(idx_y(j),3+j)
    e(idx_y(0),3); e(idx_y(1),3)         # c=(x;y) adj y, x ; c'=(x';y)
    for P in range(20):
        if mu[P]>P: e(idx_x(P),idx_x(mu[P]))
        if nu[P]>P: e(idx_xp(P),idx_xp(nu[P]))
        e(idx_x(P),idx_xp(phi[P]))
    for j in range(20):
        if muy[j]>j: e(idx_y(j),idx_y(muy[j]))
    for P,j in Hxy: e(idx_x(P),idx_y(j))
    for P,j in Hxpy: e(idx_xp(P),idx_y(j))
    return A
def gram(A): 
    return (np.ones(A.shape,dtype=np.int64)-np.eye(A.shape[0],dtype=np.int64)-2*A)%3
def true_params():
    d=build(0,0); A=d['A']; pts=d['pts']; y=pts[0]
    Xy=[u for u in d['D2'] if A[y,u]]
    # positions
    c=d['star_x'][0]; cp=d['star_xp'][0]
    pos={c:0,cp:1}
    rest=[u for u in Xy if u not in pos]
    # position j>=2 <-> label Q=pts[j] (vertex adjacent to pts[j])
    for u in rest:
        j=[j for j in range(2,20) if A[u,pts[j]]][0]; pos[u]=j
    assert len(pos)==20
    inv={j:u for u,j in pos.items()}
    muy=[None]*20
    for j in range(20):
        for k in range(20):
            if A[inv[j],inv[k]]: muy[j]=k
    sx={d['star_x'][P]:P for P in range(20)}; sxp={d['star_xp'][P]:P for P in range(20)}
    Hxy=[];Hxpy=[]
    for u,j in pos.items():
        for w,P in sx.items():
            if A[u,w] and w!=u and not (w in pos and u in sx and False): Hxy.append((P,j))
        for w,P in sxp.items():
            if A[u,w] and w!=u: Hxpy.append((P,j))
    # remove edges inside X_y that are matching (muy) -- Hxy listed pairs where w in star_x and u in X_y: exclude w in Xy and in pos (internal y-star edges)
    Hxy=[(P,j) for (P,j) in Hxy if idx_x(P) not in (23,) or True]
    return d,muy,pos,inv,sx,sxp
if __name__=='__main__':
    d,muy,pos,inv,sx,sxp=true_params()
    A=d['A']
    # build T vertex list in my indexing and compare directly
    T=[d['v']]+[d['x'],d['xp']]+d['pts']+[d['star_x'][P] for P in range(20)]+[d['star_xp'][P] for P in range(20)]
    new=[None]*18
    for j in range(2,20): new[j-2]=inv[j]
    T+=new
    AT_true=A[np.ix_(T,T)]
    # derive H edges: between X_x vertex (P) and X_y vertex position j, nonmatching, excluding identical vertices
    Hxy=[];Hxpy=[]
    for P in range(20):
        for j in range(20):
            a=idx_x(P);b=idx_y(j)
            if a!=b and AT_true[a,b] and not (b<43 and b>=23): Hxy.append((P,j))
    for P in range(20):
        for j in range(20):
            a=idx_xp(P);b=idx_y(j)
            if a!=b and AT_true[a,b] and not (43<=b<63): Hxpy.append((P,j))
    Ab=build_AT(d['mu'],d['nu'],d['phi'],muy,Hxy,Hxpy)
    print('encoding reproduces true T-adjacency:', (Ab==AT_true).all(), 'diff',int((Ab!=AT_true).sum()))
    print('rank Gram true T (81):',rank_mod(gram(AT_true)))
    print('muy',muy); print('Hxy',Hxy); print('Hxpy',Hxpy)
