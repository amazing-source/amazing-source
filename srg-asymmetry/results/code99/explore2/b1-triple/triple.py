"""Triple configuration: line pair (x,x') + star X_y.  Independent Python builder / checker / Gram.
File format (one triple per line, 89 ints):
  mu[12] nu[12] phi[12]  y  rho[12]  (e1 e2 f1 f2)*10
 points 0..11, P'=P^1, line of P = P//2; x,x' are the two other points of the line through v.
 y = point of the third star. T = [x, x'] + [points not in {y,y^1} ascending] indexes rho (rho[i] = index into T of partner).
 Q-list = points not in {y,y^1} ascending (10 of them); the i-th group (e1 e2 f1 f2) belongs to Y_Q, Q = Qlist[i]:
   e1,e2 = the two neighbours of Y_Q in X_x (points S meaning vertex (x;S)), f1,f2 likewise in X_x'.
 Vertex indices: 0..11 (x;P); 12..23 (x';P); 24..33 Y_Q (i-th Q).  (x;y)=index y, (x';y)=12+y are in X_y too.
"""
import numpy as np, itertools
P7=7
def md(a): return a%7
# point labels: x=(0,0), x'=(0,1), P -> (P//2+1, P%2)
def pt(p): return (p//2+1, p%2) if p>=0 else (0, -p-1)   # x = -1 , x' = -2
X,XP=-1,-2
def pval(l1,l2):
    s=4
    for a in l1:
        for b in l2:
            pa,pb=pt(a),pt(b)
            if pa[0]==pb[0]: s+=4+2*((1 if pa[1]==0 else -1)*(1 if pb[1]==0 else -1))
    return s%7
def parse(line):
    v=[int(t) for t in line.split()]
    if len(v)==90: v=v[1:]
    assert len(v)==89
    mu,nu,phi=v[0:12],v[12:24],v[24:36]; y=v[36]; rho=v[37:49]; cross=[v[49+4*i:53+4*i] for i in range(10)]
    return mu,nu,phi,y,rho,cross
def build(cfg):
    mu,nu,phi,y,rho,cross=cfg
    Ql=[p for p in range(12) if p//2!=y//2]
    T=[X,XP]+Ql
    labels=[(X,P) for P in range(12)]+[(XP,P) for P in range(12)]+[(y,Q) for Q in Ql]
    n=34; A=np.zeros((n,n),dtype=np.int64)
    def ed(a,b): A[a,b]=A[b,a]=1
    for P in range(12):
        ed(P,mu[P]); ed(12+P,12+nu[P]); ed(P,12+phi[P])
    # X_y: members (y;x)=index y, (y;x')=12+y, Y_Q = 24+i
    def idx(t):  # T index -> vertex index
        if t==0: return y
        if t==1: return 12+y
        return 24+t-2
    for t in range(12): ed(idx(t),idx(rho[t]))
    for i in range(10):
        e1,e2,f1,f2=cross[i]
        ed(24+i,e1);ed(24+i,e2);ed(24+i,12+f1);ed(24+i,12+f2)
    return labels,A,Ql,T
def gram(labels,A):
    n=len(labels); G=np.zeros((n,n),dtype=np.int64)
    for i in range(n):
        for j in range(n):
            G[i,j]=5 if i==j else md(1-2*A[i,j]-pval(labels[i],labels[j]))
    return G
def rank7(M):
    M=np.array(M)%7; r=0; rows,cols=M.shape; inv=[0,1,4,5,2,3,6]
    for c in range(cols):
        p=None
        for i in range(r,rows):
            if M[i,c]: p=i;break
        if p is None: continue
        M[[r,p]]=M[[p,r]]; M[r]=M[r]*inv[M[r,c]]%7
        for i in range(rows):
            if i!=r and M[i,c]: M[i]=(M[i]-M[i,c]*M[r])%7
        r+=1
    return r
def nullspace7(M):
    M=np.array(M)%7; rows,cols=M.shape; r=0; piv=[]; inv=[0,1,4,5,2,3,6]
    for c in range(cols):
        p=None
        for i in range(r,rows):
            if M[i,c]: p=i;break
        if p is None: continue
        M[[r,p]]=M[[p,r]]; M[r]=M[r]*inv[M[r,c]]%7
        for i in range(rows):
            if i!=r and M[i,c]: M[i]=(M[i]-M[i,c]*M[r])%7
        piv.append(c); r+=1
    out=[]
    for fc in range(cols):
        if fc in piv: continue
        v=np.zeros(cols,dtype=np.int64); v[fc]=1
        for i,pc in enumerate(piv): v[pc]=(-M[i,fc])%7
        out.append(v)
    return out
def legal(cfg):
    """independent legality: lambda/mu upper bounds inside S, exactness for x,x',y,v; plus rho/e consistency."""
    mu,nu,phi,y,rho,cross=cfg
    labels,A,Ql,T=build(cfg)
    # full graph on S: v, 14 points, 34 vertices
    # indices: 0=v, 1=x,2=x',3..14 = P0..P11, 15.. = 34 verts
    N=1+14+34; H=np.zeros((N,N),dtype=np.int64)
    def pi(p): return 1 if p==X else 2 if p==XP else 3+p
    for p in range(14): H[0,1+p]=H[1+p,0]=1
    H[1,2]=H[2,1]=1
    for P in range(0,12,2): H[3+P,3+P+1]=H[3+P+1,3+P]=1
    for k,(a,b) in enumerate(labels):
        H[15+k,pi(a)]=H[pi(a),15+k]=1; H[15+k,pi(b)]=H[pi(b),15+k]=1
    H[15:,15:]=A
    # check: y vertex = point pi(y)
    C=H@H
    full=[0,1,2,pi(y)]
    bad=[]
    for a in range(N):
        for b in range(a+1,N):
            lim=1 if H[a,b] else 2
            if C[a,b]>lim: bad.append(('L1',a,b))
            if (a in full or b in full) and C[a,b]!=lim:
                # exactness holds if neighbourhood of the full vertex is inside S and b in S
                bad.append(('L2',a,b,C[a,b]))
    deg=H.sum(1)
    for a in range(N):
        if deg[a]>14: bad.append(('deg',a))
    for a in full:
        if deg[a]!=(14 if a!=pi(y) else 14): bad.append(('degfull',a,deg[a]))
    return bad
def corank_stats(cfg):
    labels,A,Ql,T=build(cfg); G=gram(labels,A)
    return rank7(G), rank7(G[:24,:24])
