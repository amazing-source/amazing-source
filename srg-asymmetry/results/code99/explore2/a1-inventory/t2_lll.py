import sys; sys.path.insert(0,'/tmp/claude-0/-home-user-amazing-source/49131984-2716-5d69-b23f-43f8edf7279d/scratchpad/explore2/a1-inventory')
from common import *
import math
from flint import fmpz_mat
def kernel_lll(M, c=10**4):
    n=M.shape[1]; m=M.shape[0]
    rows=[]
    for i in range(n):
        r=[0]*n; r[i]=1
        rows += r + [c*int(M[j,i]) for j in range(m)]
    B=fmpz_mat(n, n+m, rows)
    R=B.lll()
    out=[]
    for i in range(R.nrows()):
        tail=[int(R[i,n+j]) for j in range(m)]
        if not any(tail): out.append([int(R[i,j]) for j in range(n)])
    return np.array(out,dtype=object)
for name,A in [('Paley9',paley9()),('BvLS243',bvls_A())]:
    n=A.shape[0]; I=np.eye(n,dtype=np.int64)
    ev=np.linalg.eigvalsh(A.astype(float)); r=int(round(sorted(set(np.round(ev,6)))[-2])); s=int(round(min(ev)))
    for nm,lam in [('L_s (A=%d)'%s,s),('L_r (A=%d)'%r,r)]:
        B=kernel_lll(A-lam*I)
        k=B.shape[0]
        G=np.array([[sum(int(a)*int(b) for a,b in zip(B[i],B[j])) for j in range(k)] for i in range(k)],dtype=object)
        d=int(fmpz_mat(k,k,[int(x) for x in G.flatten()]).det())
        norms=[int(G[i,i]) for i in range(k)]
        lg=sum(math.log(x) for x in norms)/k
        print(name,nm,'rank',k,'det=3^%.3f'%(math.log(d)/math.log(3)),'det^(1/k)=%.3f'%math.exp(math.log(d)/k),
              'LLL norms min/geo-mean/max: %d / %.2f / %d'%(min(norms),math.exp(lg),max(norms)))
    # explicit vectors (A-rI)(e_u-e_w)
    k_=int(A[0].sum())
    for nm,Mx in [('(A-rI)(e_u-e_w) [kills L_r, lands L_s]',A-r*I)]:
        u=0; adj=[w for w in range(1,n) if A[0,w]]; non=[w for w in range(1,n) if not A[0,w]]
        for lab,w in (('adj',adj[0]),('nonadj',non[0])):
            x=Mx[:,u]-Mx[:,w]; print('  ',nm,lab,'norm^2',int((x*x).sum()))
