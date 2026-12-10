import sys; sys.path.insert(0,'.')
from lat import *
from three_seven_243 import bvls
def paley9():
    A=np.zeros((9,9),dtype=np.int64)
    for a in range(9):
        for b in range(9):
            if a!=b and (a//3==b//3 or a%3==b%3): A[a,b]=1
    return A
def glob(name,A,r,s):
    n=len(A); I=np.eye(n,dtype=np.int64)
    Lr=kernel_sat(A-r*I); Ls=kernel_sat(A-s*I)
    print('==',name,'global')
    Br=info('L_r (eig %d)'%r,Lr); Bs=info('L_s (eig %d)'%s,Ls)
    return Br,Bs
def local(name,A,r,s,v=0):
    n=len(A); Nv=[u for u in range(n) if A[v,u]]
    D2=[u for u in range(n) if u!=v and not A[v,u]]; idx={u:i for i,u in enumerate(D2)}
    A2=A[np.ix_(D2,D2)]; M=np.zeros((len(D2),len(Nv)),dtype=np.int64)
    for j,P in enumerate(Nv):
        for u in D2:
            if A[P,u]: M[idx[u],j]=1
    print('==',name,'local, |D2|=',len(D2),'stars',len(Nv))
    Vb=kernel_sat(M.T); info('V = ker M^T',Vb)
    I=np.eye(len(D2),dtype=np.int64)
    # eigenlattices inside Z^D2 intersect V: kernel of [M^T; A2-rI]
    out=[]
    for e in (r,s):
        K=np.vstack([M.T,A2-e*I]); B=kernel_sat(K); out.append(info('V∩ker(A2-%d)'%e,B))
    return A2,M,out
for name,A,r,s in (('Paley9',paley9(),1,-2),):
    glob(name,A,r,s)
    # Paley(9): lambda=1,mu=2,k=4, r=1,s=-2; local: 4 lines? k=4 -> 2 lines
    local(name,A,r,s)
A=bvls()
Br,Bs=glob('BvLS',A,4,-5)
A2,M,out=local('BvLS',A,4,-5)
np.save('bvls_Ls.npy',Bs.astype(np.int64)); np.save('bvls_Lr.npy',Br.astype(np.int64))
np.save('bvls_loc_m5.npy',out[1].astype(np.int64)); np.save('bvls_loc_4.npy',out[0].astype(np.int64))
