# Combinatorial prediction of det of local eigenlattices for arbitrary number of lines L (L=7: 99-graph; L=11: BvLS), (r,s) given
import sys, numpy as np, sympy as sp
from flint import fmpz_mat
from collections import Counter
def fac(n):
    out={};p=2
    while n>1 and p*p<=n:
        while n%p==0: out[p]=out.get(p,0)+1; n//=p
        p+=1
    if n>1: out[n]=out.get(n,0)+1
    return out
def run(L,r,s):
    k=2*L; pts=range(k)
    labels=[(a,b) for a in pts for b in pts if a<b and a//2!=b//2]
    M=np.zeros((len(labels),k),dtype=object)
    for i,(a,b) in enumerate(labels): M[i,a]=1;M[i,b]=1
    B=np.zeros((k,k),dtype=object)
    for j in range(L): B[2*j,2*j+1]=B[2*j+1,2*j]=1
    C=sp.Matrix((np.ones((k,k),dtype=object)-B-np.eye(k,dtype=object)).tolist())
    def zkernel(Mat):
        rr,c=Mat.shape; K=10**6
        big=np.hstack([K*Mat.T,np.eye(c,dtype=object)])
        Lm=fmpz_mat(big.tolist()).lll(); out=[]
        for i in range(Lm.nrows()):
            row=[int(Lm[i,j]) for j in range(Lm.ncols())]
            if all(x==0 for x in row[:rr]): out.append(row[r*0+rr:] if False else row[rr:])
        return np.array(out,dtype=object)
    Vb=zkernel(M.T); Lb=zkernel(Vb)
    Lm=fmpz_mat(Lb.tolist()); Gm=sp.Matrix([[int(x) for x in row] for row in (Lm*Lm.transpose()).tolist()])
    Ls=sp.Matrix(Lb.tolist()); Mq=sp.Matrix(M.tolist())
    Cm=sp.Matrix.hstack(*[(Mq.T*Mq).inv()*(Mq.T*Ls[i,:].T) for i in range(k)])
    T=Cm.inv()*C*Cm
    assert all(x.is_integer for x in T)
    Tt=T.T; I=sp.eye(k)
    def snf(Mt):
        S=fmpz_mat([[int(x) for x in row] for row in Mt.tolist()]).snf(); return [int(S[i,i]) for i in range(min(S.nrows(),S.ncols()))]
    detG=int(Gm.det())
    print('L=%d  det V = det Lambda = %d = %s'%(L,detG,fac(detG)))
    chk=Gm.inv()*(Tt-r*I)*(Tt-s*I)
    print('  (T-r)(T-s) kills disc group:',all(x.is_integer for x in chk))
    for lam in (r,s):
        inv=snf(sp.Matrix.hstack(Gm,Tt-lam*I)); o=1
        for x in inv: o*=x
        print('  |ker(T-%d)| on disc = %d = %s'%(lam,o,fac(o)))
run(7,3,-4)
run(11,4,-5)
