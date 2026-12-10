import sys, math, numpy as np
from flint import fmpz_mat, fmpq_mat
def adjH(mu,nu,phi):
    A=np.zeros((39,39),dtype=int)
    def e(a,b): A[a,b]=A[b,a]=1
    e(0,1);e(0,2);e(1,2)
    for P in range(12):
        e(0,3+P);e(3+P,3+(P^1));e(1,15+P);e(2,27+P);e(3+P,15+P);e(3+P,27+P)
        e(15+P,15+mu[P]);e(27+P,27+nu[P]);e(15+P,27+phi[P])
    return A
def den(mu,nu,phi,which=0):
    A=adjH(mu,nu,phi); K=(27*np.eye(39,dtype=int)-9*A+np.ones((39,39),dtype=int)) if which==0 else (44*np.eye(39,dtype=int)+11*A-2*np.ones((39,39),dtype=int))
    Q=fmpq_mat(fmpz_mat(K.tolist())); R,rk=Q.rref(); piv=[]
    for i in range(rk):
        for j in range(39):
            if R[i,j]!=0: piv.append(j);break
    B=fmpz_mat([[int(K[i,j]) for j in piv] for i in piv])
    det=abs(int(B.det())); 
    Bi=fmpq_mat(B).inv(); L=1
    for i in range(len(piv)):
        for j in range(len(piv)):
            L=L*int(Bi[i,j].q)//math.gcd(L,int(Bi[i,j].q))
    return rk,det,L
if __name__=="__main__":
    f=sys.argv[1]; N=int(sys.argv[2])
    for l in list(open(f))[:N]:
        v=list(map(int,l.split()))[-36:]
        r,d,L=den(v[:12],v[12:24],v[24:]); r2,d2,L2=den(v[:12],v[12:24],v[24:],1)
        print(r,"s: det %d lcm %d (%.1e) | r: det %d lcm %d"%(d,L,L,d2,L2))
