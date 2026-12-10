import numpy as np, sympy as sp, itertools, cmath
from fractions import Fraction
from flint import fmpz_mat
Gm=sp.Matrix(np.load('Gm.npy',allow_pickle=True).tolist()); T=sp.Matrix(np.load('Tt.npy',allow_pickle=True).tolist())
Tt=T.T; I=sp.eye(14); Gi=Gm.inv(); detG=int(Gm.det())
def snf(Mt):
    S=fmpz_mat([[int(x) for x in row] for row in Mt.tolist()]).snf()
    return [int(S[i,i]) for i in range(min(S.nrows(),S.ncols()))]
def prod(l):
    r=1
    for x in l: r*=x
    return r
def subgroup_order(zs):
    Z=sp.Matrix.hstack(Gm,*zs) if zs else Gm
    return detG//prod(snf(Z))
def b(z1,z2): return (z1.T*Gi*z2)[0,0]  # rational, mod 1
exp=120
u=pow(7,-1,exp)
def gauss(sign, lam_shift, p, a):
    # part of D where T=3 (lam_shift: use pi = u*(T^T+4)), p-part
    gens=[]
    for i in range(14):
        z=sp.zeros(14,1); z[i]=1
        w=(Tt+4*I)*z*u        # projection to D_3 part (mod GmZ)
        w=w*(exp//p**a) if False else w*(exp//p)   # kill to p-torsion elementary? exponent of p-part
        gens.append(w)
    return gens
def analyse(pi_mat,p,expo_p,label):
    # elements: pi z, then times (120/p^k) to land in p-part
    cand=[]
    for i in range(14):
        z=sp.zeros(14,1); z[i]=1
        w=pi_mat*z
        cand.append(w*(exp//expo_p))
    # make elementary: multiply by expo_p/p  (p-part here elementary for 3 and 5 ; check order)
    basis=[]; 
    for w in cand:
        w=w*(expo_p//p)
        if subgroup_order(basis+[w])>subgroup_order(basis): basis.append(w)
    k=len(basis); order=subgroup_order(basis)
    print(label,'p=%d rank %d order %d (p^k=%d)'%(p,k,order,p**k))
    # Gram over F_p
    Gp=[[ (int((b(basis[i],basis[j])*p)) % p) if (b(basis[i],basis[j])*p).is_integer else None for j in range(k)] for i in range(k)]
    assert all(x is not None for r in Gp for x in r)
    Gp=np.array(Gp)
    inv2=pow(2,-1,p)
    tot=0
    for c in itertools.product(range(p),repeat=k):
        c=np.array(c); val=int(c@Gp@c)%p
        tot+=cmath.exp(2j*cmath.pi*inv2*val/p)
    tot/=p**(k/2)
    detc=int(round(float(np.linalg.det(Gp.astype(float)))))%p
    print('   Gauss sum (form of Lambda, normalized)=',np.round(tot,6),' det class mod p',detc, 'Legendre',pow(detc,(p-1)//2,p) if detc else 0)
    return tot
pi3=(Tt+4*I)*u      # acts as identity on D_3, zero on D_-4
res={}
for p,ex in ((3,3),(5,5)):
    res[p]=analyse(pi3,p,ex,'D_3')
# Gauss of L_3 odd part = conj (V = -Lambda)
G35=np.conj(res[3]*res[5])
print('Gamma_{3,5}(L_3) =',np.round(G35,6))
print('need Gamma_7(L_3)=conj => i^m*eps_3 =',np.round(np.conj(G35),6))
