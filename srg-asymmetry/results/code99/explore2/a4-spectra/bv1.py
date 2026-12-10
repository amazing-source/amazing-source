import sys, numpy as np, collections
sys.path.insert(0,'/home/user/amazing-source/srg-asymmetry/scripts')
from three_seven_243 import bvls
from flint import fmpz_mat, fmpq_mat
A=bvls().astype(np.int64); n=len(A); k=22; r,s=4,-5
v=0; Nv=[u for u in range(n) if A[v,u]]; D2=[u for u in range(n) if u!=v and not A[v,u]]
idx={u:i for i,u in enumerate(D2)}; A2=A[np.ix_(D2,D2)]
M=np.array([[A[P,u] for P in Nv] for u in D2])
B=np.array([[A[P,Q] for Q in Nv] for P in Nv])
I=np.eye(k,dtype=np.int64); J=np.ones((k,k),dtype=np.int64)
print("D2",len(D2),"A2 deg",set(A2.sum(1)),"row sums M",set(M.sum(1)),"B matching",set(B.sum(1)))
print("A2 M = M(J-I-B):",(A2@M==M@(J-I-B)).all(), " MtM = 19I+J-B:",(M.T@M==19*I+J-B).all())
ev=np.round(np.linalg.eigvalsh(A2.astype(float)),6); print("spec A2",sorted(collections.Counter(ev).items()))
n2=len(D2); I2=np.eye(n2,dtype=np.int64)
def Efull(c): return A2+5*I2+c*(M@M.T)+M@B@M.T
for c in (4,):
    E=Efull(c); ev=np.round(np.linalg.eigvalsh(E.astype(float)),6)
    print("E_full c=",c,sorted(collections.Counter(ev).items()))
# U-spectrum of E: 225,93,65 ; V: 9,0
def snf_diag(Mx):
    S=fmpz_mat(Mx.tolist()).snf(); d=[int(S[i,i]) for i in range(min(S.nrows(),S.ncols()))]
    return d
def vp(x,p):
    if x==0: return 'inf'
    c=0
    while x%p==0: x//=p; c+=1
    return c
def p_profile(d,p): return sorted(collections.Counter(vp(x,p) for x in d).items(), key=lambda t:(t[0]=='inf',t[0]))
# lattice V∩Z^n2 via HNF of [M | I]
Mi=fmpz_mat(np.hstack([M,I2]).tolist()); H=Mi.hnf()
rows=[]
for i in range(H.nrows()):
    row=[int(H[i,j]) for j in range(H.ncols())]
    if all(x==0 for x in row[:k]) and any(row[k:]): rows.append(row[k:])
Y=np.array(rows,dtype=object); print("dim V lattice",len(rows))
Yf=fmpz_mat(Y.tolist())
G=Yf*Yf.transpose(); print("check Y M =0:",(np.array(Y.tolist(),dtype=object).dot(M.astype(object))==0).all())
Gq=fmpq_mat(G)
def restrict(F):
    FY=Yf*fmpz_mat(F.tolist()).transpose()  # rows: (F y_i) as vectors  (F symmetric)
    # coordinates: F y_i = sum_j C_ij y_j ; C = (FY) Y^T G^-1
    C=fmpq_mat(FY*Yf.transpose())*Gq.inv()
    Ci=[[C[i,j] for j in range(C.ncols())] for i in range(C.nrows())]
    assert all(x.q==1 for row in Ci for x in row)
    return np.array([[int(x.p) for x in row] for row in Ci],dtype=object)
N0=A2+5*I2
CN=restrict(N0)
d=snf_diag(CN)
print("N on V lattice: 3-adic valuations of SNF",p_profile(d,3)," full SNF counter",sorted(collections.Counter(d).items())[:12])
print("det V lattice",G.det(), )
# E_full on V = N ; on whole Z^n2:
dE=snf_diag(Efull(4)); print("E_full on Z^220 SNF 3-profile",p_profile(dE,3),"7?",p_profile(dE,2)[:3])
# eigenlattices
def kerlat(F):
    Mi=fmpz_mat(np.hstack([F,I2]).tolist()); H=Mi.hnf(); rows=[]
    for i in range(H.nrows()):
        row=[int(H[i,j]) for j in range(H.ncols())]
        if all(x==0 for x in row[:n2]) and any(row[n2:]): rows.append(row[n2:])
    return rows
for lam,name in ((4,'K (ev 4)'),(-5,"K' (ev -5)")):
    R=kerlat(A2-lam*I2); Rm=fmpz_mat(R); Gm=Rm*Rm.transpose(); dt=int(Gm.det())
    f={}; x=dt
    for pr in (2,3,5,7,11,13): 
        c=0
        while x%pr==0: x//=pr; c+=1
        if c: f[pr]=c
    print(name,"rank",len(R),"det factors",f,"cofactor",x)
    L=Rm.lll(); Ll=[[int(L[i,j]) for j in range(L.ncols())] for i in range(L.nrows())]
    nr=sorted(sum(a*a for a in row) for row in Ll); print("  LLL norms min/median/max",nr[0],nr[len(nr)//2],nr[-1])
np.save('bv_data.npy',dict(A2=A2,M=M,B=B),allow_pickle=True)
