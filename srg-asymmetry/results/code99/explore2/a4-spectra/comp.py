import sys, numpy as np, collections, itertools, random
from flint import fmpz_mat
def snf_diag(Mx):
    S=fmpz_mat([[int(x) for x in r] for r in Mx.tolist()]).snf(); return [int(S[i,i]) for i in range(min(S.nrows(),S.ncols()))]
def vp(x,p):
    if x==0: return 99
    c=0
    while x%p==0: x//=p; c+=1
    return c
def prof(d,p): return dict(sorted(collections.Counter(vp(x,p) for x in d if x!=0).items()))
def stats(E,theta,tol=1e-7):
    ev=np.linalg.eigvalsh(E.astype(float)); 
    return dict(n=len(E),above=int((ev>theta+tol).sum()),mult_theta=int((abs(ev-theta)<tol).sum()),mult0=int((abs(ev)<tol).sum()),neg=int((ev<-tol).sum()),emax=round(ev[-1],2),emin=round(ev[0],3))
def build_E(A2,M,B,c,negs):  # E = A2 + (-s) I + c MM^T + M B M^T
    n=len(A2); return A2+negs*np.eye(n,dtype=np.int64)+c*(M@M.T)+M@B@M.T
def run(name,A2,M,B,c,negs,theta,p,k,Xs):
    E=build_E(A2,M,B,c,negs)
    print("==",name,"full E spectrum:",dict(collections.Counter(np.round(np.linalg.eigvalsh(E.astype(float)),4))))
    for label,X in Xs:
        EX=E[np.ix_(X,X)]; st=stats(EX,theta); Q=EX-theta*np.eye(len(X),dtype=np.int64)
        d=snf_diag(EX); dq=snf_diag(Q); rho=sum(1 for x in dq if x)
        print(label,st,"| E_X: p-SNF",prof(d,p),"| Q_X rank",rho,"p-SNF",prof(dq,p))
def lines_of(Nv,A): 
    seen=set(); L=[]
    for i,P in enumerate(range(len(Nv))):
        pass
def stars_union(M,pts):
    return sorted(set(np.nonzero(M[:,list(pts)].sum(1))[0].tolist()))
if __name__=="__main__":
    which=sys.argv[1]
    if which=="bv":
        d=np.load('bv_data.npy',allow_pickle=True).item(); A2,M,B=d['A2'],d['M'],d['B']
        k=22; line=[(i,int(np.nonzero(B[i])[0][0])) for i in range(k) if i<np.nonzero(B[i])[0][0]]
        Xs=[]
        for j in (1,2,3,4,5,6):
            pts=[p for l in line[:j] for p in l]; Xs.append((f"{j} lines",stars_union(M,pts)))
        pts=[line[0][0]]; Xs.insert(0,("1 star",stars_union(M,pts)))
        pts=[line[0][0],line[1][0]]; Xs.insert(1,("2 stars diff lines",stars_union(M,pts)))
        run("BvLS c=4 theta=9 p=3",A2,M,B,4,5,9,3,k,Xs)
    else:
        n=7;V=list(itertools.product(range(3),repeat=n))
        def nb(v):
            for i in range(n):
                for b in (1,2):
                    w=list(v);w[i]=(w[i]+b)%3;yield tuple(w)
        zero=(0,)*n; Nv=[w for w in nb(zero)]; D2=[v for v in V if sum(1 for a in v if a)==2]
        idx={v:i for i,v in enumerate(D2)}; A2=np.zeros((84,84),dtype=np.int64)
        for v in D2:
            for w in nb(v):
                if w in idx: A2[idx[v],idx[w]]=1
        M=np.array([[1 if (u in set(nb(P))) else 0 for P in Nv] for u in D2])
        B=np.array([[1 if (P!=Q and P.index(next(a for a in P if a))==Q.index(next(a for a in Q if a))) else 0 for Q in Nv] for P in Nv])
        line=[(i,int(np.nonzero(B[i])[0][0])) for i in range(14) if i<np.nonzero(B[i])[0][0]]
        print("deg A2",set(A2.sum(1)),"A2M=M(J-I-B)?",(A2@M==M@(np.ones((14,14),dtype=np.int64)-np.eye(14,dtype=np.int64)-B)).all())
        Xs=[("2 stars same line",stars_union(M,line[0])),("4 stars",stars_union(M,[p for l in line[:2] for p in l])),("6 stars",stars_union(M,[p for l in line[:3] for p in l])),("8 stars",stars_union(M,[p for l in line[:4] for p in l])),("10 stars",stars_union(M,[p for l in line[:5] for p in l]))]
        run("H(7,3) ball c=3 theta=7 p=7",A2,M,B,3,4,7,7,14,Xs)
