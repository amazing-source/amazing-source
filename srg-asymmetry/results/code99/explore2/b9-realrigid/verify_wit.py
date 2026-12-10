import sys; sys.path.insert(0,'.')
from val_mat import *
import flint
from flint import fmpz_mat, fmpq_mat
def exact_ranks(H):
    out=[]
    for w in (0,1):
        K=(27*np.eye(49,dtype=int)-9*H+np.ones((49,49),dtype=int)) if w==0 else (44*np.eye(49,dtype=int)+11*H-2*np.ones((49,49),dtype=int))
        M=fmpz_mat(K.tolist()); rk=M.rank()
        # exact PSD via all leading... use charpoly roots? use numpy for sign + exact rank; plus exact LDL test with fractions
        from fractions import Fraction
        a=[[Fraction(int(K[i,j])) for j in range(49)] for i in range(49)]
        psd=True
        for k in range(49):
            if a[k][k]<0: psd=False;break
            if a[k][k]==0:
                if any(a[k][j]!=0 for j in range(k,49)): psd=False;break
                continue
            for i in range(k+1,49):
                if a[i][k]!=0:
                    f=a[i][k]/a[k][k]
                    for j in range(k,49): a[i][j]-=f*a[k][j]
        out.append((psd,rk))
    return out
if __name__=="__main__":
    for l in sys.stdin:
        if not l.startswith('WIT'): continue
        cfg=triple.parse(l[3:]); H=full49(cfg)
        print("legal violations:",triple.legal(cfg)[:3])
        print("exact (PSD,rank) s,r:",exact_ranks(H)); n=npcheck(H); print("numpy",n)
