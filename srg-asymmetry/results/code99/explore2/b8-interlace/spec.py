import numpy as np, json, sys
from flint import fmpz_mat
def rank_int(A,c):
    n=len(A); M=fmpz_mat(n,n,[int(A[i][j])+(c if i==j else 0) for i in range(n) for j in range(n)]); return M.rank()
def prof(A):
    A=np.array(A,dtype=int); n=len(A); ev=np.linalg.eigvalsh(A)
    return dict(h=n,m3=n-rank_int(A,-3),mm4=n-rank_int(A,4),l2=ev[-2],lmin=ev[0],ngt3=int((ev>3+1e-7).sum()),nlt4=int((ev<-4-1e-7).sum()),
                rk7=int(__import__('flint').nmod_mat(n,n,[int(A[i][j])+(4 if i==j else 0) for i in range(n) for j in range(n)],7).rank()))
if __name__=='__main__':
    for l in open(sys.argv[1]):
        d=json.loads(l); A=[[int(c) for c in r] for r in d['A']]
        print(prof(A), 'edges',sum(map(sum,A))//2)
