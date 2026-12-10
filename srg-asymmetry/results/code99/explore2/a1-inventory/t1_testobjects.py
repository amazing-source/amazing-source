import sys; sys.path.insert(0,'/tmp/claude-0/-home-user-amazing-source/49131984-2716-5d69-b23f-43f8edf7279d/scratchpad/explore2/a1-inventory')
from common import *
import sympy
for name,A,p in [('Paley9',paley9(),3),('BvLS243',bvls_A(),3)]:
    n=A.shape[0]; k=int(A[0].sum()); I=np.eye(n,dtype=np.int64); J=np.ones((n,n),dtype=np.int64)
    ev=np.linalg.eigvalsh(A.astype(float)); r=int(round(sorted(set(np.round(ev,6)))[-2])); s=int(round(min(ev)))
    q=r-s
    S=J-I-2*A
    print('==',name,'n',n,'k',k,'r',r,'s',s,'q',q)
    ds=snf_diag(S); print(' Smith S at p=%d:'%p, pdist(ds,p), ' full:', Counter(ds))
    for nm,M in [('A-rI',A-r*I),('A-sI',A-s*I),('A-sI+J',A-s*I+J)]:
        d=snf_diag(M); print(' Smith',nm,Counter(d))
    Ls,ns=sat_det_sq(A-s*I); Lr,nr=sat_det_sq(A-r*I)
    print(' L_s rank',ns,'det^2',Ls,' L_r rank',nr,'det^2',Lr)
    # T = S+qI  
    T=S+q*I
    print(' T diag',T[0,0],'eig distinct',sorted(set(np.round(np.linalg.eigvalsh(T.astype(float)),4))))
    # lattice Z^n/ker T with form T: det = pdet(T)/det(L_r)
