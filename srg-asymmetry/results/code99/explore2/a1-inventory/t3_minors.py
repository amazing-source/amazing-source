import sys; sys.path.insert(0,'/tmp/claude-0/-home-user-amazing-source/49131984-2716-5d69-b23f-43f8edf7279d/scratchpad/explore2/a1-inventory')
from common import *
import math, random
A=bvls_A(); n=243; I=np.eye(n,dtype=np.int64); p=3; s=-5; r=4
d=[x for x in snf_diag(A-s*I) if x]          # nonzero invariant factors of A+5I
vals=sorted(vp(x,p) for x in d); print('Smith valuations of A+5I (nonzero) count',len(vals),Counter(vals))
cum=[0]
for v in vals: cum.append(cum[-1]+v)
rng=random.Random(1)
for h in (150,180,210,243):
    for trial in range(2):
        X=sorted(rng.sample(range(n),h)) if h<243 else list(range(n))
        M=(A-s*I)[np.ix_(X,X)]
        ev=np.linalg.eigvalsh(M.astype(float))
        nz=[e for e in ev if abs(e)>1e-6]; m=h-len(nz)
        cp=fm(M).charpoly()   # coefficients low->high
        co=[int(cp[i]) for i in range(h+1)]
        c=next(x for x in co if x!=0)
        k0=len(nz)
        lg=sum(math.log(abs(e)) for e in nz)/math.log(p)
        print('h=%d nullity(-5)=%d k0=%d  v3(e_k0)=%d  Smith-lower-bound=%d  log3|e_k0| (spectral)=%.1f  log3|c|=%.1f  max|ev|=%.2f'%(h,m,k0,vp(abs(c),p),cum[min(k0,len(vals))],lg,math.log(abs(c))/math.log(p),max(nz)))
