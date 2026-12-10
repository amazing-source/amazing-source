import sys; sys.path.insert(0,'/tmp/claude-0/-home-user-amazing-source/49131984-2716-5d69-b23f-43f8edf7279d/scratchpad/explore2/a1-inventory')
from common import *
import math, random, itertools
from fractions import Fraction
from math import comb, isqrt
def setup(A):
    n=A.shape[0]; k=int(A[0].sum()); I=np.eye(n,dtype=np.int64)
    ev=np.linalg.eigvalsh(A.astype(float)); r=int(round(sorted(set(np.round(ev,6)))[-2])); s=int(round(min(ev)))
    Nn=(A-r*I)@(A-k*I); D=(s-r)*(s-k)
    return n,k,r,s,Nn,D
def detM(M,U):
    sub=M[np.ix_(U,U)]
    return int(fm(sub).det())
# Paley9: exhaustive
A=paley9(); n,k,r,s,Nn,D=setup(A); dim=4; detLs=81
tot=Fraction(0); nb=0; ps=Counter()
for U in itertools.combinations(range(n),dim):
    d=Fraction(detM(Nn,list(U))*detLs, D**dim)
    assert d.denominator==1 and isqrt(int(d))**2==int(d)
    tot+=d; nb+= d!=0; ps[int(d)]+=1
print('Paley9: sum_U p_U^2 =',tot,'(det L_s=81); #bases',nb,'of',comb(9,4),'; p^2 distribution',dict(ps))
# BvLS: sampling
A=bvls_A(); n,k,r,s,Nn,D=setup(A); dim=110
rng=random.Random(3); out=[]
N3=3
for t in range(60):
    U=sorted(rng.sample(range(n),dim))
    d=detM(Nn,U)*3**169
    q,rem=divmod(d,D**dim)
    out.append((q,rem))
nz=[q for q,rem in out if q]
print('BvLS: all integer?',all(rem==0 for q,rem in out),' nonzero fraction',len(nz),'/',len(out))
sq=[isqrt(q)**2==q for q in nz]; print(' perfect squares?',all(sq))
lg=[math.log(q,3) for q in nz]
print(' log3 p_U^2: min %.1f median %.1f max %.1f; log3 mean(p^2) = %.1f'%(min(lg),sorted(lg)[len(lg)//2],max(lg), math.log(sum(nz)/len(nz),3)))
lc=math.lgamma(244)-math.lgamma(111)-math.lgamma(134)
print(' predicted log3 E[p^2] = log3(det L_s / C(243,110)) = %.2f'%((169*math.log(3)-lc)/math.log(3)))
