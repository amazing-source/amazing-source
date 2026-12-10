import sys; sys.path.insert(0,'/tmp/claude-0/-home-user-amazing-source/49131984-2716-5d69-b23f-43f8edf7279d/scratchpad/explore2/a1-inventory')
from common import *
import math, random
from flint import nmod_mat
exec(open('/tmp/claude-0/-home-user-amazing-source/49131984-2716-5d69-b23f-43f8edf7279d/scratchpad/explore2/a1-inventory/h39.py').read().split("if __name__")[0])
rng2=random.Random(11)
def rm():
    p=list(range(12)); rng2.shuffle(p); m=[0]*12
    for i in range(0,12,2): m[p[i]]=p[i+1]; m[p[i+1]]=p[i]
    return m
rows=Counter()
for t in range(150):
    mu,nu=rm(),rm(); phi=list(range(12)); rng2.shuffle(phi)
    A=H(mu,nu,phi); h=39; I=np.eye(h,dtype=np.int64); J=np.ones((h,h),dtype=np.int64)
    res=[]
    for nm,M in (('A-3I',A-3*I),('A+4I',A+4*I),('G=27I-9A+J',27*I-9*A+J)):
        cp=fm(M).charpoly(); co=[int(cp[i]) for i in range(h+1)]
        m=next(i for i,x in enumerate(co) if x!=0); c=co[m]; k0=h-m
        ev=np.linalg.eigvalsh(M.astype(float)); nz=[e for e in ev if abs(e)>1e-7]
        lg=sum(math.log(abs(e)) for e in nz)/math.log(7)
        rk7=nmod_mat(h,h,[int(x)%7 for x in M.flatten()],7).rank()
        res.append((nm,k0,vp(abs(c),7),round(lg,1),rk7))
    rows[tuple(res)]+=1
for k,v in sorted(rows.items(),key=lambda kv:-kv[1])[:8]:
    print(v,'configs:',k)
