import sys; sys.path.insert(0,'.')
from lat import *
from collections import Counter
from three_seven_243 import bvls
A=bvls()
for name,f in (('L_s(-5) global','bvls_Ls.npy'),('L_r(4) global','bvls_Lr.npy'),('local V∩ker(A2+5)','bvls_loc_m5.npy'),('local V∩ker(A2-4)','bvls_loc_4.npy')):
    B=np.load(f).astype(object)
    # deeper reduction: lll with delta 0.99
    B=tonp(tomat(B).lll(delta=0.999,eta=0.51))
    nr=[int(sum(x*x for x in r)) for r in B]
    c=Counter(nr)
    m=min(nr); print(name,'rank',len(B),'norm histogram (LLL basis, lowest):',sorted(c.items())[:5])
    for i in range(len(B)):
        if nr[i]==m:
            r=B[i]; print('   short vec: support',sum(1 for x in r if x),'entries',dict(Counter(int(x) for x in r if x)));break
