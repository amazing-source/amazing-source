import sys; sys.path.insert(0,'.')
import pickle, time
from hamlp import build_and_solve
d=pickle.load(open('bv_forced.pkl','rb'))
LA=dict(d['LA']); LA[243]=2
for g in (66,):
    for name,la,lb in (('forced',LA,d['F']),):
        t=time.time(); r=build_and_solve(3,243,g,LA=la,LB=lb,couple=True,only_wt_mult=3)
        print(g,name,r[0],round(time.time()-t,1),flush=True)
