import sys; sys.path.insert(0,'.')
from t4 import solve
import time
for n,lam,B in ((16,-5,2),(16,4,2)):
    t=time.time(); r=solve(n,lam,B,200,deg=22); print('n',n,'lam',lam,'B',B,r[0],r[1],r[2],'t',round(time.time()-t,1),flush=True)
