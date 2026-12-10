import sys; sys.path.insert(0,'.')
from t4 import solve
import time
for n,lam,B,cap in ((11,3,3,11),(13,-4,3,13)):
    t=time.time(); r=solve(n,lam,B,250,normcap=cap); print('n',n,'lam',lam,'B',B,'cap',cap,r[0],r[1],'t',round(time.time()-t,1),flush=True)
