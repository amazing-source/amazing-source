import sys; sys.path.insert(0,'.')
import time
from hamlp import build_and_solve
from conway_forced import forced, hamming
A,F=forced(); LA=hamming(A); LB=hamming(F)
tests=[('forced words + coupling',LA,LB,True)]
for g in [36,34,38,40,42]:
    row=[]
    for name,la,lb,cp in tests:
        t=time.time(); r=build_and_solve(7,99,g,LA=la,LB=lb,couple=cp)
        row.append((r[0].split('(')[0],round(time.time()-t,1)))
    print(g,row,flush=True)
