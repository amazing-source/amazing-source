import sys; sys.path.insert(0,'.')
import time
from hamlp import build_and_solve
from conway_forced import forced, hamming
A,F=forced(); LA=hamming(A); LB=hamming(F)
g=36
for key,side in ((26,'A'),(15,'B')):
    M=(LA if side=='A' else LB)[key]
    while True:
        M*=10**3
        la=dict(LA); lb=dict(LB); (la if side=='A' else lb)[key]=M
        r=build_and_solve(7,99,g,LA=la,LB=lb,couple=True)[0]
        print(side,key,'forced',(LA if side=='A' else LB)[key],'-> try %.1e:'%M,r,flush=True)
        if not r.startswith('feasible') or M>7**g: break
