import sys; sys.path.insert(0,'/tmp/claude-0/-home-user-amazing-source/49131984-2716-5d69-b23f-43f8edf7279d/scratchpad/explore2/a5-codelp')
from hamlp import *
import time
# sanity: ternary Golay [11,6,5]: A=1,132(5),132(6),330(8),110(9),24(11); trivial LB
n=11;q=3
t=time.time()
for g in (5,6,7):
    print(g, build_and_solve(q,n,g,LA={},LB={},couple=False)[0], time.time()-t)
