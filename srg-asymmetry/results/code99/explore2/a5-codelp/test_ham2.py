import sys; sys.path.insert(0,'.')
from hamlp import *
for g in (4,5,6):
    print(g, build_and_solve(3,11,g,couple=True,only_wt_mult=3)[:2])
# n=12 ternary Golay self-dual dim 6: forced A_6? feasible
print(build_and_solve(3,12,6,couple=True,only_wt_mult=3,LA={6:264})[:2])
print(build_and_solve(3,12,6,couple=True,only_wt_mult=3,LA={6:265})[:2])
