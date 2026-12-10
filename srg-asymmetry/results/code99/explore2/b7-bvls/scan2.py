import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from setup import *
import collections
c=collections.Counter()
for vt in range(0,243,3):
    for li in range(11):
        d=build(vt,li)
        fm=sum(d['mu'][P]==P^1 for P in range(20)); fn=sum(d['nu'][P]==P^1 for P in range(20))
        fp=sum(d['phi'][P]==P for P in range(20))
        c[(fm,fn,fp)]+=1
        if (fm,fn,fp)!=(20,20,20): print(vt,li,fm,fn,fp,d['mu'],d['phi'],flush=True)
print(c)
