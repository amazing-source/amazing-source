import sys, numpy as np
sys.path.insert(0,'.')
from den import adjH
def rr(v):
    A=adjH(v[:12],v[12:24],v[24:36]); K=27*np.eye(39)-9*A+np.ones((39,39))
    ev=np.linalg.eigvalsh(K); return int((ev>1e-7).sum()), ev[ev>1e-7].min() if (ev>1e-7).any() else 0
import collections
for f in sys.argv[1:]:
    c=collections.Counter()
    for l in open(f):
        v=list(map(int,l.split()))[-36:]
        if len(v)<36: continue
        c[rr(v)[0]]+=1
    print(f,sorted(c.items()))
