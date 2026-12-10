import sys; sys.path.insert(0,'.')
import numpy as np
from den import adjH
def r(v):
    A=adjH(v[:12],v[12:24],v[24:36]); K=27*np.eye(39)-9*A+np.ones((39,39)); return int((np.linalg.eigvalsh(K)>1e-7).sum())
f,out35,out36,n36=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4])
a=open(out35,'w');b=open(out36,'w');k=0
for l in open(f):
    v=list(map(int,l.split()))[-36:]
    if r(v)==35: a.write(l)
    elif k<n36: b.write(l);k+=1
