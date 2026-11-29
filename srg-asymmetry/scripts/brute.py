# brute-force reference: histogram of mism(pi) over all permutations (small n only)
import sys, itertools, numpy as np
rows=open(sys.argv[1]).read().split(); n=int(rows[0]); A=np.array([[int(c) for c in r] for r in rows[1:]])
iu=np.triu_indices(n,1); hist={}
for p in itertools.permutations(range(n)):
    p=np.array(p); m=int((A[iu]!=A[np.ix_(p,p)][iu]).sum())
    hist[m]=hist.get(m,0)+1
cum=0
for m in sorted(hist):
    cum+=hist[m]; print(m,hist[m],cum)
