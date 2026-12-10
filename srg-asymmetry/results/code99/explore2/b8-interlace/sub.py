import sys; sys.path.insert(0,".")
import numpy as np, json, sys

rows=[json.loads(l) for l in open('three_star.jsonl')]
def sub(A,keep): 
    k=sorted(keep); return A[np.ix_(k,k)]
allv=set(range(49)); X0=15;X1=27;U=list(range(39,49))
for d in rows[:12]:
    A=np.array([[int(c) for c in r] for r in d['A']])
    nox=allv-set(range(X0,X0+12)) | {15}   # drop X_x except shared (x;y)
    # two-star config x,y: remove X_x' vertices except (x';y)
    keep_xy=allv-(set(range(X1,X1+12))-{27})
    keep_xpy=allv-(set(range(X0,X0+12))-{15})
    ev=lambda B: np.linalg.eigvalsh(B)
    r=[]
    for name,k in [('3star',allv),('x,y',keep_xy),("x',y",keep_xpy)]:
        B=sub(A,k); e=ev(B); 
        r.append((name,len(B),round(e[-2],3),round(e[0],3)))
    print(r)
