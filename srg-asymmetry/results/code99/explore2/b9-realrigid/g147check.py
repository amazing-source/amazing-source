import sys; sys.path.insert(0,".")
import numpy as np, subprocess
from g147 import *
v=idx[E1]; Nv=[u for u in range(n) if A[v,u]]
res=[]
for x in Nv[:3]:
    mu,nu,phi,P,SX,SXP=pairs_from(A,v,x)
    xp=[u for u in Nv if A[x,u]][0]
    for yi in (0,3):
        y=P[yi]
        Ystar=[u for u in range(n) if A[y,u] and u not in (v,P[yi^1]) and u not in SX and u not in SXP]
        # star X_y = nbrs of y except v,y'; includes (x;y),(x';y)
        Ymem=[u for u in range(n) if A[y,u] and u not in (v,P[yi^1])]
        newY=[u for u in Ymem if u not in SX and u not in SXP]
        order=[v,x,xp]+P+SX+SXP+newY
        assert len(order)==49 and len(set(order))==49
        H=A[np.ix_(order,order)]
        inp="\n".join("".join(map(str,r)) for r in H)+"\n"
        o=subprocess.run(['./engine','mat'],input=inp,capture_output=True,text=True).stdout.strip()
        J=np.ones((49,49)); ev=np.linalg.eigvalsh(27*np.eye(49)-9*H+J); evr=np.linalg.eigvalsh(44*np.eye(49)+11*H-2*J)
        print(yi,o,"| np: lam_min(Ks)=%.3f rank_s=%d  lam_min(Kr)=%.3f"%(ev[0],(ev>1e-7).sum(),evr[0]))
