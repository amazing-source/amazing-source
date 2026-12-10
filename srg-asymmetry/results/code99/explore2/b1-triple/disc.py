import sys; sys.path.insert(0,'.')
from triple import *
import numpy as np
issq=[0,1,1,0,1,0,0]
def det7(M):
    M=np.array(M)%7; n=len(M); d=1; inv=[0,1,4,5,2,3,6]
    for c in range(n):
        p=None
        for i in range(c,n):
            if M[i,c]: p=i;break
        if p is None: return 0
        if p!=c: M[[c,p]]=M[[p,c]]; d=-d
        d=d*M[c,c]%7; M[c]=M[c]*inv[M[c,c]]%7
        for i in range(c+1,n):
            if M[i,c]: M[i]=(M[i]-M[i,c]*M[c])%7
    return d%7
from collections import Counter
cnt=Counter(); cnt3=Counter()
for line in open('t200.txt'):
    body,_,tail=line.partition('#'); cfg=parse(body); labels,A,Ql,T=build(cfg); G=gram(labels,A)
    GP=G[:24,:24]; r=rank7(GP)
    if r!=22: continue
    # pivot columns
    M=GP.copy()%7; piv=[]; rr=0; inv=[0,1,4,5,2,3,6]
    # greedy independent set of rows via incremental rank
    J=[]
    for i in range(24):
        if rank7(GP[J+[i],:])==len(J)+1: J.append(i)
    assert len(J)==22
    d=det7(GP[np.ix_(J,J)]); cnt['sq' if issq[d] else 'nsq' if d else 'zero']+=1
print(cnt)
