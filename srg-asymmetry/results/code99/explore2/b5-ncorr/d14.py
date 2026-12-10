import numpy as np, itertools
p=7
n=15
G=np.ones((n,n),dtype=int)-np.eye(n,dtype=int)
A=np.zeros((n,n),dtype=int)
for i in range(1,15): A[0,i]=A[i,0]=1
for l in range(7):
    a,b=1+2*l,2+2*l; A[a,b]=A[b,a]=1
G=(np.ones((n,n),dtype=int)-np.eye(n,dtype=int)-2*A)%p
def rank(M):
    M=M.copy()%p; r=0
    for c in range(M.shape[1]):
        pv=next((i for i in range(r,M.shape[0]) if M[i,c]),None)
        if pv is None: continue
        M[[r,pv]]=M[[pv,r]]; M[r]=M[r]*pow(int(M[r,c]),-1,p)%p
        for i in range(M.shape[0]):
            if i!=r and M[i,c]: M[i]=(M[i]-M[i,c]*M[r])%p
        r+=1
    return r
print("rank",rank(G))
import sympy
for drop in range(15):
    idx=[i for i in range(15) if i!=drop]
    S=G[np.ix_(idx,idx)]
    d=int(sympy.Matrix(S.tolist()).det())%p
    print(drop,d, "sq" if d in (1,2,4) else ("nsq" if d else "0"))
