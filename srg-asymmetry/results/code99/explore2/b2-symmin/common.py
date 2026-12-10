import itertools, numpy as np
def rank7(M):
    M=[list(map(lambda x:x%7,r)) for r in M]; n=len(M); m=len(M[0]); r=0
    inv=[0,1,4,5,2,3,6]
    for c in range(m):
        p=None
        for i in range(r,n):
            if M[i][c]: p=i;break
        if p is None: continue
        M[r],M[p]=M[p],M[r]; iv=inv[M[r][c]]; M[r]=[x*iv%7 for x in M[r]]
        for i in range(n):
            if i!=r and M[i][c]:
                f=M[i][c]; M[i]=[(a-f*b)%7 for a,b in zip(M[i],M[r])]
        r+=1
    return r
def pv(l1,l2):
    # labels: tuples of points (line, side)
    s=4
    for (a,sa) in l1:
        for (b,sb) in l2:
            if a==b: s+=4+(2 if sa==sb else -2)
    return s%7
def gram(labels, adj):
    n=len(labels)
    return [[5 if i==j else (1-2*adj(i,j)-pv(labels[i],labels[j]))%7 for j in range(n)] for i in range(n)]
