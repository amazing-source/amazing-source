import numpy as np, itertools
n=7
V=list(itertools.product(range(3),repeat=n)); idx={v:i for i,v in enumerate(V)}
def nb(v):
    for i in range(n):
        for b in (1,2):
            w=list(v); w[i]=(w[i]+b)%3; yield tuple(w)
def wt(v): return sum(1 for a in v if a)
zero=(0,)*n
def star(i,a):
    x=[0]*n; x[i]=a; x=tuple(x)
    return [w for w in nb(x) if wt(w)==2]
def sub(S):
    S=list(dict.fromkeys(S)); m=len(S); A=np.zeros((m,m)); pos={v:k for k,v in enumerate(S)}
    for v in S:
        for w in nb(v):
            if w in pos: A[pos[v],pos[w]]=1
    ev=np.linalg.eigvalsh(A); return m, int(np.sum(abs(ev-3)<1e-7)), int(np.sum(abs(ev+4)<1e-7)), np.round(ev[[0,-2,-1]],3)
Nv=[zero]+[w for w in nb(zero)]
def e(i,a): x=[0]*n; x[i]=a; return tuple(x)
print("pair  ", sub(Nv+star(0,1)+star(0,2)))
print("3star ", sub(Nv+star(0,1)+star(0,2)+star(1,1)))
print("2lines", sub(Nv+star(0,1)+star(0,2)+star(1,1)+star(1,2)))
print("3lines", sub(Nv+sum([star(i,a) for i in range(3) for a in (1,2)],[])))
print("ball  ", sub(Nv+sum([star(i,a) for i in range(7) for a in (1,2)],[])))
