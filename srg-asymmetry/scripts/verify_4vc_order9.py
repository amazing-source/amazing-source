"""Exact certificate, standard library only. --all-pairs checks every 4VC count.
Polynomial: Polujan & Pott, Cubic bent functions outside the completed
Maiorana-McFarland class, Table 4, h_4^10.
"""
from itertools import combinations
from collections import Counter
import sys
CODE='3nbrkdcktp5euatcfbbrevhk'
N=1024

def bits(mask):
    while mask:
        t=mask&-mask
        yield t.bit_length()-1
        mask^=t

def make_graph():
    flags=''.join(f'{int(c,32):05b}' for c in CODE)
    terms=[sum(1<<i for i in t) for t,b in zip(combinations(range(10),3),flags) if b=='1']
    f=[sum((x&t)==t for t in terms)%2 for x in range(N)]
    w=[1-2*v for v in f];h=1
    while h<N:
        for a in range(0,N,2*h):
            for i in range(a,a+h):
                x,y=w[i],w[i+h];w[i],w[i+h]=x+y,x-y
        h*=2
    assert set(w)=={-32,32} and f[0]==0
    print('Walsh spectrum:',sorted(set(w)),flush=True)
    A=[sum(1<<y for y in range(N) if f[x]^f[y]^f[x^y]) for x in range(N)]
    assert A[0]==0 and len(set(A))==N
    counts=Counter()
    for x in range(1,N):
        assert A[x].bit_count()==512 and not ((A[x]>>x)&1)
        for y in range(x+1,N):
            C=A[x]&A[y];assert C.bit_count()==256
            adj=(A[x]>>y)&1;counts[adj]+=1
            if '--all-pairs' in sys.argv:
                assert sum((A[z]&C).bit_count() for z in bits(C))==2*(16384-64*adj)
    print('Pair counts:',dict(counts),flush=True)
    if '--all-pairs' in sys.argv:print('Every 4VC count checked.',flush=True)
    return A

def group(A):
    # Intrinsic relation: row x XOR row y is another adjacency row.
    # Vertex 0 is the unique isolated vertex and is necessarily fixed.
    rows=set(A);R=[0]*N
    for x in range(1,N):
        for y in range(x+1,N):
            if A[x]^A[y] in rows:R[x]|=1<<y;R[y]|=1<<x
    rel=[(a,r&a,r&~a) for a,r in zip(A,R)]
    def masks(c,k):
        out=[0]*k
        for i,j in enumerate(c):out[j]|=1<<i
        return out
    def refine(c,d):
        while True:
            k=max(c)+1;ids={}
            def color(v):
                ms=masks(v,k);out=[]
                for i,(a,b,r) in enumerate(rel):
                    s=(v[i],)+tuple((t&m).bit_count() for t in (a,b,r) for m in ms)
                    out.append(ids.setdefault(s,len(ids)))
                return out
            c,d=color(c),color(d)
            if Counter(c)!=Counter(d):return None
            if len(ids)==k:return c,d
    c=[1]+[0]*(N-1);c,_=refine(c,c)
    print('Initial cells:',dict(sorted(Counter(Counter(c).values()).items())),flush=True)
    perms=[];nodes=0
    def visit(c,d):
        nonlocal nodes
        nodes+=1;cc=Counter(c)
        if len(cc)==N:
            idx={j:i for i,j in enumerate(d)};p=[idx[j] for j in c]
            if all(A[p[x]]==sum(1<<p[y] for y in bits(A[x])) for x in range(N)):perms.append(p)
            return
        cell=min((j for j in cc if cc[j]>1),key=lambda j:(cc[j],j));x=c.index(cell)
        for y,j in enumerate(d):
            if j==cell:
                a,b=c[:],d[:];a[x]=b[y]=len(cc)
                rr=refine(a,b)
                if rr is not None:visit(*rr)
    visit(c,c);orders=[]
    for p in perms:
        r=list(range(N));order=0
        while True:
            r=[p[i] for i in r];order+=1
            if all(i==j for i,j in enumerate(r)):break
        orders.append(order)
    print('Search nodes:',nodes,'automorphisms:',len(perms),'element orders:',dict(Counter(orders)),flush=True)
    assert len(perms)==9 and 2 not in orders

if __name__=='__main__':group(make_graph())
