#!/usr/bin/env python3
"""Finite certificate for an asymmetric 4-vertex strongly regular graph.

Uses only Python's standard library. The large graph is defined implicitly by
F(x,y)=f(x)+f(y)+parity(x&1)*parity(y&3) over F_2, where f is the
Polujan-Pott homogeneous cubic h_4^10 (Table 4, encoded below).
The accompanying proof reduces the large-graph automorphism check to these
small, exact computations on 1024 points. No group software or heuristics.
"""
from itertools import combinations
from collections import Counter

D=10
N=1<<D
CODE='3nbrkdcktp5euatcfbbrevhk'
L,M=1,3

def parity(x): return x.bit_count() & 1

def fwht(values):
    w=list(values)
    h=1
    while h<len(w):
        for a in range(0,len(w),2*h):
            for i in range(a,a+h):
                x,y=w[i],w[i+h]
                w[i],w[i+h]=x+y,x-y
        h*=2
    return w

def rank(vectors):
    basis={}
    for a in vectors:
        while a:
            j=a.bit_length()-1
            if j in basis: a^=basis[j]
            else: basis[j]=a; break
    return len(basis)

def indices(mask):
    while mask:
        low=mask&-mask
        yield low.bit_length()-1
        mask^=low

def main():
    triples=list(combinations(range(D),3))
    flags=''.join(f'{int(c,32):05b}' for c in CODE)
    assert len(flags)==len(triples)
    terms=[sum(1<<i for i in t) for t,b in zip(triples,flags) if b=='1']
    f=[parity(sum(((x&t)==t)<<i for i,t in enumerate(terms))) for x in range(N)]
    assert f[0]==0
    W=fwht(1-2*v for v in f)
    assert set(W)=={-32,32}
    print('Base Walsh spectrum:',sorted(set(W)))
    A=[sum(1<<y for y in range(N) if f[x]^f[y]^f[x^y]) for x in range(N)]
    assert A[0]==0 and len(set(A))==N
    # The quadratic part of the row polynomial r_x, in the coordinates z.
    pairs=list(combinations(range(D),2))
    Q=[sum((((A[x]>>(1<<i|1<<j))^(A[x]>>(1<<i))^(A[x]>>(1<<j)))&1)<<t
           for t,(i,j) in enumerate(pairs)) for x in range(N)]
    assert Q[0]==0 and len(set(Q))==N
    assert all(Q[x]==xor_sum(Q[1<<i] for i in indices(x)) for x in range(N))
    print('Quadratic-part map is injective and linear.')
    # Reflexive relation R: r_x+r_y is some adjacency row. Includes 0.
    row_index={row:i for i,row in enumerate(A)}
    R=[0]*N
    for x in range(N):
        for y in range(x,N):
            row=A[x]^A[y]
            # Since the row difference is at most quadratic and its constant
            # term is 0, equality to r_(x+y) is equivalent to zero on the basis
            # once the quadratic parts cancel.
            if row in row_index:
                assert row_index[row]==x^y
                R[x]|=1<<y; R[y]|=1<<x
    assert R[0]==(1<<N)-1
    degrees=Counter(R[x].bit_count() for x in range(1,N))
    assert degrees=={4:792,16:222,64:9}
    print('Nonzero R-neighbourhood sizes:',dict(sorted(degrees.items())))
    H={x for x in range(1,N) if R[x].bit_count()>4}
    assert len(H)==231 and rank(H)==10
    # The complement of R restricted to H is connected.
    todo=[min(H)]; seen=set(todo)
    while todo:
        x=todo.pop()
        for y in H-seen:
            if not (R[x]>>y)&1:
                seen.add(y);todo.append(y)
    assert seen==H
    print('High set: size 231, spans dimension 10, nonrelation graph connected.')
    # Exact colored refinement on intrinsic relations A, A intersect R,
    # and R minus A. Unique isolated point 0 has its own initial color.
    rel=[(a,r&a,r&~a) for a,r in zip(A,R)]
    def initial(l): return [2]+[parity(x&l) for x in range(1,N)]
    def signatures(colors):
        masks={}
        for i,c in enumerate(colors): masks[c]=masks.get(c,0)|(1<<i)
        blocks=[masks[c] for c in sorted(masks)]
        return [(colors[x],)+tuple((t&b).bit_count() for t in rel[x] for b in blocks)
                for x in range(N)]
    def refine(l,m):
        c,d=initial(l),initial(m); history=[]
        while True:
            old=len(set(c)); sc,sd=signatures(c),signatures(d)
            ids={s:i for i,s in enumerate(sorted(set(sc)|set(sd)))}
            c,d=[ids[s] for s in sc],[ids[s] for s in sd]
            history.append((len(set(c)),len(set(d))))
            if Counter(c)!=Counter(d):return False,history
            if len(set(c))==old or len(set(c))==N:return True,history
    for l in (L,M):
        same,history=refine(l,l)
        assert same and history[-1]==(N,N)
        print(f'Linear form {l}: color-class refinement {history}; discrete.')
    same,history=refine(L,M)
    assert not same
    print(f'Forms {L} and {M}: refinement {history}; different color histograms.')
    V=N*N
    print('Large graph parameters:',(V-1,V//2,V//4,V//4))
    print('4VC alpha,beta:',V*(V-4)//64,V*V//64)
    print('ALL FINITE CERTIFICATE CHECKS PASSED.')

def xor_sum(vectors):
    result=0
    for v in vectors: result^=v
    return result

if __name__=='__main__': main()
