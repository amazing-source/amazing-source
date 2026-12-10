import sys,os,random,collections; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from three import *
from randtest import rand_matching
rng=random.Random(3); c=collections.Counter()
for t in range(400):
    mu=rand_matching(20,rng); nu=rand_matching(20,rng); phi=list(range(20)); rng.shuffle(phi)
    A=build_AT(mu,nu,phi,list(range(1,20))+[0] if False else rand_matching(20,rng),[],[])
    G=gram(A[:63,:63]); c[rank_mod(G)]+=1
print('random pair (mu,nu,phi uniform) Gram rank incl N[v]:',sorted(c.items()))
