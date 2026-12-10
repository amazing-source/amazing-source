import sys,random,json; sys.path.insert(0,'.')
from gen3 import *
N=int(sys.argv[1]); seed=int(sys.argv[2]); rng=random.Random(seed)
for t in range(N):
    mu,nu=rand_match(rng),rand_match(rng); phi=list(range(M)); rng.shuffle(phi)
    r=solve(mu,nu,phi,rng.randrange(10**6),30,True,80)
    print(t, r[0] if isinstance(r,tuple) else r, r[1] if isinstance(r,tuple) else '',flush=True)
    if isinstance(r,tuple) and r[0]=='ok': open('cut_ok.jsonl','a').write(json.dumps({'mu':mu,'nu':nu,'phi':phi,'A':[''.join(map(str,x)) for x in r[2]]})+'\n')
