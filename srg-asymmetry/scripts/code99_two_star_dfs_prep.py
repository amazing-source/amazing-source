"""CODE99.md Theorem 10.2: input data for scripts/code99_two_star_dfs.c.
Writes P0 (24x24 label products), orbit representatives of the star matching Mx under S6 wr Z2 and the list
of matchings Mb.  mode 'odd' keeps only odd transport types (1^6, 31^3, 3^2, 51); mode 'all' keeps all.
Usage: python3 scripts/code99_two_star_dfs_prep.py odd results/code99/two_star_dfs_odd.dat"""
import sys, itertools, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from code99_mech import STAR, SID, transport_type, pval
from code99_two_star_rank import P0, OTHER
assert OTHER==STAR
# all perfect matchings of 12
def pm(items):
    if not items: yield []; return
    a=items[0]
    for k in range(1,len(items)):
        b=items[k]; rest=items[1:k]+items[k+1:]
        for r in pm(rest): yield [(a,b)]+r
allM=[tuple(sorted(tuple(sorted(e)) for e in m)) for m in pm(list(range(12)))]
print(len(allM))
def typ(m): return transport_type([(STAR[a],STAR[b]) for a,b in m])
types=[typ(m) for m in allM]
idx={m:i for i,m in enumerate(allM)}
def act(m,sig,flip):
    def f(i):
        j,b=divmod(i,2); return 2*sig[j]+(b^flip[j])
    return tuple(sorted(tuple(sorted((f(a),f(b)))) for a,b in m))
gens=[((1,0,2,3,4,5),(0,)*6),((1,2,3,4,5,0),(0,)*6),((0,1,2,3,4,5),(1,0,0,0,0,0))]
par=list(range(len(allM)))
def find(x):
    while par[x]!=x: par[x]=par[par[x]]; x=par[x]
    return x
for i,m in enumerate(allM):
    for s,f in gens:
        j=idx[act(m,s,f)]; par[find(i)]=find(j)
orb={}
for i in range(len(allM)): orb.setdefault(find(i),[]).append(i)
print(len(orb),'orbits')
from collections import Counter
for r,l in orb.items(): print(types[l[0]],len(l))
mode=sys.argv[1]
ok=lambda i: (mode=='all') or all(k%2 for k in types[i])
reps=[l[0] for l in orb.values() if ok(l[0])]
mbs=[i for i in range(len(allM)) if ok(i)]
with open(sys.argv[2] if len(sys.argv) > 2 else f'data_{mode}.txt', 'w') as f:
    f.write(' '.join(str(int(v)) for v in P0.flatten())+'\n')
    f.write(f'{len(reps)}\n')
    for i in reps: f.write(' '.join(str(x) for e in allM[i] for x in e)+'\n')
    f.write(f'{len(mbs)}\n')
    for i in mbs: f.write(' '.join(str(x) for e in allM[i] for x in e)+'\n')
print(len(reps),len(mbs))
