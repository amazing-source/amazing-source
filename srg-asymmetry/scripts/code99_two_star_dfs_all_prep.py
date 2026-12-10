"""CODE99.md Theorem 10.2: input data for scripts/code99_two_star_dfs_all.c (all transport types).
Writes P0, the 11 orbit representatives Mx (one per transport type, from code99_mech.star_matching) with
their stabilisers in S6 wr Z2, and for each the orbits of the stabiliser on all 10395 matchings Mb.
Usage: python3 scripts/code99_two_star_dfs_all_prep.py results/code99/two_star_dfs_all.dat"""
import sys, itertools, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from code99_mech import STAR, SID, transport_type, star_matching, partitions
from code99_two_star_rank import P0, joint_rank
def pm(items):
    if not items: yield []; return
    a=items[0]
    for k in range(1,len(items)):
        b=items[k]; rest=items[1:k]+items[k+1:]
        for r in pm(rest): yield [(a,b)]+r
allM=[tuple(sorted(tuple(sorted(e)) for e in m)) for m in pm(list(range(12)))]
idx={m:i for i,m in enumerate(allM)}
typ=lambda m: transport_type([(STAR[a],STAR[b]) for a,b in m])
types=[typ(m) for m in allM]
parts=list(partitions(6)); print(parts)
pid={p:i for i,p in enumerate(parts)}
# group
G=[]
for sig in itertools.permutations(range(6)):
    for fl in itertools.product((0,1),repeat=6):
        G.append(tuple(2*sig[j]+(b^fl[j]) for i in range(12) for j,b in [divmod(i,2)]))
print(len(G))
# check P0 invariance
for g in G[:200:7]:
    for i in range(12):
        for j in range(12):
            assert P0[i,j]==P0[g[i],g[j]] and P0[i,12+j]==P0[g[i],12+g[j]]
assert (P0[:12,12:]==P0[12:,:12]).all() and (P0[:12,:12]==P0[12:,12:]).all()
def actm(m,g): return tuple(sorted(tuple(sorted((g[a],g[b]))) for a,b in m))
# Mx reps: canonical min over orbit; use star_matching reps converted
reps=[]
for part in parts:
    M=star_matching(part); m=tuple(sorted(tuple(sorted((SID[a],SID[b]))) for a,b in M))
    assert typ(m)==part, (typ(m),part)
    reps.append(m)
# check each type is single orbit: orbit size sum
seen=set(); 
tot=0
for m in reps:
    orb={actm(m,g) for g in G}; tot+=len(orb); assert not (orb&seen); seen|=orb
print('orbit total',tot)
out=open(sys.argv[1] if len(sys.argv) > 1 else 'data_all.txt','w')
out.write(' '.join(str(int(v)) for v in P0.flatten())+'\n')
out.write(f'{len(reps)}\n')
for ri,m in enumerate(reps):
    stab=[g for g in G if actm(m,g)==m]
    # orbits of Mb under stab
    rem=set(allM); orbs=[]
    while rem:
        b=min(rem); o={actm(b,g) for g in stab}; rem-=o; orbs.append((b,len(o)))
    out.write(' '.join(str(x) for e in m for x in e)+f' {pid[typ(m)]} {len(stab)} {len(orbs)}\n')
    for b,sz in orbs:
        out.write(' '.join(str(x) for e in b for x in e)+f' {pid[types[idx[b]]]} {sz}\n')
    print(ri,parts[ri],'stab',len(stab),'orbs',len(orbs))
out.close()
