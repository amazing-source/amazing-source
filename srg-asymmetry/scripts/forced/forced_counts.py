# Forced counts for srg(99,14,1,2), derived two independent ways where possible.
from math import comb
n,k,lam,mu = 99,14,1,2
E = n*k//2; T = n*k*lam//6; NE = comb(n,2)-E
sq = NE*mu*(mu-1)//2//2 if False else NE//2          # each non-edge is the diagonal of exactly one square
cherries = n*comb(k,2)
# induced 4-vertex counts by direct structural formulas
paw = T*3*(k-2)                     # pendant vertex sees exactly one triangle vertex: 3*12 per triangle
K3K1 = T*(n-3-3*(k-2))              # 60 far vertices per triangle
claw = n*comb(7,3)*8                # 3 neighbours from different fan edges
P3 = NE*mu                          # induced 2-paths
P3K1 = P3*(n - (3*k - 1 - 1 - 2))   # |N(u)uN(v)uN(w)| = 38 for induced u-v-w
P4 = E*(12*12-12)                   # middle edge, 12x12 ends minus 12 squares
outside_edge = n - (2*(k+1) - 3)    # vertices adjacent to neither end of an edge: 72
inside27 = 3 + 12 + 12 + 6 + 6 + 12 # edges inside N[a] u N[b]
edges72 = E - ((2*(k+1)-3)*k - inside27)
K2_2K1 = E*(comb(outside_edge,2) - edges72)
twoK2 = E*edges72//2
C4 = sq
total = comb(n,4)
K4 = diamond = 0
fourK1 = total - (K2_2K1+twoK2+P3K1+K3K1+P4+claw+C4+paw)
# check against the linear identities (edges, cherries, matchings, triangles, stars, P4 subgraphs, C4 subgraphs)
assert K2_2K1 + 2*twoK2 + 2*P3K1 + 3*K3K1 + 3*P4 + 3*claw + 4*C4 + 4*paw == E*comb(n-2,2)
assert P3K1 + 3*K3K1 + 2*P4 + 3*claw + 4*C4 + 5*paw == cherries*(n-3)
assert twoK2 + P4 + 2*C4 + paw == comb(E,2) - cherries
assert K3K1 + paw == T*(n-3)
assert claw + paw == n*comb(k,3)
assert P4 + 4*C4 + 2*paw == E*(k-1)**2 - 3*T
print("edges",E,"triangles",T,"non-edges",NE,"squares",sq,"vertices adjacent to neither end of an edge",outside_edge,"edges among them",edges72)
for name,v in [("4K1 (no edges)",fourK1),("K2+2K1",K2_2K1),("2K2",twoK2),("P3+K1",P3K1),("K3+K1",K3K1),("P4",P4),("claw K1,3",claw),("square C4",C4),("paw",paw),("diamond",diamond),("K4",K4)]:
    print(f"  {name:16s} {v:>10,d}")
print("sum", total)
# far graph spectrum at a vertex: 12^1, 3^a, 0^7, -2^6, -4^b with trace checks
a,b = 40,30
ev = [(12,1),(3,a),(0,7),(-2,6),(-4,b)]
assert sum(m for _,m in ev)==84 and sum(e*m for e,m in ev)==0 and sum(e*e*m for e,m in ev)==84*12 and sum(e**3*m for e,m in ev)==6*140
# meet graph of the 231 lines: N^T N = 3I + M, spectrum 18, 7^54, 0^44, -3^132
evm=[(18,1),(7,54),(0,44),(-3,132)]
assert sum(m for _,m in evm)==231 and sum(e*m for e,m in evm)==0 and sum(e*e*m for e,m in evm)==231*18
print("far graph spectrum and line meet-graph spectrum pass trace checks (far graph incl. third moment = 6*140 triangles)")
