# dump graph number IDX (1-based) of family FAM as "n" + 0/1 rows (input format of nearsym)
import sys, networkx as nx
fam, idx = sys.argv[1], int(sys.argv[2])
lines=[l.strip() for l in open(f'g6/{fam}.g6') if l.strip()]
G=nx.from_graph6_bytes(lines[idx-1].encode()); n=G.number_of_nodes()
if len(sys.argv)>3 and sys.argv[3]=='c': G=nx.complement(G)
print(n)
for i in range(n): print(''.join('1' if G.has_edge(i,j) else '0' for j in range(n)))
