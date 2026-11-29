"""sts2g6.py < systems ("a,b,c;..." per line)  > graph6 of the block graphs (same order, no canonical labelling)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sts_tools as st, twograph as tg
for l in sys.stdin:
    l = l.strip()
    if l: print(tg.to_g6(st.block_graph(st.parse_sts(l))))
