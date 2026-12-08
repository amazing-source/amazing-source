import sys, time
sys.path.insert(0, sys.argv[1])
from frame_ns import Frame
from full_ns import full_system
from solve import inconsistent
m = int(sys.argv[2]); d = int(sys.argv[3]); ps = [int(x) for x in sys.argv[4].split(',')]
F = Frame(m); rows, keydeg, k0 = full_system(F, d)
print(f"full m={m} d={d}: rows {len(rows)} unknowns {len(keydeg)}", flush=True)
for p in ps:
    t = time.time(); r, info = inconsistent(rows, k0, p, verbose=True)
    print(f"  p={p}: refutation={r} {info} ({time.time()-t:.1f}s)", flush=True)
