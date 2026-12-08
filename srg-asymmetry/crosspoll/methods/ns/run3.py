import sys, pickle, time
sys.path.insert(0, sys.argv[1])
from solve2 import solve_and_certify
name = sys.argv[2]; ps = [int(x) for x in sys.argv[3].split(',')]
budget = int(float(sys.argv[4])) if len(sys.argv) > 4 else None
cap = int(sys.argv[5]) if len(sys.argv) > 5 else 400
rows, keydeg, k0 = pickle.load(open(f"{sys.argv[1]}/cache/sys_{name}.pkl", "rb"))
print(f"{name}: {len(rows)} rows, {len(keydeg)} unknowns", flush=True)
for p in ps:
    t = time.time()
    r, info, L = solve_and_certify(rows, k0, len(keydeg), p, verbose=True, nnz_budget=budget, fill_cap=cap)
    print(f"  {name} p={p}: {'REFUTATION' if r else 'no refutation'} {info} ({time.time()-t:.0f}s)", flush=True)
    if not r and L is not None:
        with open(f"{sys.argv[1]}/cache/pseudo_{name}_p{p}.pkl", "wb") as fh:
            pickle.dump(L, fh)
