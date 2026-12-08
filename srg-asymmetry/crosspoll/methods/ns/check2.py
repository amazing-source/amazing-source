import sys, random, pickle, time
sys.path.insert(0, sys.argv[1])
from solve import inconsistent
from solve2 import solve_and_certify
random.seed(5)
agree = 0; incons = 0
for trial in range(400):
    n = random.randint(2, 40); k0 = 0
    rows = []
    for _ in range(random.randint(1, 50)):
        r = {}
        for _ in range(random.randint(1, 6)):
            r[random.randrange(n)] = random.randrange(1, 11)
        rows.append(r)
    for p in (11, 101, 1000003):
        a = inconsistent(rows, k0, p)[0]
        b, info, L = solve_and_certify(rows, k0, n, p, verbose=False)
        assert a == b, (trial, p, a, b, info)
        if not b: assert info["bad_rows"] == 0, info
        incons += a; agree += 1
print("random systems agree:", agree, "inconsistent cases:", incons)
for name in ("m2_d4", "m3_d3", "m4_d3"):
    rows, keydeg, k0 = pickle.load(open(f"cache/sys_{name}.pkl", "rb"))
    for p in (11, 101):
        t = time.time()
        r, info, L = solve_and_certify(rows, k0, len(keydeg), p, verbose=False)
        print(name, p, "refutation" if r else "no refutation", info, f"{time.time()-t:.1f}s", flush=True)
