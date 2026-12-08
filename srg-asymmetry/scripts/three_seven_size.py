"""THREE_AND_SEVEN.md, Theorem 4.2: the level-counting recursion gives exactly 3^m, with a unique optimum.

The recursion is the earlier work's (unfolding notes U2-U3; Lean proof for m = 7). For a (1,2)-geometry with
m lines per point, a point of type (i, c) (level i, c neighbours one level down) has
    b <= bmax(i, c) = min(2m - c, c + 2m - 3i)
neighbours one level up, and each of them has at least c + 1 down-neighbours. Counting every point with
weight 1/c along each of its down-edges gives
    val(i, c) = 1 + bmax(i, c) * max { val(i+1, c') / c' : c' >= c+1, (i+1, c') admissible },
and the number of points is at most 1 + 2m * val(1, 1).

For each m this script computes val in exact rational arithmetic and checks:
  (a) 1 + 2m * val(1, 1) == 3^m;
  (b) at every level, val(i+1, c') / c' is strictly decreasing in c' over the admissible c'
      (so every maximum is attained only at the smallest admissible c', which gives the equality case);
  (c) for m <= 30, a second computation that takes the maximum over all c' without using (b) agrees.
A failure of (a), (b) or (c) is printed and makes the exit status non-zero.
"""
import sys
import time
from fractions import Fraction as F


def admissible_lo(i, k):
    """Smallest admissible c at level i: c >= i and c + k - 3i >= 0."""
    return max(i, 3 * i - k)


def recursion_fast(m):
    """Exact recursion using the strict decrease, which is checked at every level. Returns (bound, ok, msg)."""
    k = 2 * m
    bmax = lambda i, c: min(k - c, c + k - 3 * i)
    top = 0
    while admissible_lo(top + 1, k) <= k:
        top += 1
    above = {}                                  # val at level i+1, keyed by admissible c
    for i in range(top, 0, -1):
        if above:
            cs = sorted(above)
            ratio = [above[c] / c for c in cs]
            if any(ratio[j] <= ratio[j + 1] for j in range(len(ratio) - 1)):
                return None, False, f"ratio not strictly decreasing at level {i + 1}"
        cur = {}
        for c in range(admissible_lo(i, k), k + 1):
            b = bmax(i, c)
            higher = [c2 for c2 in above if c2 >= c + 1]
            if b <= 0 or not higher:
                cur[c] = F(1)
            else:
                c2 = min(higher)
                cur[c] = 1 + b * above[c2] / c2
        above = cur
    return 1 + k * above[1], True, "ok"


def recursion_full(m):
    """Same recursion, maximum over all admissible c' (no shortcut)."""
    k = 2 * m
    bmax = lambda i, c: min(k - c, c + k - 3 * i)
    memo = {}

    def ok(i, c):
        return i <= c <= k and bmax(i, c) >= 0

    def val(i, c):
        if (i, c) in memo:
            return memo[(i, c)]
        b = bmax(i, c)
        cands = [val(i + 1, c2) / c2 for c2 in range(c + 1, k + 1) if ok(i + 1, c2)]
        r = 1 + b * max(cands) if (b > 0 and cands) else F(1)
        memo[(i, c)] = r
        return r

    return 1 + k * val(1, 1)


def main():
    ms = [int(a) for a in sys.argv[1:]] or list(range(2, 61)) + [100, 200, 497]
    failures = 0
    for m in ms:
        t0 = time.time()
        bound, dec, msg = recursion_fast(m)
        good = dec and bound == 3 ** m
        line = f"m = {m:3d}: bound == 3^m: {bound == 3 ** m if bound is not None else None}; strictly decreasing ratios: {dec} ({msg})"
        if m <= 30:
            full = recursion_full(m)
            agree = full == 3 ** m and (bound is None or full == bound)
            line += f"; full maximisation agrees: {agree}"
            good = good and agree
        line += f"  [{time.time() - t0:.1f} s]"
        print(line, flush=True)
        failures += not good
    print(f"failures: {failures}")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
