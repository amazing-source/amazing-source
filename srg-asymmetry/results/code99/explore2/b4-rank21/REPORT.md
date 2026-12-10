# b4-rank21: how far do rank-21 and rank-20 lines get at g = 36 (m = 22)?

Engine: REPO/scripts/code99_rigidity.cpp (built as `rigidity`); my patched copies `rig2.cpp` (label-prefix profile, random order) and `rig3.cpp` (rank m-2 prototype). Data: `k1.txt` (168k sign-valid rank-21 configs from 1.5M random), `k2.txt` (7512 sign-valid rank-20 from 3M), `*.out` logs.

## 0. delta
CODE99 Thm 3.2 (proved): g = 2 mod 4 iff delta = +1, so g = 36 gives delta = -1. Line 272 says the residual space of dimension m has determinant class delta, and the engine's eps rule (`disc(V)*eps ~ delta`) uses it that way, so I pass `-1`. (Not independently re-derived beyond reading both.) I also ran delta = +1 on 13 configs; same outcome (see 1).

## 1. Rank 21 (r = m-1), engine as shipped
Frequencies (100k random, observed): rank 22: 85.2%, rank 21: 14.5% (11.3% sign-valid), rank 20: 0.29% (0.21% sign-valid).

**Observed, contradicting the brief's expectation:** a single star (10 outer vertices, `RIGID_SUB=star:0`) is generally NOT placeable at rank 21.
- delta = -1, first 62 of the 200 sampled configs, node limit 2M: 61 INFEASIBLE (mean 1.25e5 nodes, max 2.8e5), 1 LIMIT (cfg 25: 1031 options/label, an outlier; the typical value is 380).
- delta = +1, 13 configs: 13 INFEASIBLE.
- Options per label: 265-460 (not 1300), because the relation test (R) cuts about 1/7 of the (e,f) pairs and the norm condition keeps only about 2/7 of them.
- Pair compatibility density: 0.241-0.244 (very stable).
- Full CSP, 14 configs completed within the time cap: 14/14 INFEASIBLE, mean 3.8e4 nodes. The full CSP decides faster than a sub-line search (all-different on pi and pi' prune more with all 60 labels in play).
- Line-subsets (20 labels): of those finished at limit 1e5, 7 INFEASIBLE and 9 LIMIT; two lines: 9 INFEASIBLE and 4 LIMIT. Because star:0 is already infeasible, these LIMITs are search artefacts: a subset search never uses the infeasible sub-star as a certificate. The fix (cheap, not coded): decide each star first and deduce infeasibility for supersets (monotone).

**How many outer vertices are placeable** (`rig2`, RIGID_PROFILE; largest k such that the first k labels have a solution):
- Labels of star 0 in index order, 20 configs, limit 1e5 per k: 7 placeable (kmax=7/10) in 17 of 20 and 8 in 3 of 20. In every case k+1 was either INFEASIBLE or LIMIT, so "max >= 7-8" is a lower bound.
- 60 labels in random order, 28 configs, limit 3e4 per k: kmax = 8 in 26/28 and 9 in 2/28 (cfg 10, 25); k+1 hit LIMIT, so these are lower bounds.
- The kill: the 45 pairwise Gram conditions z_u.z_u' in {vNon, vAdj} plus the common-neighbour caps (c<=2 or <=1) and all-different on pi, pi'. No label is individually EMPTY. It is a pairwise-conditions-versus-freedom squeeze, not a single obstruction.

## 2. Rank 20 (r = m-2) prototype (`rig3.cpp`)
Case (a) only: the residual span V is non-degenerate of dim 20, and z_u = proj + t1 e1 + t2 e2 with Gram diag(1, eps), eps ~ delta/disc(V), and t1^2 + eps t2^2 = 5 - |proj|^2 (about 6-8 solutions of t per (e,f) pair). The pair compatibility adds t.t' (Q-product). Kernel conditions (R) for the larger kernel remain. Not done: case (b), a radical line in the span (the g = 32 pipeline's mode). That case relaxes (R) by one condition per radical dimension, so it is strictly looser. It is not covered: all rank-20 numbers below are for (a).
- Options per label: 326-817, typically about 400. This is the same as rank 21: the extra factor 7 from t is cancelled by the extra relation condition.
- Single star, delta = -1, node limit 5e5: 30/30 INFEASIBLE (observed). The profile at 5e4 nodes gives kmax = 7 (11 of 12), 6 (1 of 12), as at rank 21.
- 3M random configs gave 7512 sign-valid rank-20 ones; a full 60-label CSP at rank 20 was not run.
Rank 20 is therefore no looser than rank 21 (case (a)). The tests are the same: about 7-8 outer vertices.

## 3. Conditions vs freedom (heuristic, calibrated by the numbers above)
Model: n outer vertices, O options each, pair-compatibility probability p. E[#solutions] ~ O^n p^(n(n-1)/2).
With O = 380 (log10 2.58), p = 0.243 (log10 -0.614): n = 8 gives 10^3.4, n = 9 gives 10^1.1, n = 10 gives 10^-1.9, n = 19 (two stars) gives 10^-56, n = 60 gives about 10^-1000. Crossover n* = 1 + 2 log O / log(1/p) = 9.4. This matches the observed 8-9 placeable vertices and the star (10) dying. It does not model all-different or common-neighbour correlations (they only help the contradiction).
At rank 22 (m=r), O is about 1 after the norm filter, so the crossover is n* of about 1, and indeed stars die (729/729 per brief). The ladder: rank 22 dies at 1-2 vertices, ranks 21 and 20 die at about 10 (one star), and the conditions needed are of the order of one star around a vertex, i.e. the line pair plus 10 outer vertices.
Generic count for a pair of rank r in m: each corank step adds 7 from a free coordinate and removes 7 from a relation condition, so O stays about 400 and n* stays about 9-10. Only a structural effect, like symmetry making many pair conditions coincide, can raise p. That is exactly what the rare corank >= 3-4 symmetric configurations do (they appear with probability < 1e-5 in the random model).

## 4. Assessment
- Observed: at g = 36, a line of rank 21 (and, in case (a), rank 20) has a single star, i.e. 10 outer vertices, ruled out in about 100% of 62+13 / 30 sampled configurations. So the brief's "single star generally placeable at rank 21" is wrong for this engine. Note the battleground is wider than "every line has rank <= 21": at g = 36, a rank-21 line is not locally consistent either, in the samples.
- Heuristic: the surviving lines must be atypical (corank >= 3 or a radical, rank-20 case (b)) with p much above 0.243 or O much above 400. A 99-graph has 693 lines and the random model says each line is rank 22 with prob 85%. So "every line has rank <= 19ish and special" is the real g = 36 case, and that is close to the symmetric-configuration regime already handled in g >= 34 style enumerations. This needs the radical-mode treatment (b), not done here.
- Caveats: the engine's search is incomplete only where LIMIT is reported; all INFEASIBLE verdicts are exhaustive over its filters (R, N, G, C, B). I did not audit the engine's correctness (it is the repo's own, not re-implemented). The rank-20 prototype is untested against a known positive case.
