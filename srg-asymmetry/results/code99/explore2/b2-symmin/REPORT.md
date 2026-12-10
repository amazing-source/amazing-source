# b2-symmin: minimum rank of the residual Gram of three stars (line pair + X_y)

Files (all in this directory): `triple.h` (model, legality checks, random/symmetric completion), `sample.cpp` (random legal triples),
`pairsa.cpp` (SA on pair rank + triple completions), `sym.cpp` (g-invariant pairs + g-invariant completions), `verify.py`
(independent Python re-computation: Gram, rank, 49-vertex H, interlacing, stabiliser), `ham.py`, `common.py`, outputs `sa20.out`, `sym7.out`, `sym11.out`, `best27.txt`.

## Setup (proved / reconstructed)
* Residual Gram of d2 vertices u,u' with labels l,l' (two points each): z.z' = 1 - 2[u~u'] - pval, diag 5, where
  pval = 4 + 6a + 2b (a = number of identical points, b = number of lines on which the labels carry opposite points); this equals `pval` of `code99_rigidity.cpp` (**proved** by expanding it; it depends only on the line-matching of labels, so side conventions do not matter).
* A triple = pair (mu,nu,phi) + the 10 outer vertices u_Q = {y,Q} of X_y. Data: pi(u_Q) (non-mu pair of X_x), pi'(u_Q), and a perfect matching rho on the 12 vertices of X_y (incl. (x;y),(x';y)). Legal = column degrees N_x[y][S], N_x'[y][S] exactly as in Lemma 10.5, capacity N[Q][S] >= 1 for the star X_Q that u_Q also lies in, and the induced 49-vertex graph H = N[v] u (34 star vertices) has lambda <= 1, mu <= 2 common-neighbour counts and degree <= 14. This is a *necessary-condition superset* of true triples (so minima are lower bounds for the true minimum within the sample, not exact).
* **Proved**: each star sum is in the kernel of a legal Gram (12 - 2*2 - 64 = 0 mod 7 for each outside vertex), so rank <= 34 - 3 = 31. Generic rank 31 (observed, matches brief).
* **Proved**: any 4-star set (two full lines through v) contains the triple as a principal submatrix, so min rank(4 stars) >= min rank(triples); no separate quadruple search is needed for lower bounds. (I did not search quadruples directly.)
* **Proved**: flat H(7,3) cannot supply a legal triple: an outer vertex u (distance 2 from v, support on two coordinates) is at distance 3 from x, so has no neighbour in X_x, while mu = 2 needs exactly 2. `ham.py` gives pair rank 17, "triple" rank 32 > 31 precisely because the star sums fail to be relations. The twisted G147 has a layer-3 (48 vertices) for the same reason. So the "flat / twisted" families are not legal at three stars (consistent with the brief's remark that they agree with a 99-graph only to radius 2 at the pair level). BvLS (p=3, 11 lines) was not used.

## Results (observed)
1. Random legal triples (300 samples, `sample.cpp`): rank 31: 268, 30: 31, 29: 1. Corank beyond generic follows the 7^{-k(k+1)/2}-type tail, nothing structural.
2. SA-lowered pairs (pair rank 20; `pairsa.cpp`, 152 completions over 4 pairs, all y): triple rank 31: 118, 30: 18. **Pair rank has almost no influence on triple rank.** (SA could not reach pair rank <= 17 in 10 minutes; low pair ranks 14-16 need the symmetric/DFS constructions of the repo.)
3. Pairs invariant under random g = (sigma, tau) of order 2 or 3 (`sym.cpp`, ~100 groups, 60 invariant pairs each, completions: ordinary random, and g-invariant with sigma(y) = y):

| structure | pair rank | min triple rank |
|---|---|---|
| order 2/3 invariant pair, generic completions | 17-20 | 28-29 |
| g-invariant pair AND g-invariant completion (order 2, 4 fixed points) | 18-19 | **27** (several 28-29) |
| order 3 | 18-20 | no invariant completion found within the node budget (limit 150 nodes; incomplete) |

   Minimiser (verified by `verify.py`, independent code): rank 27, y = 10, mu = 9 8 3 2 5 4 7 6 1 0 11 10, nu = 6 2 1 9 5 4 0 8 7 3 11 10, phi = 0 2 8 6 4 5 3 1 7 9 10 11 (full completion in `best27.txt`). Pair stabiliser inside S6 wr Z2 x <swap>: order 16, pair rank 18. Star sums are in the kernel; H has no lambda/mu violation; **but** the 49-vertex H has lambda_2 = 3.40 > 3, i.e. it violates the orchestrator's interlacing condition (lambda_2(H) <= 3). So this minimiser is not extendable to a 99-graph; mult(3)=5, mult(-4)=3, lambda_min = -4 are fine. I did not impose interlacing inside the searches (no eigen-solver in the C++ engine); it would only raise the minima.
4. Rank against stabiliser: triples with g-symmetry (|g| = 2) reach 27-29, asymmetric ones 29-31. A trend of a ~2-4 drop from symmetry, but tiny statistics (one 27, a handful of 28), with 150-node completions that miss most symmetric completions. Order-3 and larger stabilisers are untested for symmetric completions.

## Comparison with targets
Required: min triple rank <= 22 + n (n = 0,2,4,6 give 22, 24, 26, 28). Found minimum over legal (superset) triples: 27 (fails interlacing), 28 with ordinary interlacing unchecked. So:
* g = 36, 38, 40: the smallest rank seen (27) is 5 above 22 and 3 above 24, 1 above 26. Heuristically these values need a triple with corank >= 9, 7, 5 against 31; I saw at most 4. **Not a proof**: the searches sample ~10^4 triples out of ~10^12 x 10^4; the true minimum could be lower (rank 17 pairs show structured configurations beat random ones by 5 in the pair case).
* g = 42 (needs <= 28): consistent with what I found; no contradiction obtained.
* The claim "min over all legal triples >= 23" is **not proved** and not even strongly supported: the gap 22 vs 27 is just 5, the SA/sampling is weak, and the legal set is a superset.

## Honest assessment
Low pair rank does not transfer to the triple (pair 20 -> triple 30/31; pair 17-18 symmetric -> 27-29). The brief's premise that g = 36 forces corank 9 of the third star is therefore a very strong demand, and the direction "symmetry is needed for low triple rank" is mildly supported (symmetric completions give the minimum), but the effect is small. A proof of min >= 23 would need an algebraic bound (e.g. a block of the Gram with provable rank >= 23); the Schur complement of a rank-22 pair is the rigidity CSP (729/729 infeasible already for one star), which is the natural route and is what actually carries weight. Next steps: (i) symmetric completions for order-3 g with fixed y by a CP-SAT instead of random DFS; (ii) include interlacing as a hard filter via a C++ eigensolver; (iii) enumerate exhaustively the pairs with pair stabiliser >= 8 (small set) and all their completions.
