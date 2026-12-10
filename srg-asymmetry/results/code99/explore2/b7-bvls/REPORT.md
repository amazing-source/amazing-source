# b7-bvls: positive control for the rigidity method on BvLS srg(243,22,1,2), p = 3

Scripts (OUT): `common.py` (GF(3) linear algebra), `setup.py` (graph -> labels, true mu/nu/phi), `step1.py`, `step1b.py`,
`step2.py`, `step3.py` (residual geometry and ranks), `scan2.py` (flatness scan), `three.py` (81-vertex "line pair + one star"
encoding, validated against the graph), `randtest2.py` (random locally-legal configurations), `truestat.py`, `pairrand.py`.
Status: steps 1-2 done, step 3 only partly (no pi/pi' CSP), step 4 answered for the rank form of the test.

## 1. Residual geometry at p = 3 (observed, exact mod 3)
Model: y_w with Gram S = J - I - 2A mod 3 (diag 0, +1 non-adjacent, -1 adjacent; same sign pattern as the 99 case).
rank_3 S = 67 = rank_3(A - I). Both eigenvalues 4, -5 are = 1 mod 3, so (A-I)^2 = 2J mod 3; S^2 is not 0 mod 3.
- The 23 vectors y_w, w in N[v], are linearly independent (rank of their rows of S is 23). But their Gram has rank 13 only.
  So W_v is degenerate: radical R = W_v cap W_v^perp has dim 10, spanned by y_x + y_x' - y_a - y_b for pairs of lines through v.
  No orthogonal projection onto W_v exists. This is the structural difference from p = 7 (W_v nondegenerate, dim 14).
- Dimensions: W_v^perp = 44 (this is the "local rank 44" of the brief), contains R (isotropic, dim 10).
  The canonical nondegenerate residual space is R^perp/R, dim 34. If one takes a nondegenerate 13-dim W0 inside W_v
  (random 13 of the 23 vertices), W0^perp has dim 54 and the residuals z_u (u in D2) have Gram of rank exactly 54,
  but their norms depend on the choice of W0 (modulo R): norms take values 0,1,2, not a constant like 5.
  So the right p = 3 analog of "residual Gram" is: the Gram of V-combinations (zero star sums), form = restriction of S,
  radical-aware, rank 34 (= 44 - 10); equivalently work with the raw Gram S on N[v] + stars. There is no canonical single-vertex
  residual norm.
- Counts: 220 distance-2 vertices, stars of 20, 10 matched pairs per star, outer = 180 labels, pi, pi': outer -> 180
  non-adjacent pairs of each star (bijections, same combinatorics as 99).

## 2. True lines (observed)
- Every one of the 891 (vertex, line) pairs scanned (every 3rd vertex x 11 lines) is FLAT: mu = nu = B (P -> P xor 1)
  and phi = id, in the labelling where P' is the other point of the line. So the true configuration is the Hamming-type one.
  (The brief calls this the Hamming configuration, rank 17 at 99.)
- True pair (N[v] + X_x + X_x'): 63 vectors, Gram rank 40, span dimension 50 (13 relations), in a 67-dim space.
  So the pair is NOT rigid: correction n = 67 - 50 = 17 dims, not 44 - 38 = 6. The brief's "<= 38 against 44" must be
  read in the 44 = dim W_v^perp picture with R, which gives a different bookkeeping; in either picture the pair is far from saturating.
- Adding one star X_y: 81 vectors, Gram rank 58, span 62. Two lines (four stars): 101 vectors, span 63 of 67.
  The flat true configuration never saturates the space locally, because of the many relations.
- Consequence: the Prop 10.8 mechanism (every outer residual fixed by its Gram row) cannot be tested on one line pair at BvLS.
  Rigidity needs span = whole space, which here occurs only with essentially all of D2 (rank of N[v] + D2 rows = 67).
  The pair-level ratio (pair Gram rank)/(code dim) is 40/67 true and ~60/67 generic at BvLS, versus 36/36 generic at 99, g = 36.
  Hence BvLS is a different regime: 24 residuals vs m = 22 at 99; 40 vs 44 (W^perp) or 54 (W0^perp) here.

## 3. Positive control actually run: the rank-bound form (observed)
I did not implement the full pi/pi' norm-and-product CSP (it needs the rigid regime, which does not occur locally at BvLS, see above).
I ran the necessary condition that the CSP refines: all vectors live in a 67-dim quadratic space, so the Gram matrix of any vertex set
must have rank <= 67 (proved: a Gram matrix of vectors in a space of dim 67 has rank <= 67). Test set T = N[v] + X_x + X_x' + X_y (81 vertices).
- True configuration (6 choices of v, line, y): rank 58 <= 67: feasible. (the encoding was checked to reproduce the induced
  graph exactly, `three.py`.)
- Random configurations: random matchings mu, nu, mu_y, bijection phi, and random bipartite cross-adjacencies H(x,y), H(x',y)
  with the BvLS degree pattern (2 neighbours per star vertex in a neighbouring star, nonadjacent; the shared vertices (x;y), (x';y)
  handled), accepted only if every pair of T-vertices has <= 1 (adjacent) / <= 2 (non-adjacent) common neighbours inside T
  (local lambda = 1, mu = 2). 60 samples: ranks 77 (21) and 78 (39). So 60/60 are infeasible (rank > 67); probable rate ~100%.
  (Uniform random pair alone, 400 samples: rank 57-62, i.e. always <= 67 and always > 40: pair is feasible but generic.)
- Partially structured: flat pair (mu = nu = B, phi = id, rank 40) with random mu_y and cross-H: rank 72-74, 60/60 infeasible.
  Fully flat matchings (mu = nu = mu_y = B, phi = id) with random legal cross-H: rank 72-74, 60/60 infeasible. So the truth
  needs the specific cross-adjacency H (the transport), not only flat matchings.
Limits: the rank test is weaker than the 99 engine (no norm/product/bijectivity). It does not prove the stronger system accepts the truth;
but the true configuration is feasible for any necessary condition by construction, provided the formulas are right, and
I did not verify the formulas for outer options at p = 3.

## 4. Interpretation
- Observed: the method (in its rank form) separates the truth from random on BvLS: truth 58 vs random 77-78 against a bound of 67.
  Random locally-legal three-star configurations fail essentially always; the truth passes. The control does not show a false rejection of a true structure.
- The 99 observation at g = 36 (pair rank 22 = m, 729/729 random configurations cannot place a single star) corresponds to "pair + one star":
  generic span 45 > 36 by the brief's count. The BvLS data support the picture "generic configurations fail, as expected": random three-star
  configurations fail by 10-11 over the bound, the true one is 9 under it.
- Therefore the 729/729 observation is about generic configurations and carries no information about rare ones.
  What matters at g = 36 is whether a structured (flat or near-flat) configuration passes. At BvLS the surviving one is the flat one,
  with Gram rank far below generic (40 vs ~60 for the pair), by a factor from many relations (13 among 63 vectors).
- Heuristic: a 99-graph with g >= 36 would need low-rank, relation-rich, structured configurations at all 693 line-vertices,
  a structured-enumeration question, not a random one. The Hamming pair is already excluded at 99 (brief).
- Caveats: p = 3 has S^2 != 0 and W_v degenerate, so the transplant is of the rank/dimension logic, not of the norm-5 CSP.
