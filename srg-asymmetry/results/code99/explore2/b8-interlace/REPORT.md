# b8-interlace: interlacing / star-complement constraints on multi-star configurations

Scripts in this directory: gen3.py (CP-SAT generator of legal three-star configurations, plus an experimental
cutting-plane mode), cutrun.py, spec.py, sub.py, w3.py, bvls_cal.py, g147_cal.py. Data: three_star.jsonl (24 configurations).

## Setup
Vertices: v, x, x', 12 points, X_x, X_x', plus the 10 new vertices u_Q of X_y (y = point 0 by the S6 wr Z2 symmetry), h = 49.
Legality constraints (necessary in any srg(99,14,1,2)):
- adjacent pairs have <= 1 common neighbour inside H, non-adjacent pairs <= 2;
- for pairs containing a "full" vertex (v, x, x', y: whole neighbourhood inside H) the count is exact;
- X_y has induced degree 1;
- deg <= 14.
Because these are only necessary, the legal set is a superset of the realisable one, so "no legal configuration passes"
would still prove non-existence, while "random legal ones fail" is only a statement about the superset.

## Results
1. **Eigenvectors in the line pair (proved).** The two 3-eigenvectors of H39 are the sparse vectors w_x = (-3 at v, +3 at x,
   -1 on the 12 points, +1 on X_x), and likewise w_x'. They are global eigenvectors of any 99-graph (consistent with the
   orchestrator's f_u - f_v). They persist in every legal three-star configuration, which gives (3 star vectors w_x, w_x', w_y).
   Observed: the three-star H always has m3 = 3, mult(-4) = 3, so m3 >= 4 needs exactly one extra, non-local eigenvector.
2. **Random legal three-star configurations (observed).** I used 24 of the 25 pairs CP-SAT could complete; at least 1 of
   the first 5 random pairs was provably non-extendable under the legality constraints alone (CP-SAT INFEASIBLE).
   - 0/24 satisfy lambda_2 <= 3; lambda_2 lies in [3.276, 3.52], mean 3.40.
   - Each configuration has 2-4 eigenvalues > 3, so the violation is not marginal.
   - mult(3) = 3 in 24/24, so 0/24 reach the required 4. lambda_min = -4 exactly in all.
   - Restriction to two stars on different lines (38 vertices): lambda_2 = 3 in most, but 3.01-3.02 in some, i.e. already
     violated there.
   So the fraction of random legal three-star completions passing is below ~1/24 (i.e. observed 0); it is probably tiny.
   The sampler (random objective on CP-SAT) is not uniform.
3. **Pair-level filter: undecided.** I tried to decide, per pair (mu, nu, phi), whether ANY extension has lambda_2 <= 3
   by Benders cuts: the cut f^T(27I - 9A_H + J)f >= 0 is linear in the unknown edges for fixed f. The master's lower
   bound on the maximum violation rose slowly (-17.6 to -9.2 in 10 rounds) and did not reach 0; inconclusive. So I cannot say
   whether the pair (mu, nu, phi) must be special. No two-line (h = 59) statistics were produced, because even three-star
   completion is unsolved. This is the main open item.
4. **Sharper PSD form (proved):** 63 E_4 = 27I - 9A + J is PSD of rank 44 (the Gram matrix of Lambda_s), so the
   principal submatrix 27I - 9A_H + J on H is PSD with rank <= 44. This is sharper than rank(A_H - 3I) <= 45 and is the form
   used in the cuts.
5. **Calibration, BvLS (observed, exact ranks).** For N[v] plus stars of k lines: mult(4) = h-111 exactly (20 at h = 131, 48 at
   h = 159, 72 at h = 183), mult(-5) = h-133 + small slack; lambda_2 = 4 and lambda_min = -5 always. The bounds are
   vacuous for h <= 111, which includes line-pair and three-star there (mult(4) = 2, 3), so the true graph is tight (equality)
   on the sparse star-vectors from three lines onwards. In the 99-graph the bound bites much earlier (h = 49).
6. **Calibration, G147 = T(7) (observed).** The pair H39 passes (3.0, -4.0, mult 2/2), but all 84 three-star subgraphs
   at the base vertex fail: lambda_2 = 3.739, lambda_min = -4.215, mult(3) = 0 (need 4). Two lines: 3.942, -4.324, mult 0 (need 14).
   Three lines: 4.34, -4.618, mult 0 (need 30). So interlacing kills G147 already at one line plus one star (it is a
   negative control that the lever is nontrivial; H(7,3) also fails there).
7. **7-adic side (observed, 4 samples only):** rank_7(A_H + 4I) = 45-46 for the first 4 three-star configurations. This is not compared
   with g + 1 beyond that; the 7-adic combination was not pursued.

## Assessment
- Interlacing is a very strong filter on completions of a line pair plus a star: random legal completions fail by a wide
  margin (observed). Together with the sparse-vector structure this is the real-rank analogue of the 7-adic obstruction.
- I did not establish that a pair-level constraint exists; the cutting-plane decision procedure (gen3.py with cuts=True) is
  a viable tool but needs a faster master (e.g. a SAT/ILP with native propagation, or a C++ DFS) to converge.
- No non-existence claim.
- Suggested next step: a C++ DFS over u_Q neighbourhoods (2 in X_x, 2 in X_x', 1 partner) with incremental
  lambda_2 bounds via the PSD cut on partial assignments; or the real-rigidity CSP of the orchestrator on rank-45 survivors.
