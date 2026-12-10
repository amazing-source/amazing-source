# b9-realrigid: real single-star completion of a line pair

Files here: engine.cpp (engine; `./engine pairs FILE y|-1 NODELIM`, `mat`, `est`), val_mat.py, verify_wit.py,
den.py, realrank.py, g147.py, g147check.py, result files res_*.txt (WIT lines = exact witnesses in b1 triple format).

## Engine
DFS over rho (945 or 9450 matchings) and the (e,e') options of the 10 Y vertices (b1 legality rules), with incremental
LDL^T (double, zero pivot => row must vanish) of K_s = 27I-9A+J (PSD, at most 8 new nonzero pivots beyond H's 36) and
K_r = 44I+11A-2J (PSD, at most 18). Witnesses are checked exactly (Fraction LDL for PSD, flint for rank) and by b1's legality checker.

## Validation (observed)
* `mat` mode vs numpy eigenvalues on 87 49-vertex graphs (b8's 27 three-star completions + 60 b1 triples): 0 mismatches.
* All 27 of b8's completions fail K_s PSD (lambda_min(K_s) between -2.5 and -5.8); every b1 triple tested fails K_s too.
* The real G147 49-vertex subgraphs (pair + a star) fail both K_s and K_r PSD (lambda_min -6.66 / -10.7): consistent with b8.
* Positive control: exact witnesses found (below), all PSD, rank_s <= 44.

## Main structural finding (proved + observed)
Let t = 36 - rank_R K_s[H39]  (generic 0).  K_s[49,49] = pair block + 10 Y rows; the Y-correction Gram C_s (10x10)
always satisfies C_s * 1 = 0 (because f_y=(A+4I)e_y is a kernel vector supported in the 49 vertices; proved), so
rank C_s <= 9 automatically and the s-side rank condition rank <= 44 reads
   36 - t + rank C_s <= 44.
* t >= 1 (real corank of the PAIR itself is >= 1): the rank condition is automatic, only PSD (and legality) remains.
* t = 0: one extra exact coincidence is needed (the reduced 9x9 minor of C_s must vanish).
The r-side (rank <= 54) is vacuous (rank 45 always); r-side PSD never was the binding constraint.

## Numbers (observed)
Real rank of K_s[H39] over random pairs: rank-22 (7-adic): 800/800 have 36; rank-21: 44709 x 36, 96 x 35 (0.21%);
rank-20: 7073 x 36, 139 x 35 (1.9%); lowpairs (b1, low 7-adic rank): 57 x 36, 3 x 35; flat pair: 31; G147: 36.
Engine at y=0 (small budgets, 15000 nodes):
* t=1 pairs, 7-adic rank 21: 94/96 FEASIBLE (2 LIMIT); rank 20: 138/139 FEASIBLE (1 LIMIT); lowpairs t=1: 3/3 FEASIBLE.
  20 witnesses re-verified exactly: PSD both sides, rank_s = 44, rank_r = 45, legal.  All 12 y on 20 pairs: 237 FEASIBLE / 3 LIMIT.
* t=0 pairs: 0 feasible found, 0 provably infeasible, everything LIMIT: 40 rank-22 pairs, 60 rank-21, 60 rank-20, 57 lowpairs, G147.
* Flat pair (mu=nu=P xor 1, phi=id): FEASIBLE in 11 nodes (real rank 31, rank_s 40, exact).
INFEASIBLE was never returned: no pair was excluded.

## Why t=0 cannot be decided this way (observed + heuristic)
* PSD-feasible partial states are abundant: Knuth estimates (rank 22 pair): about 5e18 states at depth 8, about 3e17 full
  rank-9 completions (CAP=9) out of ~1e22 legal; PSD cuts only ~1e-4 to 1e-5.  The depth-9 test needs an exact zero pivot.
* Pivots are rationals with common denominator den(pair) (lcm of K_HH^+ entries): ~3e12 for rank-22 pairs, 1.5e4 for G147,
  540 for flat, 1e6-1e9 for t=1/lowpairs.  Heuristic count of exact solutions ~ N10 * density(0) / den ~ 1e4-1e6 for random rank-22
  pairs (very rough: N10 is 1e17 +- factor 10, density at 0 about 0.5).  So I expect real completions to EXIST for generic
  pairs, but cannot be found by DFS (need ~1e12 leaf tests).  On G147 (den 1.5e4) 1.5e6 nodes (290k depth-8 states) found none,
  which is only mildly below the estimated ~10 hits; not conclusive.
* Consequence (heuristic): the single-star real test does not exclude any pair class; it is the real analogue of "needs one more
  coincidence", exactly as b8 found (mult(3)=3 vs needed 4).  Any real contradiction must come from more stars / the 60 outer
  vertices together (rank <= 8 on 60 vectors is a real constraint: each new outer vertex's norm must equal its projection onto
  the 8-dim span: an exact equality per vertex), not from one star.

## Not done
7-adic single-star at g=36..42 (task 5), joint with real test: not attempted.  No claim of non-existence.
