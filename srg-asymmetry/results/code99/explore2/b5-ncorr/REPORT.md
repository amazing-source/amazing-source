# b5-ncorr: the n-dimensional correction CSP of Prop 10.10 at g = 38, 40, 42

Files: `ncorr.cpp` (solver, estimators, synthetic mode), `firstmoment.py`, `d14.py`, `runall.sh`, `res_*.txt`, `grow_n2_d1.txt`, `stats_n2.txt`.
Build: `g++ -O2 -o ncorr ncorr.cpp`.

## 1. What was built

`ncorr` reuses the option machinery of `code99_rigidity.cpp` (Gram rows b_u, relation test, zero filters, v_u·v_u' = bJ_u·hb_u'), with these changes.

* **No norm filter.** Each option (e,f) of a label keeps its v-norm, giving ν = 5 − v·v ∈ GF(7). Rank-22 pairs have about 2700 options per label, against about 14 at n = 0.
* **w-vectors in an explicit space.** W = V₀^⊥ is GF(7)^n with the form diag(1,…,1,d). The class is disc(W) = δ·disc(V₀), where g ≡ 2 mod 4 ⇔ δ = +1.
  * d14.py shows disc(W_v) is a square, so disc(W_v^⊥) = δ.
* **Constraints.**
  * w_u·w_u = ν_u.
  * w_u·w_u' = (1 − p0 − val) − 2a, with adjacency a ∈ {0,1}. A common-neighbour count c allows a = 0 if c ≤ 2 and a = 1 if c ≤ 1.
  * e and f are all-different.
  * The bijection onto-ness check of the engine is dropped. This keeps the infeasibility verdicts valid, but a FEASIBLE verdict does not certify a full solution.
* **Search.** Backtracking over (label, option, w), with MRV and forward checking.
  * Before the vectors span W, every candidate vector is enumerated.
  * After n independent vectors, w is unique for each choice of the 2^n basis adjacency bits. The norm and the 2-valued products with all earlier vectors are then tested.
* **Witt reduction.** The chosen vectors are kept up to O(W). If the span of the chosen vectors is non-degenerate, only one representative per orbit of the new vector is tried. These are a nonzero vector of the given norm, and for norm 0 also zero and one nonzero isotropic vector. In the degenerate case everything is enumerated.

## 2. Validation

* **Synthetic planted instances** (observed).
  * Setup: random quadratic space over GF(7), n = 1..6, 9–16 items, 3–6 options each. A random solution is planted, including zero, isotropic and dependent vectors (`./ncorr synth n NL O seed 1 limit class degen%`).
  * Result: the planted solution was found, and an independent verifier confirmed all norms and products, in every run I recorded (about 20 runs).
  * Control: with nothing planted, random instances come out INFEASIBLE.
* **Witt reduction against brute force** (observed). Over 26 seeds × 2 values of n, the verdicts of the reduced search and of the full enumeration of all t (`NOWITT=1`) were identical. The `diff` loop printed no mismatch.
* **Cross-check with the real engine** (observed).
  * Setup: n = 1 on rank-21 pairs, m = 22, `star:0`, both δ.
  * Result: the engine and `ncorr` agree on 12/12 configurations at δ = +1. At δ = −1 the engine said INFEASIBLE on 12/12 and my own run did not finish before I killed it.
  * Caveat: all verdicts there are INFEASIBLE, so this is weak evidence for the feasible side. The synthetic runs cover that side.

## 3. Results on random sign-valid rank-22 configurations (800-config file)

| n (g) | δ | single star (10 outer) | single line (20) | full 60 |
|---|---|---|---|---|
| 2 (38) | +1 | FEASIBLE on 3 of 5 configs (5·10⁴, 1.5·10⁵, 5.8·10⁵ nodes). The other 2 hit the 3·10⁵ node limit. | LIMIT (not decided) | LIMIT (not decided) |
| 4 (40) | −1 | FEASIBLE on 3/3 in 11–17 nodes | LIMIT | LIMIT |
| 6 (42) | +1 | FEASIBLE on 3/3 in 11 nodes | LIMIT | LIMIT |

* **Contrast with g = 36.** At n = 0 a single star is infeasible on 729/729 configs (known). A star at n ≥ 2 is feasible almost immediately for n = 4, 6 and after about 10⁵ nodes for n = 2 (observed).
* **Growth at n = 2** (`grow_n2_d1.txt`, labels added in lexicographic order, 4·10⁶ node limit):

| config | K = 10 | K = 11 | K = 12 |
|---|---|---|---|
| 1 | FEASIBLE | FEASIBLE, 2.9·10⁶ nodes | LIMIT |
| 2 | FEASIBLE | FEASIBLE, 8.6·10⁵ nodes | (not reached) |

  The node count grows by roughly ×20–60 per added label.
* **No configuration was decided at K ≥ 12 within 4·10⁶ nodes at any n.** The number of outer vertices needed for a contradiction was never reached by exhaustive search, so it is only estimated below.

### Knuth tree-size estimates (40 dives, 2 configs; high variance, observed order of magnitude only)

| n | star, log₁₀(tree) | star, est. # solutions | line, log₁₀(tree) | full, log₁₀(tree) |
|---|---|---|---|---|
| 2 | 13.7 | 0 found | 13.7–14.3 | 12.5–13.6 |
| 4 | 23.4–23.7 | ~10²³ | 22.6–25.4 | 21–24 |
| 6 | 33–36.5 | 10³³–10³⁶ | 37–38 | 33–36.5 |

* The peak sits at depth 6 (n = 2), 8–9 (n = 4), 10–12 (n = 6).
* The branching is essentially unconstrained at depth ≤ n + 4. This is the structural reason the CSP is slow: the first n + 4 or so outer vertices are free parameters.

## 4. How many outer vertices are needed (heuristic first moment)

`stats` gives O ≈ 2670 options per label and an average of α = 1.683 allowed adjacency values per pair (6% of pairs have no allowed value; a = 1 is never allowed without a = 0). The ν-histogram of options is uniform over GF(7).

For K labels, E[#solutions] ≈ O^K · α^C(K,2) · 7^−(K−n)(K−n+1)/2 (`firstmoment.py`). The last factor is the codimension of the rank ≤ n locus among symmetric K×K matrices over GF(7).

| g (n) | first K with E < 1 | peak of E | E at K = 20 | E at K = 60 |
|---|---|---|---|---|
| 36 (0) | **10** | 10^6.7 | 10^−66 | 10^−941 |
| 38 (2) | 15 | 10^16.1 | 10^−33 | 10^−840 |
| 40 (4) | 20 | 10^26.7 | 10^−3.4 | 10^−743 |
| 42 (6) | 25 | 10^38.5 | 10^+22.8 | 10^−649 |

* **Calibration (observed).** n = 0 predicts K* = 10 and the star is infeasible on 729/729; n = 1 on rank-21 pairs (O ≈ 380) predicts infeasible and the engine agrees.
* **Reading.** The first-moment predictions are K* ≈ 15, 20, 25 at g = 38, 40, 42. The orchestrator's 20, 25, 30 are about 5 higher. The first-moment count ignores structure (heuristic), so I do not claim to resolve that difference.

## 5. Does the CSP decide quickly, and what does full enumeration cost?

**No.**

* **Tree size of a refutation.**
  * The tree peaks at about 10¹³ to 10¹⁴ nodes at n = 2 and about 10²³ to 10²⁵ at n = 4.
  * At n = 6 the estimate is 10³⁶ to 10³⁸, though that is a lower-bound-type estimate.
  * A refutation must go to depth about 15 to 25, so these are not upper bounds on the work either.
* **Cost per configuration.**
  * At g = 36 one star dies in about 10³ nodes, which is milliseconds.
  * At g = 38 the cost is ≳ 10¹³ nodes, about 10⁸ s on one core at ~10⁵ nodes/s.
  * At g = 40, 42 it is ≥ 10²³ nodes.
* **Full enumeration at g = 38–42.** With about 10¹² configurations, the route costs more than 10²¹ node-seconds. This is not comparable with g = 36, where it is about 10¹² configurations × ~1 ms.
A smarter decision procedure would be needed to prune the first n + 4 free choices:
* an algebraic elimination of the basis choice;
* a Gram-completion argument using the nested low-rank structure;
* or a restriction to the rare low-rank configurations (the Track-B plan).

## 6. Structural reasons for failure

* **Norms forcing isotropic vectors (proved, but weak).**
  * 1/7 of all options have ν = 0, which forces w = 0 or w isotropic.
  * At n = 2 with disc(W) square, W is anisotropic (disc square ⇒ −disc non-square), and those options force w = 0. Then all their products with other labels must vanish, which has probability 2/7 per partner.
  * This removes a small fraction of options only. A star was FEASIBLE in the observed configurations of both classes.
  * Rank-22 configurations: disc(V₀) is a square in 24 of 60 configurations (stats file) and a non-square in 36.
  * At n = 0 and g = 36 (δ = −1) the class alone needs disc(V₀) non-square: it rejects about 40% of the 60 sampled configurations before any search. This was not tested on the 729 star runs.
* **No obstruction found at the star or small-subset level for n ≥ 2** (observed). Failure is statistical: a count of codimension (K−n)(K−n+1)/2 against about 4 + 0.27·K/2 digits of freedom per label.

## 7. Caveats (short)

* The bijection onto-ness and the global conditions (Σ y yᵀ = 0, the geometry beyond one vertex) are not imposed.
* The disc(W) = δ·disc(V₀) class assumes the Thm 3.2 statement quoted in the brief and d14 = square (computed).
* Random pair configurations are used rather than actual graph configurations.
* Knuth estimates: 2 configs, 40 dives, order of magnitude only.
