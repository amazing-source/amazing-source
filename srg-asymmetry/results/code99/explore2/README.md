# Exploratory phase, 10 December: sixteen levers for g ≥ 36

Sixteen parallel exploratory agents tested levers for the open range 36 ≤ g ≤ 42 of CODE99 §10.
- Track A looked for a Chebyshev-type "better integer": forced 7-adic divisibility played against an archimedean size
  bound.
- Track B worked on route 2: rank bounds for three or four stars, and whether consistency forces symmetry.

All started from `BRIEF.md`. Basic checks were run on Paley(9), on BvLS srg(243,22,1,2), and on the locally legal
non-examples H(7,3) and G₁₄₇. There was no heavy verification. The durable conclusions are written up in CODE99 §10,
"Levers tested", and the parts promoted to `scripts/` are listed there.

Each folder holds the agent's scripts and, where it could write one, its `REPORT.md`. Several agents were not allowed
to write report files; their findings are summarised below. Scripts may contain absolute scratch paths. They are
exploratory and not reviewed, unless they were promoted to `scripts/`.

Labels: **P** proved, **O** observed, **H** heuristic.

## Track A: the better integer

| agent | finding |
|---|---|
| a1-inventory | **The direction principle (P).** Minors, characteristic coefficients, resultants and Gram determinants of matrices ≡ S mod 7 have v₇ ≥ k − g − 1, which decreases in g. Their size is fixed by the spectrum, which does not see g. So they bound g only from below; the best natural one, e₃₇ on the line-pair subgraph, gives g ≥ 34. Covolumes (det L_s = 9·7^g) grow with g, but need integral eigenvectors of geometric-mean norm < 5.2, while BvLS's are 30–56. g is invisible at the archimedean place. Also (P): an eigenvector of an induced subgraph extends by zero (eigenvalue −4; eigenvalue 3 if sum-zero). |
| a2-lattices | **Local determinants (P):** det L₋₄(v) = 2²¹·7^m and det L₃(v) = 3⁸·5⁶·7^m. **Short vectors (O):** a CP-SAT relaxation shows norm ≥ 14 (−4) and ≥ 12 (3), while Hadamard needs geometric-mean norm < 6.8 and < 4.6 at m = 22. So geometry of numbers is dead. BvLS calibration: local 3-parts 3¹³² = 3^(3·44). |
| a3-classes | **(P)** δ = (−1)^{g/2+1}, and W_v^⊥ is hyperbolic for every even g. **(O)** disc(V₀) of rank-22 pairs is random, a 50/50 split over 1.3·10⁵ configurations. That is a free factor-2 filter at g = 36 that the engine computes but does not use. Nothing measurable for g ≥ 38. |
| a4-spectra | **(P)** A₂ has spectrum 12¹ 3⁴⁰ (−2)⁶ 0⁷ (−4)³⁰. E_full has spectrum 112¹ 42⁶ 28⁷ 7⁴⁰ 0³⁰ (all divisible by 7). L(L − 217I) = −11760·I forces the Smith form 1^m 7^{70−2m} 49^m, which is consistent by construction. **(O)** No local integer gives a gap; valuation and size balance up to a constant of about 7^10. |
| a5-codelp | **(O, exact rational LP)** The Delsarte/MacWilliams LP with all forced words (weights 26, 75, 98, 99 in C; weight 15 and C + ⟨𝟙⟩ in C^⊥) is feasible for every even g from 34 to 42, with slack of order 7^g. At g = 36 it stays feasible with a million times the forced weight-26 count. The BvLS analogue (span{S_u − S_v}, dimension 66) is feasible. Calibrated on the ternary Golay code. |
| a6-literature | See the leads below. No literature route reaches g ≥ 36: parameter-level arguments are consistent, and p-rank and Smith-form criteria do not see the 7-rank. The live leads are star complements / Euclidean representations and the Azarija–Marc workflow (arXiv:1509.05933). Ishida (arXiv:2606.29183, Prop. 8.7): an automorphism of order 3 either fixes no vertex or fixes exactly a triangle. |
| a7-product | **(P)** The 2-, 3- and 11-adic Smith structure of A, A − 3I and A + 4I does not depend on g. Only the 7-adic part does. Adding primes does not break the per-eigenvalue balance. **Local Milgram (P):** V, L₃ and L₋₄ are even, and Gauss sums give i^m·ε = 1, which is the global δ relation again. The same local determinants as a2. |

## Track B: route 2

| agent | finding |
|---|---|
| b1-triple | **Triple Gram (P):** for a rank-22 pair and a third star X_y, rank = 22 + rank Σ, with Σ a 10 × 10 Schur complement and 𝟙 ∈ ker Σ. So g = 36 needs Σ = 0, and g = 38, 40, 42 need rank Σ ≤ 2, 4, 6. **(O)** Generic triple rank is 31, and the extra corank behaves like a random symmetric matrix over GF(7) (19 456 legal triples). **(H)** The expected number of triples with the needed corank is about 5·10⁻⁴ at g = 36 and 10¹¹ at g = 38. The validated generator is `triplegen.cpp` / `triple.py`; its format is in `triple.py`. |
| b2-symmin | **(O)** The lowest triple rank found is 27, from an order-2-symmetric configuration with pair stabiliser 16, against the 22 needed at g = 36. That triple violates interlacing (λ₂ = 3.40). Symmetry lowers rank by 2–4. H(7,3) and G₁₄₇ give no legal triples. |
| b3-symplace | **(O)** At g = 36, symmetric rank-22 lines place no star: 160 of 161 infeasible plus 1 LIMIT, over stabilisers of order 2–24, and 60 of 60 at other point orbits. All structured presets fail too. So consistency does not select symmetry at the star level; symmetry only lowers rank. The largest stabiliser seen is 24 at rank 22, 144 at rank 21 and 768 at rank 20. 27 540 symmetric configurations are in `data/`. |
| b4-rank21 | **(O)** At g = 36, rank-21 lines are as tight as rank-22 ones: about 380 options per label and pair compatibility 0.243. A star is infeasible in 61 of 62, with the 62nd hitting LIMIT. A rank-20 prototype (`rig3.cpp`, non-degenerate case) gives 30 of 30. **(H)** The first moment O^n·p^{n(n−1)/2} crosses 1 at n ≈ 9.4. This corrected CODE99 §10 (commit dd0b7f2). |
| b5-ncorr | **(O)** The n-dimensional correction CSP of Prop 10.10 (`ncorr.cpp`, validated on planted solutions) places single stars at n = 2, 4, 6. Refutation trees for a line are estimated at 10¹³ to 10³⁸ nodes. **(H)** The first moment puts the contradiction at about 10, 15, 20 and 25 outer vertices for g = 36, 38, 40 and 42, and at about 10⁻⁶⁵⁰ expected solutions for all 60. |
| b6-discharge | **(P, checked on Paley(9), BvLS, T(7), T(5)×H(2,3))** ΣF = 3·Flat and Σ fix φ = 6·#prisms = 2·Flat, summed over the configurations of a graph. **(O)** Every class forced by counting holds 5·10¹¹ to 8.7·10¹¹ of the ~8.7·10¹¹ valid configurations. Counting up to order 8 admits the generic twisted configuration. |
| b7-bvls | **(O)** Every line of BvLS is flat (μ = ν = ′, φ = id). At p = 3 the span of N[v] is degenerate (rank 13 of 23). A necessary rank test (≤ 67) keeps the true line-plus-star configuration (rank 58) and rejects 180 of 180 random ones. |
| b8-interlace | **(P)** 27I − 9A_H + J is PSD of rank ≤ 44 on every induced H. **(O)** All 27 random legal line-plus-star completions violate it (λ₂ ∈ [3.28, 3.52]), and so does G₁₄₇. BvLS meets mult(4) = |H| − 111 exactly from 3 lines on. |
| b9-realrigid | **(P)** f_y gives C_s·𝟙 = 0 automatically. If the pair's real rank is 35 (t = 1), the rank condition holds automatically. **(O)** For t = 1 pairs (0.2% of rank-21, 1.9% of rank-20) and the flat pair, exact real completions exist and were found at once. Generic t = 0 pairs give LIMIT. **(H)** About 10⁴–10⁶ exact completions per generic pair, so the real single-star test cannot reach g ≥ 34 alone. |

## Literature leads (a6)
1. Star complements and Euclidean representations: an eigenvector supported on an induced subgraph is global. No paper
   applies this to the 99-graph or to Moore-57.
2. Azarija–Marc, arXiv:1509.05933 (no srg(75,32,10,16)): build a large induced structure, then do a clique search over
   admissible neighbourhood vectors b with bᵀ(3I − A_H)⁻¹b = 3.
3. Ishida, arXiv:2606.29183: the trace identity tr(x|L) = rank E[F] mod p, and Prop. 8.7 on automorphisms of order 3.
4. Natal–Al-saadi, arXiv:2610.16266 (abstract): the remainder spectrum 12, −4³⁰, 3⁴⁰, −2⁶, 0⁷ equals that of A₂.
5. Liao–Yu, arXiv:2609.37901: multipoint SDP certificates for smallest eigenvalue −3, not directly applicable.
6. Recent: Keramatipour arXiv:2604.23037 (SAT), Thakkar–Severini arXiv:2608.11211, Reimbayev arXiv:2409.10620 and
   arXiv:2508.03377. None excludes existence.

`_orch/` holds the orchestrator's quick checks. It has the line-pair interlacing statistics (`interl.py`), the
H(7,3) local subgraphs (`ham.py`), E_full on pairs (`efull.py`), the per-option real norm filter (`realnorm.py`), and
the Smith form of the real pair Gram (`snfK.py`).
