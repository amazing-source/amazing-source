# Shared brief: exploratory phase on the Conway 99-graph, g ≥ 36

You are one of ~16 exploratory agents. Each has a narrow mission (given in your prompt). This brief is the common
ground. Read it fully, then read the repo sections it points to as needed.

## 0. Etiquette (mandatory)

- Repo: `/home/user/amazing-source/srg-asymmetry` (abbreviated REPO). **Read only. Never edit, never run git
  commands that change anything, never commit.** Write everything into your own directory
  `/tmp/claude-0/-home-user-amazing-source/49131984-2716-5d69-b23f-43f8edf7279d/scratchpad/explore2/<your-name>/`
  (abbreviated OUT). Create it first.
- Do not spawn subagents, do not publish artifacts, do not send messages to anyone.
- Machine: 4 cores, 15 GB RAM, shared by ~16 agents. So:
  - at most ONE CPU-heavy process at a time, run it as `nice -n 15 timeout 900 <cmd>`;
  - single-threaded (`export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`), memory ≤ 2 GB;
  - loops over many configurations go in C/C++ (`g++ -O2`), not pure Python loops;
  - run Python as `python3 -I script.py` (scripts in OUT; `sys.path.insert(0, REPO + '/scripts')` to import repo code).
- Available: numpy, scipy, sympy, networkx, igraph, python-flint (`flint`: exact nmod_mat / fmpz_mat, Smith
  forms via fmpz_mat), pysat, ortools (CP-SAT, LP via GLOP), cvxpy, mpmath, nauty (`dreadnaut`, `geng`).
  No Sage, PARI, GAP, Magma.
- Exploratory phase: basic sanity checks only, no heavy verification, **unless you find something spectacular**;
  then verify it independently (second implementation, or exact arithmetic) before reporting it as such.
- Be honest. Label every claim **proved** (you have a proof), **observed** (computation), or **heuristic**.
  Negative results ("this lever is dead, here is the numeric gap") are valuable. Do not oversell.
- Final deliverable: `OUT/REPORT.md` (≤ 1200 words) plus your scripts and data in OUT. Your final message should
  be a ≤ 500-word summary: the best result, proved vs observed, key numbers, the most promising lead, and an
  honest assessment of whether this direction can reach g ≥ 36 (or g = 34).
- Budget: aim to finish within ~90 minutes of work.

## 1. The problem and what is proved

Γ = srg(99,14,1,2) (Conway's 99-graph problem, open). A = adjacency, spectrum 14¹, 3⁵⁴, (−4)⁴⁴. Every edge lies in a
unique triangle ("line"); each vertex is on 7 lines. Any two non-adjacent vertices have exactly 2 common neighbours.
A² = 12I − A + 2J, i.e. (A − 3I)(A + 4I) = 2J.

Family: srg(2N²+1, 2N, 1, 2), r − s = √(8N−7). Exists for N = 2 (Paley(9) = K₃□K₃, eigenvalues 4, 1⁴, (−2)⁴,
r−s = 3) and N = 11 (Berlekamp–van Lint–Seidel srg(243,22,1,2), eigenvalues 22, 4¹³², (−5)¹¹⁰, r−s = 9).
Open: N = 7 (99), 56 (6273, r−s = 21), 497 (494019, r−s = 63).

**The code.** S = J − I − 2A (Seidel), S² = 49(I+J). C = rowspace of S over GF(7), g = dim C = rank₇(S) =
rank₇(A + 4I) − 1. Smith form of S at 7: 1^g, 7^{99−2g}, 49^g. C is self-orthogonal; col(A+4I) = C ⊕ ⟨𝟙⟩.
- **Proved range: 34 ≤ g ≤ 42, g even.** (g ≤ 42: Milgram/Gauss sums on Λ_s. g ≥ 34: big computation, see below.)
- Eigenlattices L_r = Z⁹⁹ ∩ ker(A−3I) (rank 54), L_s = Z⁹⁹ ∩ ker(A+4I) (rank 44): det L_s = 9·7^g,
  det L_r = 11·7^g; C = red(L_r) ∩ red(L_s). Λ_s = √63·L_s^* is even, Gram 27I − 9A + J on 99 generators (norm 28,
  products −8 adjacent / 1 non-adjacent), disc (Z/9)⁴³ ⊕ (Z/7)^{44−g}. Λ_r = √77·L_r^*: Gram 44I + 11A − 2J,
  disc (Z/11)⁵³ ⊕ (Z/7)^{54−g}. Milgram: δ·i^{44−g} = −1 (δ = Legendre symbol of the 7-adic unimodular part of L_s),
  so g even, and g ≡ 2 mod 4 ⇔ δ = 1. (CODE99.md §3, Thm 10.1.)
- Finite-geometry model (Thm 4.1): 99 isotropic vectors y_v spanning a non-degenerate elliptic quadratic space of
  dimension g over GF(7), y_u·y_v = ±1 (−1 iff adjacent), Σ_v y_v y_vᵀ = 0. Aut(Γ) = stabiliser of the point set.
- Known: |Aut Γ| ∈ {1, 2, 3} (Behbahani–Lam; Crnković–Maksimović; Cesarz–Woldar). The pincer "symmetry is
  excluded" + "consistency forces symmetry" would finish the problem; the second jaw is open.

**Local structure at a vertex v** (Thm 4.2). N(v) = 7 lines {v, x, x'}. The 84 distance-2 vertices are labelled by
pairs {P, Q} of points of N(v) on distinct lines (their two common neighbours with v). The *star* X_x = the 12
distance-2 vertices adjacent to x (labels containing x); stars on different lines meet in one vertex ({x,y}).
W_v = span(y_w, w ∈ N[v]) is non-degenerate of dim 14 (one relation 4y_v + Σ_{x~v} y_x = 0). Residuals
z_w ∈ W_v^⊥ (dim m = g − 14), z_w·z_w = 5, z_w·z_w' = ±1 − w₀·w₀' with w₀·w₀' forced (function `pval` in
`scripts/code99_rigidity.cpp`).

**Theorem 10.9 (local homology).** V = vectors on the 84 distance-2 vertices with zero sum on every star (dim 70).
A₂ = graph on distance-2 vertices, N = A₂ + 4I. Then N maps V to V, N² ≡ 0 on V mod 7, residual Gram on V is −2N,
m = rank₇ N, ker N / im N has dim 98 − 2g = (54 − g) + (44 − g), the same space C^⊥/(C ⊕ 𝟙) at every vertex. Over Q,
A₂|_V has eigenvalues 3⁴⁰, (−4)³⁰ (so N|_V = 7·projection). (A₂ + 4I)M = M(3I − B + J) for the vertex–star incidence
M (84×14); MᵀM has eigenvalues 24, 10, 12 (prime to 7).

**Line-pair configurations.** Fix a line {v, x, x'}. The other 6 lines give 12 points P ∈ {0..11}; P' = P xor 1 is
the other point on P's line (line index P/2). Star vertices (x;P), (x';P), P = 0..11.
- μ = star matching at x: (x;P) ~ (x;μ(P)), a fixed-point-free involution (10395 choices); ν likewise at x'.
- φ = cross matching: (x;P) ~ (x';φ(P)), a bijection (12! choices).
- Symmetry: S₆ ≀ Z₂ (order 46080) acting on the 12 points, plus the star swap x ↔ x'.
  ≈ 10395²·12!/46080 ≈ 1.1·10¹² configurations up to symmetry. A graph contains 693 = 99·7 of them.
- File format (used by all engines): one configuration per line, 36 integers `mu[0..11] nu[0..11] phi[0..11]`
  (optional leading tag). Example files: `REPO/results/code99/rigidity/rank22_random800.txt`.
- **Pair Gram** of the 24 residuals: G = −2(E + wwᵀ) mod 7, w = (𝟙, −𝟙),
  E = [[M_μ + B, Φ + 3I + B], [Φᵀ + 3I + B, M_ν + B]] (B: P↦P', Φ_{P,Q} = [Q = φ(P)]). E is the adjacency matrix of a
  7-regular weighted multigraph on 24 vertices, E = 7I − L (L Laplacian), so G ≡ 2L − 2wwᵀ (Prop 10.7 + remark).
  rank G ≤ 22 always; generic 22. Corank statistics match random symmetric matrices / sandpile groups (no structure)
  except at corank ≥ 3-4, where blocks (orbits of ⟨μ, ν, φ, ′⟩) and local symmetry appear.
  Necessary: rank G ≤ m.
- **Lemma 10.4/10.5, Prop 10.6** (CODE99 §10): equations of relations; the joint μ-skeleton (each outer vertex u,
  60 of them, labels {P,Q} with P,Q among the 12 points on distinct lines, has an *option* (π(u), π'(u)) = the
  non-adjacent pairs of X_x and of X_x' it is adjacent to; counting constraints N_x, N_x', K).
- **Theorem 10.8 (rigidity).** If rank G = m, every outer residual is fixed by its option ⇒ norm-5 and ±1 product
  conditions ⇒ binary CSP over the 60 labels. Engine: `REPO/scripts/code99_rigidity.cpp`
  (`g++ -O2 -o rigidity code99_rigidity.cpp`; `./rigidity configs.txt m [delta 1|-1|0] [nodelimit]`;
  `RIGID_SUB=star:P` or `line:j` restricts to one star/line; `RIGID_DUMP=file` dumps options).
- **Prop 10.10.** At g = 36 + n, a rank-22 pair leaves an n-dimensional correction: z_u = v_u + w_u, w_u ∈ V₀^⊥
  (dim n); the matrix (w_u·w_u') = Z_RR − B G⁺ Bᵀ has rank ≤ n.
- **Observations at g = 36 (m = 22):** for 729/729 random rank-22 configurations, even the 10 outer vertices of a
  single star cannot be placed (`RIGID_SUB=star:0`). Rank-21 lines have one free coordinate, ~1300 options per
  label, and a single star is placeable in general.
- g ≥ 34 came from enumerating all ~3·10⁶ configurations of rank ≤ 18 and killing each (filter + rigidity).
  For g ≥ 36 there are ~10¹² configurations and no relation filter (pairs of rank 22 need no relation).
- **Three stars** (a line pair + a star X_y, y on another line) generically span 31 dims ⇒ would force g ≥ 45. So at
  g = 36, 38, 40, 42 every such triple must have corank ≥ 9, 7, 5, 3 relative to generic. Four stars need even more.

## 2. The two tracks

**Track A — the "better integer" (Chebyshev/Alpöge-type lever).** Alpöge's RH proof (Nov 2026) ran Chebyshev's
divisibility-vs-size argument with a far better integer (derivatives of a CM elliptic function / Hurwitz numbers);
the 1/2 came from balancing two errors. Analog wanted: a NONZERO integer D attached to a 99-graph (or to its local
structure) whose 7-adic valuation is forced to grow with g (or with 98 − 2g, whichever direction gives a
contradiction), while its archimedean size is bounded by real spectral data, so that 7^{v(g)} > |D| for g ≥ 36.

**Track B — route 2.** Prove, without enumerating 10¹² configurations, that three or four stars around a vertex
must have rank > m, or classify the rare configurations that can have low rank (they appear to be symmetric), i.e.
"consistency forces symmetry".

## 3. Calibration: things that are automatically consistent (do not rediscover)

- Anything determined by (n, k, λ, μ, g, δ) alone (genus symbols, det L_s, theta-series spaces, the Smith form of S)
  is consistent by construction except where Milgram bites (g ≤ 42, parity). A lever must use more structure: the
  99 generating vectors, local configurations, induced subgraphs, the combinatorics of λ = 1, μ = 2.
- Principal minors of S, A + 4I, A − 3I: 7-valuation ≥ |X| − rank₇ ≥ |X| − g − 1; real size from interlacing
  (eigenvalues of A_X in [−4, 14], at most one > 3) gives |λ − 3| ≤ 7 per eigenvalue: **exact per-eigenvalue
  balance**, no contradiction. The product formula turns this into a LOWER bound on rank₇ (a lower bound on g):
  Σ_{λ ≠ 3} log₇(7/|λ − 3|) ≤ rank₇(A_X + 4I) ≤ g + 1. Useful only in the "g small" direction.
- An upper bound on g needs a quantity whose 7-divisibility grows with g: e.g. det L_s = 9·7^g ≤ Hadamard product of
  any 44 independent vectors of L_s ⇒ needs integer (−4)-eigenvectors of geometric-mean norm < 5.2 (g = 36); but
  μ ≤ 2 forbids short eigenvectors (heuristic: norms ≥ ~10). Local version: L₋₄(v) = Z⁸⁴ ∩ V ∩ ker(A₂ + 4I), rank
  30, det plausibly 7^m·(unit) — needs mean norm < ~4.2 at m = 22. Density bounds on Λ_s give only g ≲ 55.
  (These are orchestrator estimates — re-derive before relying on them.)
- **New real lever (orchestrator observation, 10 Dec):** by Cauchy interlacing, every induced subgraph H of Γ on h
  vertices has eigenvalue 3 with multiplicity ≥ h − 45 and −4 with multiplicity ≥ h − 55, λ_min(H) ≥ −4,
  λ₂(H) ≤ 3. For the 39-vertex line-pair subgraph N[v] ∪ X_x ∪ X_x', 20000 random (μ, ν, φ) all have λ₂ = 3 and
  λ_min = −4 exactly, generic multiplicities (2, 2): nothing forced. But three stars give h = 49 (need mult(3) ≥ 4),
  two lines (4 stars) give h = 59 (need mult(3) ≥ 14, mult(−4) ≥ 4). The flat H(7,3) ball fails already at three
  stars (mult(3) = 2, λ₂ = 4.18, λ_min = −4.35). Script: `explore2/_orch/ham.py`, `explore2/_orch/interl.py`.

## 4. Test objects (any lever must survive these, with the prime 3 in place of 7)

- Paley(9) = K₃□K₃: vertices Z₃², adjacent iff same row or same column. N = 2, eigenvalues 4, 1⁴, (−2)⁴.
- BvLS srg(243,22,1,2): `sys.path.insert(0, REPO+'/scripts'); from three_seven_243 import bvls; A = bvls()` (numpy
  243×243). Code at 3: rank₃(A + 5I) = 67 (`scripts/bvls_code.py`). Local check of Thm 10.9:
  `scripts/code99_local_homology_check.py` (local rank 44 = 67 − 23; local homology 110; spectrum on V {4¹¹⁰, −5⁸⁸}).
  Caveats at 3: 3 | 243, r − s = 9, S² ≢ 0 mod 3, MᵀM is not invertible mod 3.
- Locally-legit non-examples: the radius-2 ball of H(7,3) (λ = 1, μ = 2 locally, flat) and the twisted geometry
  G₁₄₇ = T(7) (SYMMETRY99.md §1; `scripts/code99_twisted147.py`), which agrees with a 99-graph up to radius 2.
  Useful as negative controls (a lever should kill them) and as sources of legal local configurations.

## 5. Where to read

REPO/CODE99.md: §1 (code), §3 (7-glue, line 164), §4 (local structure, line 215), §5 (Golay/BvLS), §7 (transport,
stars, line 387), §10 (pairs, line 628; relations 733; rigidity 802; "What g ≥ 36 means" 909; Reproduce 995).
Also: THREE_AND_SEVEN.md, MOD7_CODE.md, TWIST99.md (twisted slots ≥ 909), SYMMETRY99.md, DESCENT.md (lattice walks),
PARTIAL_QUADRANGLES.md, FOUR_VERTEX.md, `results/code99/rigidity/README.md`. Scripts: `scripts/code99_*.{py,cpp,c}`,
`scripts/code99_pair_rankdist.cpp` (random configurations: `./rankdist N seed` prints the distribution of
k = 22 − rank; `./rankdist N seed k out` prints the sign-valid configurations with that k as "mu nu phi").
