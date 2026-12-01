# Twist in strongly regular graphs with λ = 1, μ = 2

Working notes, 30 November 2026. They continue CODE99.md §7–§8 and SYMMETRY99.md.

**Setting.** An srg(2N²+1, 2N, 1, 2) is a (1,2)-geometry of diameter 2 with N lines per point. The feasible
cases are N = 2, 7, 11, 56, 497 (9, 99, 243, 6273 and 494019 vertices). The graphs on 9 and 243 vertices
exist; the others are open. N = 7 is Conway's 99-graph.

**Transport and twist.** At an edge ux on the line L, the *transport* pairs the N − 1 other lines at u with the
N − 1 other lines at x (CODE99.md §7). A line M at u is *flat* at ux if both points of M are adjacent to the
two points of one line at x. Equivalently, the 4-cycle u−y−z−x with y ∈ M closes into a prism: the third
points of the two opposite lines are adjacent. Otherwise the 4-cycle is a *twisted quadrilateral*.

- The total twist is n₃ = Σ_{edges} (N − 1 − number of flat lines). It is exactly the number of induced
  twisted quadrilaterals (a 4-cycle abcd with lines abe and cdf, e ≁ f).
- Reimbayev (arXiv:2409.10620) proved that the number of induced hexagons is (1/12)nk(k−2)(2k²−21k+53) + n₃
  in every srg(n,k,1,2), and conjectured n₃ = 0. He cites Makhnev (1988) for "no 99-graph with n₃ = 0"; we
  could not locate that paper.
- The 9- and 243-vertex graphs have n₃ = 0 (they are flat).
- A flat graph in which any three lines through a point close into a 3×3×3 cube is covered by a ternary
  Hamming graph. 99, 6273 and 494019 are not powers of 3, so such graphs cannot exist for the open cases.
- For N = 7, Theorem 1 proves that a 99-graph must twist without the cube assumption.

**Results.**

1. **Theorem 1** (proved). Every 3×3 grid in a 99-graph is a perfect dominating set, and no 99-graph has all
   transports flat. This repairs the proof sketch of CODE99.md Proposition 7.1, which assumed tacitly that
   three lines through a point close into a cube.
2. **Linear local counting does not bound the twist** (observed, exact). Frequencies of all induced
   subgraphs up to order 8 (916 types at order 8) satisfy 7869 linear identities with 9 free parameters.
   Over this polytope n₃ ranges over the whole interval [0, 4158] for N = 7 (and [0, 26730] for N = 11).
3. **The second moments force twist** (computer-assisted). Adding the positive-semidefinite moment
   conditions of a finite-n flag algebra at order 8 gives

       n₃ ≥ 909   for every srg(99,14,1,2),

   while the same computation for N = 11 allows n₃ = 0, as it must for the 243-vertex graph.
   - The bound is certified exactly: an identity n₃ − L = Σ λ_j g_j with rational λ_j ≥ 0, seven density
     terms and two positive-semidefinite cuts. Both cuts come from one root configuration: a path of length 2
     together with a fourth vertex adjacent to none of its three vertices, extended by two vertices.
   - So at least 909 of the 4158 transport slots (21.9%) are twisted. Equivalently there are at least
     210 195 induced hexagons, and at most 1083 induced prisms.
   - Reimbayev's conjecture n₃ = 0 therefore fails for every hypothetical 99-graph by at least 909.

Status labels as in CODE99.md: **proved**, **observed** (computation), **cited**.

---

## 1. Grids in a 99-graph

A *grid* is an induced 3×3 rook's graph whose six lines are lines of Γ. Two intersecting lines lie in at most
one grid: its four corners are the second common neighbours forced by μ = 2.

**Lemma 1.1** (proved). In an srg(99,14,1,2), every vertex outside a grid G has exactly one neighbour in G.

*Proof.*
- A vertex u ∉ G has at most one neighbour in G. Two adjacent neighbours would put u on a grid line. Two
  non-adjacent ones have both their common neighbours inside G.
- Each point of G has 14 − 4 = 10 neighbours outside G. These 90 vertices are distinct, by the first point.
- 9 + 90 = 99, so every vertex outside G is one of them. ∎

The identity 9 + 9(2N − 4) = 2N² + 1 holds only for N = 2 and N = 7. In the 243-vertex graph grids are not
dominating.

So each grid G defines a projection π_G: V → G. A vertex outside G goes to its unique neighbour in G.

**Theorem 1** (proved). In an srg(99,14,1,2) not every transport is flat; that is, n₃ ≥ 1.

*Proof.* Suppose every transport is flat.
1. Then any two intersecting lines L, M at a vertex lie in a grid. Flatness at the four edges from the
   centre to the other points of L and M closes L and M into a grid (CODE99.md §7).
2. Fix a vertex g and four lines a, b, c, d through it, with points a^±, b^±, c^±, d^±. Let G_ab and G_cd be
   their grids. Then G_ab ∩ G_cd = {g}. Write x(p, q) for the corner of the grid through p and q, and π for
   the projection onto G_ab.
3. π(c^±) = π(d^±) = g. A corner x(c^ε, d^η) of G_cd is adjacent to no point of a or b, so its projection is
   a corner of G_ab.
4. Take the line R = {c⁺, x(c⁺,d⁺), x(c⁺,d⁻)} of G_cd, and let k₁, k₂ be the projections of its two corners.
   - k₁ ≠ k₂: a common projection would be adjacent to two adjacent points of R, hence on R.
   - k₁ ≁ k₂. Suppose k₁ ~ k₂, on the G_ab-line ℓ = {k₁, k₂, k₃}. Let u = x(c⁺,d⁺).
     - u has exactly one neighbour projecting to k₂: the second common neighbour u* of u and k₂. So
       u* = x(c⁺,d⁻), and the line uu* is R.
     - The grid spanned by ℓ and the line uk₁ contains u and u*. Its line through u parallel to ℓ is
       therefore R, so its third point c⁺ is adjacent to k₃.
     - But π(c⁺) = g, so k₃ = g. Then ℓ is a line of G_ab through g containing two corners, which is
       impossible.
   - So {k₁, k₂} is one of the two diagonal pairs of corners of G_ab, {(1,1),(2,2)} or {(1,2),(2,1)}.
5. The same holds for every line of G_cd through c^± or d^±, and each corner of G_ab has exactly one
   diagonal partner k̄. So:
   - the row through c⁺ gives π(x(c⁺,d⁻)) = k̄₁;
   - the column through d⁺ gives π(x(c⁻,d⁺)) = k̄₁;
   - the row through c⁻ then gives π(x(c⁻,d⁻)) = k₁ = π(x(c⁺,d⁺)).
6. So the corner k₁ of G_ab has two neighbours in G_cd. This contradicts Lemma 1.1 for the grid G_cd. ∎

The proof uses flatness only at the edges from g to the points of a, b, c and d, and at the corners of G_ab
(for the grid in step 4). So the contradiction is local: every vertex of a 99-graph sees a twisted
transport within distance 2.

## 2. Local counting

`scripts/local_counting.py` enumerates every graph on at most M vertices in which adjacent vertices have at
most one common neighbour and non-adjacent ones at most two. Let y_T be the density of the induced copies of
T. Extending every labelled copy of a graph H on m − 1 vertices by one more vertex, the srg axioms fix three
sums over the neighbourhood A of the new vertex:

    Σ_A |Aut T_A| y_{T_A}              = m |Aut H| y_H
    Σ_{A ∋ s} |Aut T_A| y_{T_A}        = m |Aut H| y_H (k − deg_H s) / (n − m + 1)
    Σ_{A ⊇ {s,s'}} |Aut T_A| y_{T_A}   = m |Aut H| y_H (c(s,s') − cn_H(s,s')) / (n − m + 1)

Here c = 1 for an edge and 2 for a non-edge. The second line uses regularity, the third λ, μ and diameter 2.

**Proposition 2.1** (observed; exact rational linear algebra and LP).

| order M | types at order M | equations | free parameters | range of n₃ (N = 7) |
|---|---|---|---|---|
| 6 | 62 | 473 | 1 | [0, 4158] |
| 7 | 208 | 1837 | 2 | [0, 4158] |
| 8 | 916 | 7869 | 9 | [0, 4158] |

- The orders 6 and 7 agree with Reimbayev's parameters n₃ and z₁₁.
- For N = 2 the same system forces n₃ = 0 and 6 prisms, which are the values of the 3 × 3 grid.
  Brute-force densities of that graph satisfy all 473 order-6 identities exactly.
- Product identities z_F z_F' = Σ c_T z_T add nothing.

So linear counting cannot tell a flat 99-graph from a completely twisted one. The obstruction to flatness in
Theorem 1 is invisible to it.

## 3. Second moments: the flag SDP

**Moment blocks.** Let σ be a labelled graph on t vertices and s ≥ 1. For an embedding θ of σ, let X_F(θ) be
the number of s-sets U outside θ such that θ ∪ U induces the flag F (θ labelled, U unlabelled).
- The matrix M_σ = Σ_θ X(θ) X(θ)^T is positive semidefinite.
- Each entry counts triples (θ, U, U′), so it is a fixed integer combination of induced counts of graphs on
  t + 2s − |U ∩ U′| vertices.
- With t + 2s ≤ 8, every entry is an affine function of the 9 free parameters of §2.

At order 8 there are 118 blocks, the largest of size 224. `scripts/flag_sdp.py` builds them;
`scripts/flag_cuts.py` solves the SDP by cutting planes, since interior-point solvers run out of memory on
the large blocks.

**Proposition 3.1** (observed).
- *The blocks are right.* On the 3 × 3 grid and on two 11-vertex induced subgraphs of T(7), all 118 blocks
  computed from induced counts agree with the brute-force moment matrices: same spectra and traces, to
  10⁻¹⁴.
- *Order 7 adds nothing.* With 2 free parameters, all blocks are PSD on the whole LP polygon.
- *Order 8.* For N = 7 the minimum of n₃ is about 908, and the maximum is 4158.
  - `flag_cuts.py` stops at the outer bound 907.06 at its tolerance.
  - The finer cuts of `certify_twist.py` give 908.05, which is the certified value.
  - For N = 11 the range is [0, 26730], consistent with the flat 243-vertex graph.

**A false alarm, audited** (`scripts/check_block_alarm.py`, `results/code99/check_block_alarm.log`). One
intermediate run reported two blocks that are fixed by the parameters and not PSD, which would have ruled
out the 99-graph outright. The cause was a bug: that version read igraph's isomorphism maps (second graph
to first) in the wrong direction, so some embeddings did not induce the root.
- The buggy builder raises the same two alarms for the 9- and 243-vertex graphs, which exist.
- The fixed builder raises none, for N = 2, 7 and 11.
- On the real 243-vertex graph, brute-force moment matrices of the two roots are PSD. They agree with the
  fixed formula entry by entry, to rounding on entries up to 3.5·10¹⁰, while the buggy formula is off by
  about 10⁸.

**Theorem 2** (computer-assisted; exact certificate). Every srg(99,14,1,2) has n₃ ≥ 909.

*Certificate.* Let L = 908.0528… be the exact rational in `results/code99/twist_certificate_7_8.json`.
- The file lists nine terms g_j with rational λ_j ≥ 0:
  - seven induced densities y_T;
  - two cuts v^T M_σ v, where σ is a path of length 2 plus a fourth vertex adjacent to none of the path's
    vertices, s = 2, and the vectors v are given exactly.
- Each g_j is nonnegative in every graph, because densities are nonnegative and M_σ is a sum of rank-one
  matrices.
- `scripts/verify_twist_certificate.py` recomputes, in exact rational arithmetic:
  - the affine parametrisation of all densities;
  - the two cut functions, from integer flag counts.

  It checks that n₃ − L = Σ λ_j g_j holds identically (`results/code99/verify_twist_7_8.log`).
- Hence n₃ ≥ L in every srg(99,14,1,2), and n₃ ≥ 909 because n₃ is an integer. ∎

How the certificate was found: the cutting-plane optimum (47 cuts) was recomputed with the cut vectors
converted exactly to rationals. An exact 9 × 9 dual basis among the 20 tight constraints then gave
nonnegative multipliers.

**What this says.**
- *Linear versus quadratic.* Local counting is blind to twist (§2). Second moments of extension counts are
  not: they rule out every 99-graph with fewer than 909 twisted quadrilaterals. The same computation accepts
  n₃ = 0 for the 243-vertex graph, so the bound is specific to N = 7.
- *How twisted a 99-graph is.* On average every edge has at least 909/693 ≈ 1.31 twisted lines out of 6.
  Theorem 1 says only that some edge twists. Theorem 2 makes twisting a positive fraction of all slots.
- *Link with the code* (CODE99.md Theorem 7.4). If g = 26, every transport is odd, of type 1⁶, 31³, 3² or 51,
  so each edge has 0, 3, 6 or 5 twisted lines. Theorem 2 then forces at least 152 edges with twisted
  transports.

**Next.** At order 9 there are 5311 types (68 176 extension records) and new block families with
(t, s) = (1,4), (3,3), (5,2), (7,1). If the lower bound on n₃ ever exceeds 4158, no 99-graph exists. The
all-variable formulation (`scripts/flag_cuts_full.py`) still needs better LP conditioning before it can run
at that size.

## 4. Fan-rooted moments: a level-1 relaxation of the whole graph

Fix a vertex v. Its 7 lines (14 points) are forced, and every other vertex is named by a pair of points on
different lines (84 labels). The whole graph is then the adjacency A among the 84 labels.

`scripts/fan_sdp.py` averages over v and over the frame group W (order 2⁷·7! = 645 120) and keeps two kinds
of unknowns:
- first moments of A on the 5 W-orbits of label pairs;
- second moments on the 269 W-orbits of pairs of label pairs.

The constraints are:
- the degree and λ/μ identities;
- the degree identities multiplied by every A_gh (Sherali–Adams);
- the 0/1 bounds;
- positive semidefiniteness of the 3487 × 3487 moment matrix, by cutting planes with one cut per eigenspace
  cluster.

The flat rate m_A gives the twist directly: n₃ = 4158 (1 − m_A).

**Observations.**
- *Small cases.* For N = 2 it forces the 3 × 3 grid's values (flat). For N = 3, where srg(19,6,1,2) fails
  only by integrality, it forces complete twist.
- *Combined with §3.* 23 fan moments describe configurations of at most 8 vertices, so they are exact linear
  combinations of induced counts. `scripts/fan_link.py` builds these linking equations, and
  `scripts/combined_sdp.py` solves the two SDPs jointly. The minimum of n₃ stays at about 908: at level 1 the
  fan moments add nothing to the order-8 flag SDP.
- *The links are verified.* All 23 identities hold exactly on two real (1,2)-geometries with 7 lines per
  point, computed independently on each side (fan side from the adjacency, induced side by LAD subgraph
  counting):
  - T(7), fully twisted (`scripts/test_fan_links_T7.py`, `results/code99/test_fan_links_T7.log`);
  - T(5) × H(2,3), flat in two directions and twisted in five, with 12 nonzero identities
    (`scripts/test_fan_links_product.py`, `results/code99/test_fan_links_product.log`).

**A second false alarm, audited.** A first combined run was infeasible after two rounds, which would have
ruled out the 99-graph.
- The T(7) test showed three linking identities failing. Their fan sides summed exactly to the induced side
  (18546 + 3100 + 3050 = 24696), so they were pieces of one W-orbit that had been split.
- The cause was a bookkeeping bug in the orbit keys. igraph's `permute_vertices(perm)` builds new vertex i
  from old vertex perm[i], while the `canonical_permutation` docstring describes the opposite direction. The
  vertex colours had been attached in that opposite direction.
- After the fix, keys are invariant under 300 random elements of W. The orbit count dropped from 1088 to 269,
  every linking identity holds on both test geometries, and the combined SDP is feasible with the bound
  above.
- The earlier fan-only results were recomputed with the fixed keys; the edge-only canonical forms used in
  §2–§3 never involved colours.

## Reproduce

    python3 scripts/local_counting.py 7 8                 # §2: LP range of n3 (log: local_counting.log)
    python3 scripts/flag_cuts.py 7 8                      # §3: flag SDP by cutting planes (also 11 8; flag_cuts.log)
    python3 scripts/certify_twist.py 7 8                  # §3: exact certificate (writes twist_certificate_7_8.json)
    python3 scripts/verify_twist_certificate.py results/code99/twist_certificate_7_8.json   # §3: exact check
    python3 scripts/fan_sdp.py 7                          # §4: fan-rooted SDP alone (also 2, 3)
    python3 scripts/test_fan_links_T7.py; python3 scripts/test_fan_links_product.py           # §4: link tests
    python3 scripts/combined_sdp.py --extended flag_blocks.pkl fan_system.pkl                 # §4: joint SDP
