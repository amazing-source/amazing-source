# Twist in strongly regular graphs with λ = 1, μ = 2

Working notes, 30 November 2026. They continue CODE99.md §7–§8 and SYMMETRY99.md.

**Prior work (checked on 8 December 2026 against the owner's index of the earlier work, 27 November).** The
counting results below repeat that record. In its terms P, the number of induced prisms, is 1386 − n₃/3.
- Theorem 4 (n₃ ≥ 20790/13) is P ≤ 11088/13 ≈ 852.92, certified exactly on 18 October (index item S008-65).
  The record already restates it as n₃ ≥ 1600 (S014-10). Results 3 and 4 below are weaker. Result 2 is the
  record's P ≤ 1386 at order 8 (P4).
- Order-9 flag blocks change nothing (S034-96, 19 October). Delsarte and projected Gegenbauer bounds on point and
  line vectors give at most P ≤ 1151 (S034-74, 19 October), which is stronger than §5.1.
- The order-10 program of §7 was solved exactly in the record (C6, P8, 26–27 November). Eliminating the types
  with a vertex of degree ≤ 2 left 549 parameters, and the maximum P = 852.9231 took 71 s. The floating-point
  trap of §7 was found there first: a floating order-10 LP excluded a real srg(243), with row scales up to
  7·10²¹ (S034-98, 19 October). A floating order-10 run at P = 0 was used on 9 October (S073-86).
- Grids as perfect codes (9 classes of 10) are item G2. The second half of Theorem 1 follows from P ≤ 852.

What the record lacks: §7 is a second, independent program for the order-10 maximum. It is floating point, so it
corroborates the result but does not certify it. It also states explicitly that the prism-free face is feasible
at order 10.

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
4. **The eigenspaces force more twist** (proved for 693; computer-assisted for 943). The −4 eigenspace of a
   99-graph is 44-dimensional. In it, lines through a point are orthogonal and every 3×3 grid sums to zero; this
   happens only for N ∈ {2, 7}, and it is the same coincidence as Lemma 1.1. Summing the three point vectors
   of each line gives 231 line vectors that form a tight frame. Their inner products are fixed by n₃, so:
   - Delsarte's cubic inequality gives **n₃ ≥ 693**, with a three-line proof (§5.1);
   - adding these "spectral" Gram matrices to the flag SDP raises the certified bound to

         n₃ ≥ 943   for every srg(99,14,1,2)        (at most 1071 prisms, at least 210 229 hexagons),

     with an exact certificate that an independent script re-derives from scratch (§5.3).
5. **Order 9: positivity alone forces 38% twist** (computer-assisted, verified exactly). The 33 892 order-9
   identities have rank 5263 on the 5311 order-9 frequencies and impose no new linear condition, so order 9
   brings 48 new free parameters. But requiring all 5311 order-9 frequencies to be nonnegative, with no
   semidefinite programming at all, already gives

         n₃ ≥ 20790/13 = (5/13)·4158,  so  n₃ ≥ 1600   for every srg(99,14,1,2).

   At least 5/13 of the transport slots twist; there are at most 852 prisms and at least 210 886 hexagons.
   The same computation allows n₃ = 0 for N = 11 (the flat 243-vertex graph) and forces n₃ = 0 for N = 2
   (the 3×3 grid), as it must (§6).
6. **Order 10 changes neither end** (observed, floating point). Adding all 42 430 order-10 frequencies with their
   244 306 identities, all required nonnegative, leaves n₃ in [20790/13, 4158]. With every configuration that
   contains an induced prism set to zero the program is still feasible, and every frequency not forced to zero
   is strictly positive. So counts of configurations on at most 10 vertices, with positivity, cannot exclude a
   prism-free 99-graph (§7).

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

## 5. Spectral flag algebras: the eigenspaces enter the relaxation

The flag SDP of §3 uses one fact about pairs of extension vertices: Σ_θ X Xᵀ is PSD, the Gram matrix of the
all-ones kernel. The spectrum of the graph supplies two more kernels. They carry information that first- and
second-moment counting of the same order does not see.

**Euclidean representation.** srg(2N²+1, 2N, 1, 2) has eigenvalues r, s = (−1 ± √(8N−7))/2 besides k = 2N
(N = 7: r = 3, s = −4, multiplicities 54 and 44). For θ ∈ {r, s} the minimal idempotent E_θ is PSD, so there
are vectors φ_θ(u) with

    ⟨φ_θ(u), φ_θ(w)⟩ = 1, θ/k, (−1−θ)/(n−k−1)   for u = w, u ~ w, u ≁ w.

For N = 7 and θ = s this is 1, −2/7, 1/28.

**Lemma 5.1 (the N ∈ {2, 7} coincidence)** (proved). In the s-eigenspace, two lines through a common point
are orthogonal, and the nine vectors of a 3×3 grid sum to zero, exactly when N ∈ {2, 7}.

*Proof.* Both quantities equal 1 + 4u₁ + 4u₂, where u₁, u₂ are the two cosines (the grid's squared sum is 9
times this). Clearing denominators, 1 + 4u₁ + 4u₂ = 0 becomes (N − 2)(N + 1 + 2s) = 0. Since
N + 1 + 2s = N − √(8N−7), the second factor vanishes only for N ∈ {1, 7}. ∎

The grid statement is the spectral form of Lemma 1.1. A vertex outside a grid with g grid neighbours has
inner product −2g/7 + (9 − g)/28 with the zero vector, so g = 1.

### 5.1 The line code: a three-line bound

Put ψ_L = Σ_{u∈L} φ_s(u) for each of the 231 lines of a 99-graph. Then:
- |ψ_L|² = 9/7, and lines through a point are orthogonal (Lemma 5.1);
- two disjoint lines joined by e edges have ⟨ψ_L, ψ_L'⟩ = 9(1 − e)/28;
- Σ_L ψ_L ψ_Lᵀ = Φᵀ(7I + A)Φ = (27/4)·I₄₄, so the line vectors form a tight frame.

A point off a line is adjacent to at most one of its points, so e ∈ {0, 1, 2, 3}. A pair with e = 3 is a
prism, and a pair with e = 2 is a twisted quadrilateral. Let N_e be the number of disjoint pairs with e edges.
Counting meeting pairs (2079), edges between disjoint lines (Σ e·N_e = 24 948) and quadrilaterals
(N₂ + 3N₃ = 4158) gives

    N₂ = n₃,   N₃ = (4158 − n₃)/3,   N₁ = 20790 − n₃,   N₀ = 2310 + n₃/3.

**Proposition 5.2** (proved). Every 99-graph has n₃ ≥ 693, which is its number of edges. Equivalently, it
has at most 1155 prisms.

*Proof.* Normalize ψ̂ = ψ/|ψ|. The inner products are 0 (meeting lines, or e = 1), and 1/4, −1/4, −1/2 for
e = 0, 2, 3. Then

    0 ≤ ‖Σ_L ψ̂_L^{⊗3}‖² = Σ_{L,L'} ⟨ψ̂_L, ψ̂_L'⟩³ = 231 + (N₀ − N₂)/32 − N₃/4 = (n₃ − 693)/16.   ∎

This is Delsarte's cubic inequality for a 231-point spherical code in R⁴⁴; the other Gegenbauer degrees are
slack. Putting the 99 point vectors into the same Gram matrix (the 2×2 Gegenbauer matrix must be PSD) improves
the bound to n₃ ≥ 704.7.

In the same normalization S = 4Ĝ − 4I has entries in {−2, −1, 0, 1} and satisfies S² = 13S + 68I. If a
99-graph had no prisms, S would be a signed graph on 231 vertices, 68-regular, with spectrum {17⁴⁴, (−4)¹⁸⁷}.

### 5.2 Spectral blocks

For a root embedding θ (t vertices) and a flag F (the type of an s-set U outside θ), put
Φ_θ(F) = Σ_{U of type F} Σ_{u∈U} φ(u). Then

    B_σ = Σ_θ Gram(Φ_θ(F) over all flags F, and φ(θ₁), …, φ(θ_t))  ⪰ 0.

Every entry is a fixed linear combination of induced counts: a pair (u, w) contributes 1, θ/k or
(−1−θ)/(n−k−1). Products aⁱbʲ of a = ⟨ψ_r(U), ψ_r(W)⟩ and b = ⟨ψ_s(U), ψ_s(W)⟩, where
ψ(U) = Σ_{u∈U} φ(u), are again PSD kernels on sets (Schur product theorem). They give rooted forms of
Delsarte's inequalities. For single-vertex flags they add nothing: a kernel on vertices lies in the
Bose–Mesner algebra, and the Krein conditions express it through E_r and E_s.

Root-free blocks with s ≤ 4 vanish identically. The number of configurations of at most 4 vertices through a
vertex is constant, so each Φ is a multiple of Σ_u φ(u) = 0. Such blocks must be recognized and dropped.

**A third false alarm.** The first run scaled each block by its own largest entry. On an identically zero
block that turns rounding noise into O(1) "negative eigenvalues". It reported infeasibility for N = 7, but
equally for N = 2 and N = 11, where the graphs exist. With blocks scaled by the magnitude of their terms
before cancellation, and numerically null cuts discarded, N = 2 gives exactly n₃ = 0 and N = 11 gives the full
interval [0, 26730].

`scripts/spectral_blocks.py` and `scripts/kernel_blocks.py` build the blocks from integer configuration
counts. `scripts/test_spectral.py`, `scripts/test_kernels.py` and `scripts/test_ext.py` check every formula
against brute force on random graphs with λ ≤ 1 and μ ≤ 2 (maximum relative difference about 10⁻¹³).

### 5.3 Results at order 8 (N = 7)

| constraints | min n₃ |
|---|---|
| standard flag blocks (§3) | 907.06 |
| + linear spectral blocks, both eigenvalues | 942.21 |
| + tensor kernels aⁱbʲ, i + j ≤ 3 | 944.19 |
| + root-vector rows | 944.19 |

The maximum stays 4158 in every variant: no constraint yet rules out a prism-free 99-graph. For N = 2 and
N = 11 the spectral constraints cut nothing.

**Theorem 3** (computer-assisted, certified). Every srg(99,14,1,2) has n₃ ≥ 943.
- `scripts/certify_spec.py` writes `results/code99/spectral_certificate_7_8.json`, an exact identity
  n₃ − L = Σ λ_j g_j with rational λ_j ≥ 0 and L = 942.2148. The terms are seven density terms, one standard
  cut and one spectral cut.
- The standard cut is on the root of §3 (a path of length 2 and an isolated vertex, s = 2). The spectral cut
  is in the −4 eigenspace, on an edge root with three extension vertices.
- `scripts/verify_spectral_certificate.py` recomputes both cut functionals from scratch, by direct
  enumeration of ordered root embeddings and pairs of extension sets, without the block builders. It checks
  the identity coefficient by coefficient.

## 6. Order 9

The order-9 identities read A₉y₉ = B₉(1, p), where y₉ are the 5311 order-9 frequencies and p the 9 free
parameters of the exact order-8 solution.
- **Rank.** A rank-revealing QR of the row-normalized system finds rank 5263, with a gap from 3·10⁻⁵ to 6·10⁻¹⁶
  in |R_ii|/|R₀₀| (`scripts/order9.py`). This holds for N = 2, 7 and 11. An earlier normal-equations
  prototype had suggested 2937 new parameters; that was an artefact of squaring the condition number.
- **Exact solution.** `scripts/order9_exact.py` row-reduces [A₉ | B₉] modulo 62-bit primes. The rank is 5263
  with no pivot in the B-part, so there is no condition on p. Rational reconstruction stabilizes after three
  primes and is checked modulo fresh primes.
- **So order 9 adds exactly 48 free parameters and no linear constraint.** Whatever order 9 contributes must
  come from positivity: y₉ ≥ 0 and the order-9 blocks (1,4), (3,3), (5,2), (7,1). The 356 order-9 standard
  blocks (largest 794 × 794) are built by `scripts/order9_sdp.py`, checked against brute force by
  `scripts/test_blocks9.py`.

**Theorem 4** (computer-assisted, verified exactly). Every srg(99,14,1,2) has n₃ ≥ 20790/13, hence n₃ ≥ 1600.
(Known before: it is the record's P ≤ 11088/13 of 18 October. See the prior-work note at the top.)

The proof is a linear program: minimize n₃ over the 57-parameter family subject to y_T ≥ 0 for all 6534
types of order ≤ 9. Its exact dual is an identity of affine functions

    n₃ − 20790/13 = Σ_{i=1}^{19} λ_i y_{T_i},   λ_i ≥ 0,

over 17 configurations on 9 vertices and 2 on 8 (`scripts/certify_lp9.py`,
`results/code99/lp9_certificate_7_min.json`). The two heaviest terms, each with coefficient 3/26 per copy,
are three pairwise non-adjacent vertices together with their six common neighbours. In one of them each of the
three vertices also has a line through two of those common neighbours.

`scripts/verify_lp9.py` checks the proof rigorously:
1. the rational parametrization satisfies all 33 892 identities exactly (integer arithmetic after clearing
   an 11-digit common denominator);
2. the identity matrix has rank 5263 modulo a 62-bit prime, so rank ≥ 5263 over Q. With step 1, the
   48-parameter family is the complete solution set, and every graph's frequencies lie in it;
3. the 19-term identity holds exactly with nonnegative multipliers.

Controls, by the same code:
- every identity of orders ≤ 9 (41 761 of them) holds exactly on the 3×3 rook graph
  (`scripts/test_identities_rook.py`);
- for N = 11 the order-9 LP range is the full [0, 26730], consistent with the flat 243-vertex graph;
- for N = 2 the LP forces n₃ = 0, the value of the 3×3 grid.

The bound is a quantitative form of Theorem 1, from configurations of only 9 vertices: at most 8/13 of the
transport slots of a 99-graph can be flat. The maximum is still 4158, so order 9 does not exclude a
prism-free 99-graph.

## 7. Order 10

This section repeats the record's exact order-10 computation (C6, P8) with an independent floating-point
program. See the prior-work note at the top.

The order-10 program adds one variable for each of the 42 430 types on 10 vertices: its ordered density w_T ≥ 0,
the probability that a random ordered 10-tuple induces T in a fixed labelling. Every 9-vertex type H gives 46
extension identities. Take S to be empty, a vertex s, or a pair {s, t} of H. The extensions whose tenth vertex is
adjacent to all of S have total density fac_S · w(H), where fac_S is
- 1 for S empty,
- (k − deg_H s)/(n − 9) for S = {s},
- (c − |N_H(s) ∩ N_H(t)|)/(n − 9) for S = {s, t}, with c = 1 for an edge and 2 for a non-edge.

That gives 244 306 identities on the 57-parameter order-9 family. `scripts/order10_pdlp.py` minimizes and
maximizes n₃ subject to all of them, with every frequency of order ≤ 10 nonnegative.

- **Numerics.** The first attempts (`order10_lp.py`, `order10_rowgen.py`, `order10_benders.py`) reported the
  program infeasible, even for N = 11, where the flat 243-vertex graph is a solution. The cause was numerical:
  their matrix entries spanned about 21 orders of magnitude, and HiGHS drops entries below its
  small_matrix_value, 10⁻⁹ by default.
  - Scaling each w_T by an upper bound that follows from the identities and w ≥ 0, namely
    s_T = min over parents (H, A) of max w(H) · min_{S ⊆ A, |S| ≤ 2} fac_S, and normalizing every row brings the
    entries into [10⁻¹¹, 1].
  - At this size (about 213 000 rows, 42 482 columns, 7.5 million nonzeros) simplex and interior point stall.
    PDLP, the first-order method in HiGHS, solves each program in 15 seconds to 20 minutes.
- **Checks.** Each PDLP point is polished. Densities below 10⁻⁹ of their bound are set to zero, and LSQR finds
  the minimum-norm correction that makes every identity and every active order-9 constraint hold. Raw and
  polished points are then checked in the original units, independently of the solver: each identity against
  the largest value its parent's density can take, and each frequency against its bound.

| N | order 9 (§6) | order 10 |
|---|---|---|
| 7 | [20790/13, 4158] = [1599.2308, 4158] | [1599.2308, 4158] |
| 11 (control: the flat 243-vertex graph) | [0, 26730] | [0, 26730] |

- **Minimum.** The order-10 program contains the order-9 one, so its minimum is at least 20790/13. PDLP stops
  at n₃ = 1599.230758. The polished point has 3011 order-10 densities at zero, the rest at least 1.8·10⁻⁴ of
  their bounds, and every identity holding to 4·10⁻¹⁵. It sits at n₃ = 1599.230769231, which is 20790/13 to
  ten digits. So order 10 does not raise the bound of Theorem 4.
- **Maximum: the prism-free face is feasible.** Set to zero every type that contains an induced prism (156 types
  of order ≤ 9, 1287 of order 10). The program stays feasible. On the polished point:
  - every identity holds to 2·10⁻¹⁵ of its parent's largest density;
  - each of the 41 138 order-10 frequencies not forced to zero is at least 2.4·10⁻⁵ of its bound;
  - each remaining frequency of order ≤ 9 is at least 1.6·10⁻⁴ of its maximum.

  This is a floating-point solution, not an exact one. But no inequality is close to tight, and the polish
  closed the identities from 6·10⁻¹³ to 2·10⁻¹⁵ while moving the point by about 10⁻¹¹. Rounding cannot
  explain the feasibility.
- **Control.** For N = 11 the flat face (every type containing an induced twisted quadrilateral set to zero) is
  feasible, as it must be.

So counts of configurations on at most 10 vertices, with positivity alone, do not exclude a prism-free 99-graph.
The order-10 semidefinite blocks were not added; at orders 8 and 9 such blocks never moved the maximum.

## Reproduce

    python3 scripts/local_counting.py 7 8                 # §2: LP range of n3 (log: local_counting.log)
    python3 scripts/flag_cuts.py 7 8                      # §3: flag SDP by cutting planes (also 11 8; flag_cuts.log)
    python3 scripts/certify_twist.py 7 8                  # §3: exact certificate (writes twist_certificate_7_8.json)
    python3 scripts/verify_twist_certificate.py results/code99/twist_certificate_7_8.json   # §3: exact check
    python3 scripts/fan_sdp.py 7                          # §4: fan-rooted SDP alone (also 2, 3)
    python3 scripts/test_fan_links_T7.py; python3 scripts/test_fan_links_product.py           # §4: link tests
    python3 scripts/combined_sdp.py --extended flag_blocks.pkl fan_system.pkl                 # §4: joint SDP
    python3 scripts/gram_test.py 7 9                      # §5: every configuration <= 9 vertices has PSD Gram
    python3 scripts/test_spectral.py check 7 11 4; python3 scripts/test_kernels.py check 6 10 5 7   # §5: formulas
    python3 scripts/test_kernels.py sdp 7 8 300 all       # §5.3: order-8 spectral SDP (modes: -, lin, all, ext)
    python3 scripts/certify_spec.py 7                     # §5.3: exact certificate (spectral_certificate_7_8.json)
    python3 scripts/verify_spectral_certificate.py        # §5.3: independent exact check
    python3 scripts/order9.py 7; python3 scripts/order9_exact.py 7 out.pkl   # §6: order-9 rank, exact solution
    python3 scripts/test_identities_rook.py               # §6: all identities of order <= 9 on the 3x3 grid
    python3 scripts/certify_lp9.py 7 out.pkl min          # §6: Theorem 4 certificate (also N = 2, 11 controls)
    python3 scripts/verify_lp9.py 7 out.pkl results/code99/lp9_certificate_7_min.json   # §6: rigorous check
    python3 scripts/order10_pdlp.py 7 out.pkl types10.pkl full   # §7: order-10 range (also prismfree; N = 11: full, flat)
