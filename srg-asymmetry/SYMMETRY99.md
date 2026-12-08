# Where the symmetry of (1,2)-geometries comes from

Working notes, 30 November 2026. They continue CODE99.md §7–§9.

**The question.** Does the mathematical structure of the GF(7) code of a putative Conway 99-graph force a
non-trivial automorphism? We approach it by asking where symmetry comes from in the geometries that share the
99-graph's local structure, and whether a non-uniform twist can keep that local structure without inheriting
the symmetry.

**Definitions.** A *(1,2)-geometry* with N lines per point is a connected graph in which:
- every vertex lies on N lines (triangles);
- every edge lies in exactly one triangle;
- any two vertices at distance 2 have exactly two common neighbours.

A 99-graph is exactly a (1,2)-geometry with N = 7 and diameter 2.

**Short answer.**

1. **The 147-vertex geometry is one member of an infinite family, and its twist is not a parameter** (§1).
   For every odd prime power q there is a (1,2)-geometry T(q) with q lines per point and 3q² points:
   - points F_q² × Z₃; lines {(m,0), (m+n,1), (m+(1+s)n,2)} with n on the parabola P = {(t,t²)};
   - **every** twist s ≠ 0, −1 works, and every s gives the same graph. The cube root of unity of CODE99.md is
     only the choice that makes a layer-cycling symmetry visible. With s = −2 the central inversion is
     visible instead: the lines are {(m,0), (m+n,1), (m−n,2)} and (m,k) ↦ (−m,−k) is an automorphism;
   - T(7) is the G₁₄₇ of CODE99.md, and T(3) = H(3,3);
   - the transport at every edge is multiplication by 4 on the parabola parameter, so its cycles have length
     the multiplicative order of 4 modulo q (proved).
2. **Non-uniform twisting is impossible** (§2, Theorem 2.1, proved for every odd q). Fix the two-layer core
   of T(q): the incidence (m,0) ~ (m + p(t), 1) between two copies of the plane. Every (1,2)-geometry that
   extends the core by a third independent layer is T(q). The twist cannot vary from point to point, and
   every way of attaching the third layer gives the same graph. Exhaustive search over all candidate
   neighbourhoods confirms it for q = 5, 7, 11, 13.
3. **The origin of the symmetry is Segre's theorem** (§2). In the third layer:
   - λ = 1 and μ = 2 force the neighbourhood of every point to be, after a shear, an arc of q + 1 points;
   - Segre's theorem makes every such arc a conic;
   - a pencil argument forces one conic shape at all points, and the completion is then unique;
   - every symmetry of the core that keeps the shape therefore extends.

   This gives |Aut T(q)| ≥ 6q³(q−1), vertex-transitivity and a central inversion at every vertex, which is an
   explicit quadratic map. So the symmetry is inherited from conics: the local axioms produce arcs, and the
   algebra of arcs supplies the symmetry.
4. **Every (1,2)-geometry we can find is homogeneous and centrally symmetric** (§3). *Corrected 8 December:*
   not every known one is. Six srg(243, 22, 1, 2) from the owner's earlier work are not vertex-transitive (see
   the note after Observation 3.2). The complete census for 2 and 3 lines per point (up to 16 and 34 vertices)
   is:
   - N = 2: the 3 × 3 grid;
   - N = 3: H(3,3) and the distance-2 graph of the dodecahedron (20 vertices, 240 automorphisms).

   Every one, like T(q) and H(N,3), has:
   - a vertex-transitive automorphism group;
   - the same transport type at every edge;
   - the central inversion at every vertex as an automorphism.
5. **Automorphisms through the code** (§4, proved).
   - A permutation π of the vertices of a 99-graph is an automorphism if and only if π(C) ⊆ C^⊥, i.e.
     S·P_π·S ≡ 0 (mod 7).
   - For the central inversion τ_v at a vertex v this is the *twisted frame identity* Σ_w z_w ⊗ z_{τ_v w} = 0
     for the 84 residuals of CODE99.md §4.
   - The code always satisfies the untwisted identity Σ_w z_w ⊗ z_w = 0. The twisted one is an independent
     condition. For g ≥ 26 it is heavily overdetermined.
6. **Synthesis** (§5). The forcing mechanism of item 3 needs a third layer, i.e. a proper 3-colouring. A
   99-graph has none: its independence number is at most 22 (Hoffman bound), so it needs at least 5 colours.
   - It is not vertex-transitive (|Aut| ≤ 3) and has at most one central inversion.
   - The code supplies no substitute: its defining identity is the untwisted frame identity, and
     automorphisms need the twisted identities, which are independent conditions.

   So no mechanism we know forces a non-trivial automorphism of a 99-graph. The one mechanism that does force
   symmetry in its 147-vertex relative is structurally unavailable to it.

Status labels as in CODE99.md: **proved**, **observed** (computation), **cited**.

---

## 1. The family T(q)

Let q be an odd prime power, p(t) = (t, t²) and P = {p(t) : t ∈ F_q}. For c ≠ 0, cP = {(ct, ct²)} is the
parabola y = x²/c.

**Construction.** Fix s ∈ F_q with s ≠ 0, −1. T_s(q) has points (m, k), m ∈ F_q², k ∈ Z₃, and lines
{(m,0), (m + n, 1), (m + (1+s)n, 2)} for m ∈ F_q², n ∈ P. Each line meets each layer once, and each point
lies on q lines. The neighbours are:
- of (m,0): (m + P, 1) and (m + (1+s)P, 2);
- of (y,1): (y − P, 0) and (y + sP, 2);
- of (z,2): (z − (1+s)P, 0) and (z − sP, 1).

So the three incidences between layers are translation-invariant parabola incidences, with difference sets
P, sP and −(1+s)P. Their leading coefficients 1, 1/s and −1/(1+s) have reciprocals summing to 0. This is the
algebraic mechanism: it is the tangency condition of §2.

**Theorem 1.1** (proved). T_s(q) is a (1,2)-geometry with q lines per point and 3q² points.

*Proof.*
- *Same layer.* Each of P, sP, (1+s)P is a Sidon set: (ct − cu, ct² − cu²) determines t − u and t + u, since
  q is odd. Its differences are exactly the vectors with non-zero first coordinate. So two points of one
  layer with difference d have [d_x ≠ 0] common neighbours in each of the other two layers: 0 or 2 in total.
  (Same-layer points are never adjacent.)
- *Different layers.* The common neighbours are the solutions of:
  - (1+s)p(t) − s·p(t′) = e, for (m,0) and (m+e,1);
  - p(t) + s·p(t′) = e, for (m,0) and (m+e,2);
  - (1+s)p(t′) − p(t) = e, for (y,1) and (y+e,2).

  Eliminating t′ through the first coordinate leaves a quadratic in t with non-zero leading coefficient and
  discriminant, up to a factor 4,

      s(1+s)(e_x² − e_y),    s((1+s)e_y − e_x²),    (1+s)(e_x² − s·e_y)

  respectively. It vanishes exactly when e lies in P, (1+s)P or sP respectively, that is, when the two points
  are adjacent. Then the double root is the third point of their line, so λ = 1. Otherwise there are 0 or 2
  solutions. ∎

**Theorem 1.2** (proved). At every edge the transport consists of (q−1)/ℓ cycles of length ℓ, where ℓ is the
multiplicative order of 4 in F_q. For example, q = 5, 7, 11, 13, 17, 31 give (2,2), (3,3), (5,5), (6,6),
(4,4,4,4) and 5⁶.

*Proof.*
- Every edge is equivalent under translations and the layer symmetries of Corollary 2.2 to the edge from
  u = (0,0) to x = (p(t₀), 1).
- The lines at u are L_t = {u, (p(t),1), ((1+s)p(t),2)}. Those at x other than L_{t₀} are
  M_r = {(p(t₀) − p(r), 0), x, (p(t₀) + s·p(r), 2)} with r ≠ t₀.
- Between L_t and M_r only two kinds of edge are possible: the other pairs lie in one layer, or would need
  (t − t₀)(r − t₀) = 0.
  - (p(t),1) ~ (p(t₀) + s·p(r), 2) holds if and only if r − t₀ = (1+s)(t − t₀)/(2s).
  - ((1+s)p(t),2) ~ (p(t₀) − p(r),0) holds if and only if r − t₀ = 2(1+s)(t − t₀)/s.
- Following the two kinds alternately multiplies t − t₀ by ((1+s)/(2s))·(s/(2(1+s))) = 1/4. So the
  components are the orbits of multiplication by 4 on F_q^*. ∎

When the order of 4 is (q−1)/2 (for instance q = 5, 7, 11, 13, 19, 23, 29), ⟨4⟩ is the group of non-zero
squares, and the two cycles are the quadratic residues and the non-residues.

**Proposition 1.3** (isomorphism, proved in §2; observed for q ≤ 13 by canonical forms). All T_s(q) are
isomorphic, and we write T(q). Two models are worth recording.
- **s = ω**, a primitive cube root of unity (q ≡ 1 mod 3). Then ρ: (m,k) ↦ (ωm, k+1) is an automorphism, and
  with the translations it generates F_q² ⋊ C₃ acting regularly. So T(q) = Cay(F_q² ⋊ ⟨r⟩, {(n r)^{±1} : n ∈ P})
  with r acting as ω. For q = 7 this is G₁₄₇ (CODE99.md §8, with the parabola in other affine coordinates).
- **s = −2.** Lines {(m,0), (m+n,1), (m−n,2)}, and σ: (m,k) ↦ (−m,−k) is the central inversion at (0,0).

For general s the central inversion at (0,0) is the quadratic map (proved; checked by computation for
q ≤ 13):

    (x, y, 0) ↦ (−x, −y − ((2+s)/(1+s))·x², 0)
    (x, y, 1) ↦ ((1+s)·x, −y + (2+s)·x², 2)
    (x, y, 2) ↦ (x/(1+s), −y + ((2+s)/(1+s)²)·x², 1)

Substituting a line shows that it maps lines to lines, and it is an involution. It is linear exactly when
s = −2. On each layer it has the form (x, y) ↦ (cx + a, ey + fx² + gx + h), a map of the parabolic (Laguerre)
plane over F_q. In the model s = ω the translations, ρ, the parabola's affine group and this inversion all
have that form and generate a group of order at least 6q³(q−1). So for q = 7 and 13, where
|Aut T(q)| = 6q³(q−1) (Proposition 1.4), every automorphism is such a map.

**Proposition 1.4** (lower bound proved in Corollary 2.2; equality observed, `scripts/twisted_rigidity.py`).
- |Aut T(q)| ≥ 6q³(q−1), with equality for q = 5, 7, 11, 13: the orders are 3000, 12348, 79860, 158184.
- T(q) is vertex-transitive, also for q ≡ 2 (mod 3), where no cube root of unity exists.
- T(3) = H(3,3), whose group (order 1296) is larger.
- The diameter is 3 for q = 7, 11, 19, 31 and 4 for q = 5, 13, 37: so far, 3 exactly when q ≡ 3 (mod 4).

**The case q = 7** (observed, `scripts/twisted_geometry.py`).
- |Aut T(7)| = 147 · 84 = 12348. A vertex stabilizer has order 84, with element orders
  {1:1, 2:15, 3:14, 6:42, 7:6, 14:6}: it is Z₂ × AGL(1,7).
- AGL(1,7) acts on the seven lines through the vertex as t ↦ at + b on the parabola's parameter. Z₂ is the
  central inversion.
- Spectrum: 14, ±√21 (42 each), 0 (60), −7 (2). A² + A − 12I = 2(J − A₃), where A₃ is the distance-3
  graph; a 99-graph would have A₃ = 0.
- The Seidel matrix has full rank modulo 7. So T(7) has no self-orthogonal GF(7) code: the code of
  CODE99.md is a diameter-2 phenomenon.

**Characteristic 2.** Over GF(4), no 4-point set P gives a (1,2)-geometry in this frame (all 455 tried). There
the parabola is not a Sidon set.

## 2. Rigidity: why a twist cannot vary, and where the symmetry comes from

**Setting.** The *core* B_q is the bipartite graph on two copies L₀, L₁ of F_q² with (m,0) ~ (m + p(t), 1).
A *completion* of B_q is a (1,2)-geometry with q lines per point whose vertex set splits into three
independent sets L₀, L₁, L₂, with B_q induced on L₀ ∪ L₁. T_s(q) is one, for every s.

This is the most general non-uniform twist. The third layer may be attached in any way at all, with no
translation invariance and no formula for the twist.

**Theorem 2.1** (proved for every odd prime power q; exhaustive CP-SAT check for q = 5, 7, 11, 13). Every
completion of B_q is isomorphic to T(q). More precisely, there is λ ∈ F_q, λ ≠ 1, such that the
neighbourhoods of the points of L₂ are exactly the q² *tangent pairs of shape λ*:
- Z₁ = {(x, λx² + βx + γ)} for β, γ ∈ F_q;
- Z₀ = {m : the parabola m + P is tangent to Z₁}.

The q − 1 shapes give isomorphic completions.

*Proof.* Let z ∈ L₂, Z₀ = N(z) ∩ L₀ and Z₁ = N(z) ∩ L₁. Each line through z meets L₀ and L₁ once. So
|Z₀| = |Z₁| = q, and the lines through z match Z₀ with Z₁ along edges of B_q.

1. *Z₀ is a parabola.*
   - For y ∈ L₁ the common neighbours of y and z are the points of (y − P) ∩ Z₀. There is exactly one if
     y ∈ Z₁, and 0 or 2 otherwise.
   - Summing over y gives q² = q + 2·#{y with two}. So q(q−1)/2 translates y − P meet Z₀ in two points.
   - A pair of points of Z₀ lies in at most one translate, since P is a Sidon set, and in none if the two
     points have the same first coordinate. So all C(q,2) pairs are covered:
     - Z₀ is the graph of a function f;
     - no translate of −P meets Z₀ in three points.
   - Equivalently, the points (x, f(x) + x²) together with the vertical point at infinity form a
     (q+1)-arc in PG(2,q).
   - By Segre's theorem (cited) it is a conic, tangent to the line at infinity at that point. So f(x) + x² is
     a quadratic polynomial, and Z₀ is the parabola y = λ₀x² + βx + γ with λ₀ ≠ −1. Lines, λ₀ = 0, are
     allowed.
2. *Z₁ is a parabola* y = λ₁x² + β′x + γ′ with λ₁ ≠ 1, by the same argument with the layers exchanged.
3. *Tangency.*
   - For m ∈ L₀ the common neighbours of m and z are (m + P) ∩ Z₁. There is exactly one when m ∈ Z₀, so Z₀
     is the set of m for which m + P is tangent to Z₁.
   - The discriminant gives λ₀ = λ₁/(1 − λ₁), i.e. 1/λ₀ = 1/λ₁ − 1. So λ₁ determines the neighbourhood up to
     (β′, γ′): there are q − 1 *classes* of q² tangent pairs.
   - Each class partitions the edges of B_q. The edge (m, m + p(t)) lies only in the parabola of shape λ₁
     through m + p(t) with slope 2t there.
4. *One shape at each point (pencil argument).*
   - Fix m ∈ L₀. Its q neighbours in L₂ give q parabolas Z₀ through m. Two of them meet only at m: a second
     common point m′ would give m and m′ three common neighbours (one in L₁, two in L₂).
   - Write these parabolas as y − m_y = λ(x − m_x)² + β(x − m_x). Two of them meet only at m if and only if
     they have the same λ or the same β.
   - If q ≥ 3 pairs (λ, β) agree pairwise in some coordinate, they all agree in the same coordinate. They
     cannot all share β, since that needs q distinct values λ ≠ −1 and there are only q − 1.
   - So all neighbours of m in L₂ have the same shape, hence the same class. The same holds at each point
     of L₁.
5. *One shape everywhere.*
   - The L₂-point of the line through an edge (m, y) of B_q is adjacent to both. So m and y see the same
     class.
   - B_q is connected, so a single class occurs.
   - A class has exactly q² members and partitions the edges, so L₂ is the whole class. A completion is
     therefore determined by its class. Each class is realised: λ₁ = −1/s by T_s(q), and λ₁ = 0 by step 6.
6. *Classes are equivalent.* For c ∈ F_q^*, the map

       ψ_c(x, y, 0) = (x, cy + (c−1)x², 0),   ψ_c(x, y, 1) = (cx, cy + c(c−1)x², 1)

   is an automorphism of B_q mapping shape λ₁ to 1 + (λ₁ − 1)/c. These maps are transitive on the q − 1
   classes. ∎

**Corollary 2.2** (proved). Where the symmetry of T(q) comes from:
- *Every automorphism of the core that fixes a class extends* to T(q). The image of the completion is a
  completion of the same class, hence the same one. The class stabilizer contains:
  - the q³(q−1) maps given on L₀ ∪ L₁ by (x, y, k) ↦ (cx + a_k, c²y + 2c(a₁ − a₀)x + h_k, k), with
    h₁ = h₀ + (a₁ − a₀)²: translations, scalings and the parabola's affine group t ↦ ct + (a₁ − a₀);
  - maps exchanging L₀ and L₁: (m,k) ↦ (−m, 1−k) composed with a suitable ψ_c.
- *The layers are interchangeable.* Each of the three pairs of layers of T(q) induces a copy of B_q; for
  (L₁, L₂), y ~ y + sP, and (x, y) ↦ (x, sy) maps sP to P. Theorem 2.1 applied to each pair gives
  automorphisms permuting the layers as S₃.
- Hence |Aut T(q)| ≥ 6q³(q−1) and T(q) is vertex-transitive.
- Observed for q = 5, 7: |Aut B_q| = 2q³(q−1)², so the class stabilizer has order exactly 2q³(q−1).

**The mechanism in one line.** λ = 1 and μ = 2 turn every third-layer neighbourhood into an arc. Segre's
theorem turns the arc into a conic. The pencil argument fixes the conic's shape. Uniqueness then hands the
whole symmetry group of the core, which is the symmetry of the parabola, to the geometry. The twist s is not
a free parameter: changing it is the automorphism ψ_c of the core.

**Earlier computations, now special cases** (observed).
- *Translation-invariant frame* (`scripts/twisted_geometry.py` part 2): lines {(m,0), (m+n,1), (m+n+Sn,2)},
  n ∈ P, for an arbitrary 7-set P ⊂ AG(2,7) and an order-3 map S with 1 + S + S² = 0.
  - For S = 2I or 4I, the sets P that work are, after normalising (0,0), (1,0) ∈ P, exactly 12 parabolas.
  - For the non-scalar S = diag(2,4) none work.

  For q = 7 this is a converse within that frame: the core itself must be a parabola incidence.
- *Point-dependent twist* (`scripts/twisted_propagation.py`). The variant with S_m ranging over all 58
  order-3 maps independently at each of 49 points has only constant solutions. Theorem 2.1 contains this.

## 3. A census of (1,2)-geometries

`scripts/geometry_census.py` encodes a (1,2)-geometry with N lines per point on n vertices, with the ball of
radius 2 around one vertex labelled as forced by μ = 2. It asks CP-SAT for all solutions, deduplicates them up
to isomorphism, and computes automorphism groups and transport types.

**Proposition 3.1** (observed).
- N = 2, n ≤ 16: only the 3 × 3 grid H(2,3) (72 automorphisms).
- N = 3, n ≤ 34: exactly two.
  - H(3,3) = T(3): 27 vertices, 1296 automorphisms, every transport flat.
  - The distance-2 graph of the dodecahedron: 20 vertices, 240 automorphisms, diameter 3, every transport of
    type 2 (line pairing).
- N = 4, 33 ≤ n ≤ 37: none. The census for larger n was not completed.
- For every odd prime power N, T(N) exists; T(5) has 75 vertices and 3000 automorphisms.

**Observation 3.2.** In every (1,2)-geometry known to us:
- the automorphism group is vertex-transitive;
- the transport type is the same at every edge;
- the central inversion at every vertex is an automorphism.

This covers:
- H(N,3), its quotients by codes, and the products of these: in an abelian Cayley geometry whose lines are
  cosets of subgroups of order 3, the central inversion is the group inversion;
- T(q), by Corollary 2.2 and the explicit maps of §1;
- the icosahedral geometry (checked by computation, `scripts/central_inversion.py`).

The icosahedral geometry shows that homogeneity does not need a resolution into parallel classes: 3 ∤ 20, and
its symmetry comes from A₅ × Z₂, not from a group generated by the lines.

> **Correction (8 December, THREE_AND_SEVEN.md §2, §9).** Observation 3.2 fails, already in diameter 2. The owner's
> earlier work contains seven more srg(243, 22, 1, 2), which were unknown to these notes.
> - Six of them are not vertex-transitive.
> - In Γ₃ and Γ₄, flat and non-flat transports coexist.
> - The central inversions of a (1,2)-geometry generate a vertex-transitive group, so in those six graphs some
>   central inversion is not an automorphism.
>
> So (1,2)-geometries can be inhomogeneous, and the conditional at the end of §5 is void.

## 4. Automorphisms through the code

Let Γ be a 99-graph, S its Seidel matrix, C = rowspace(S) over GF(7), and P_π the permutation matrix of a
permutation π of the vertices.

**Proposition 4.1** (proved). π ∈ Aut(Γ) if and only if π(C) ⊆ C^⊥, i.e. S·P_π·S ≡ 0 (mod 7).

*Proof.*
- If π is an automorphism, π(C) = C ⊆ C^⊥.
- Conversely, π(Γ) is a 99-graph with code π(C). If C + π(C) is self-orthogonal, Corollary 2.2 of CODE99.md
  gives π(Γ) = Γ. ∎

**Proposition 4.2** (proved). Let τ_v be the central inversion at v: it fixes v, swaps the two points of each
line through v, and maps the vertex labelled {P, Q} to the one labelled {P′, Q′}. Let z_w be the residuals of
CODE99.md §4. Then τ_v is an automorphism if and only if

    Σ_{w at distance 2} z_w ⊗ z_{τ_v w} = 0,   equivalently   G_v T_v G_v = 0,

where G_v is the residual Gram matrix and T_v the permutation matrix of τ_v on the 84 vertices at distance 2.

*Proof.*
- τ_v acts on the local span W_v = F_v ⊥ D_v (CODE99.md §4) as the isometry ι that is +1 on F_v and −1 on D_v.
  It maps each projection w₀ to (τ_v w)₀.
- In Σ_u y_u ⊗ y_{τ_v u} the W⊗W, W⊗R and R⊗W blocks are images under 1 ⊗ ι or ι ⊗ 1 of the corresponding
  blocks of Σ_u y_u ⊗ y_u = 0. So they vanish.
- Only the R⊗R block Σ_w z_w ⊗ z_{τ_v w} remains. Proposition 4.1 then gives the claim. ∎

The code always satisfies the *untwisted* identity Σ_w z_w ⊗ z_w = 0, that is G_v² = 0 (CODE99.md §7). The
twisted identity is a further condition: m(m+1)/2 quadratic conditions on the configuration, with
m = g − 14 ≥ 12.
- A general automorphism needs π(C) ⊆ C^⊥, about g(g+1)/2 ≥ 351 linear conditions over GF(7).
- 99! is about 7^184.
- So for g ≥ 26 the automorphism condition is overdetermined by a wide margin. Symmetry must come from
  structure, not from counting.

## 5. Synthesis: what forces symmetry, and why it cannot reach a 99-graph

- *What forces symmetry in the 147-vertex relative.* Theorem 2.1 is a genuine forcing theorem. A third layer
  attached to the core in any way whatsoever must be T(q), and T(q) inherits the core's symmetry. The forcing
  step is algebraic: Segre's theorem, that arcs of q + 1 points in PG(2,q) are conics. The (1,2)-axioms alone
  only produce arcs.
- *In the other known relatives* the symmetry comes from a group present from the start: an elementary abelian
  3-group for H(N,3) and the Berlekamp–van Lint–Seidel graph, and A₅ for the icosahedral geometry.
- *Why the mechanism cannot reach a 99-graph.*
  - Theorem 2.1 lives in a three-layer frame, i.e. a proper 3-colouring in which every line is transversal.
    The Hoffman bound gives a 99-graph independence number at most 99·4/18 = 22 < 33, so it is not even
    4-colourable.
  - It is not vertex-transitive (|Aut Γ| ≤ 3, CODE99.md §6). Each central inversion fixes only its centre, so
    at most one vertex has its central inversion as an automorphism. By Proposition 4.2 the twisted frame
    identity therefore fails at 98 or 99 of the vertices.
  - Rigidity alone does not rescue it. If the local data at a vertex determined the graph, isomorphic local
    data at u and u′ would extend to an automorphism mapping u to u′. A 99-graph would then need at least 33
    pairwise non-isomorphic local structures.
- *The code does not supply a substitute.*
  - Self-orthogonality is the untwisted frame identity.
  - The conditions π(C) ⊆ C^⊥ characterise automorphisms (Proposition 4.1) but are independent of the defining
    identity and heavily overdetermined.
  - CODE99.md §8 showed that no uniform group rule generates a 99-graph.
- *Conclusion.* The structure of the code does not force a non-trivial automorphism by any mechanism we know.
  The one forcing mechanism found here is unavailable to a 99-graph. In T(q) it consists of an arc condition,
  Segre's theorem and the pencil argument. A forcing argument for the 99-graph would need a comparable
  classification theorem for its own local configurations, the transport types and star matchings of
  CODE99.md. We know of none: these are small combinatorial configurations (seven lines of two points each),
  not point sets in a plane over a field. The open question remains whether a (1,2)-geometry can be
  inhomogeneous at all:
  - if it can, nothing we know prevents a 99-graph from being asymmetric;
  - if it cannot (Observation 3.2 holds for all (1,2)-geometries), then no 99-graph exists.

  **Answered (8 December):** it can. Six of the eight known srg(243, 22, 1, 2) are inhomogeneous
  (THREE_AND_SEVEN.md §2). So the first branch applies.

A side test, whether the exact constraints around one line of a 99-graph force its two stars to be mirror
images (the local trace of a central inversion), was inconclusive: two cases ran 900 s each without a decision
(`scripts/central_inversion.py --pair`).

## Reproduce

    python3 scripts/twisted_rigidity.py           # §1-§2: every twist, inversions, transport, core, completions
    python3 scripts/twisted_geometry.py           # §1-§2: T(q) checks, classification of P, GF(4), Aut T(7)
    python3 scripts/twisted_propagation.py all    # §2: point-dependent twist over all 58 order-3 maps
    python3 scripts/geometry_census.py 2 9 16     # §3: N = 2
    python3 scripts/geometry_census.py 3 19 34    # §3: N = 3
    python3 scripts/central_inversion.py          # §3: central inversions
