# The descent: the last step onto a 99-graph

WHY_SYMMETRIC.md §5 left a walk open: start from a known integer simplex (FREY_SEARCH.md Theorem 4.3) and move by
integral reflections until the excess reaches 0, which is exactly a 99-graph. Before taking such a walk, we check the
rope. Which simplices are one step from a graph? This note answers that completely.

## 0. Short answer

- **Norm 7 never lands on a graph.** A norm-14 reflection lands on the simplex of a 99-graph Γ exactly when r is a
  ±1 vector on 14 vertices that induce one of two configurations ("doors"):

  | door | eigenvalue of r | the 14 vertices induce | r |
  |---|---|---|---|
  | Fano | −4 | the incidence graph of the 2-(7,4,2) design (the complement of the Fano plane) | +1 on points, −1 on blocks |
  | double G₇ | 3 | two copies of a 7-vertex graph G₇, joined by one edge between their vertices of degree 4 | +1 on one copy, −1 on the other |

- **The simplex one step above a graph** has the graph's hub and excess exactly 84. It agrees with S except on the
  14 × 14 block of the door, where it is S ∓ rrᵀ, with three entries ±2 in each row.
- **For the walk:**
  - the hub must be in place before the last step;
  - the last stretch must reach excess 84 with exactly this block;
  - a 99-graph with neither door has no reflection neighbour at all, so these moves cannot reach it.
  - Whether a 99-graph must contain a door is open. Both doors pass every local test we applied.

Everything below is proved, with exact checks in `scripts/descent.py` (D1).

## 1. Setting

- V is an integer 99 × 99 matrix with VᵀV = 49(I + J) (WHY_SYMMETRIC.md §1).
  - The origin and the 99 columns form a regular simplex with squared edge 98.
  - The hub is t = V**1**/10.
  - The excess is E(V) = Σ|v_ij|(|v_ij| − 1). It is 0 exactly when all entries lie in {0, ±1}.
- For a 99-graph Γ with adjacency matrix A, the Seidel matrix S = J − I − 2A is such a V, with hub 7·**1**.
- By FREY_SEARCH.md Theorem 4.4, every solution with entries in {0, ±1} has the form DSP, with D a signed permutation
  and P a permutation matrix.
- An **integral reflection** of V is s_r V = V − (14/|r|²)·r(Vᵀr/7)ᵀ, for r ∈ Z⁹⁹ with |r|² ∈ {7, 14} and Vᵀr ≡ 0
  (mod 7) (WHY_SYMMETRIC.md Lemma 4.1).
- s_r is an involution, so a reflection lands on a graph simplex exactly when the graph simplex has a reflection
  neighbour.
- Signs and permutations are harmless. s_r(DSP) = D·s_{Dᵀr}(S)·P, so it suffices to find the neighbours of S.
- A is an srg(99, 14, 1, 2): A² = 12I − A + 2J, with eigenvalues 14, 3 and −4 on **1**, E₃ (dimension 54) and E₋₄
  (dimension 44). So S acts as 70, −7 and +7 on these three spaces.
- L_S = {r ∈ Z⁹⁹ : Sr ≡ 0 (mod 7)} is the lattice of reflection vectors. For r ∈ Z⁹⁹ write σ = **1**ᵀr.

## 2. The theorem

**Theorem 2.1** (proved, D1). Let Γ be an srg(99, 14, 1, 2) with Seidel matrix S.

- (a) L_S has no vector of norm 7. Every vector of norm 14 in L_S has σ = 0.
- (b) The vectors of norm 14 in L_S are exactly r = ±(**1**_P − **1**_Q), where P and Q are disjoint 7-sets and
  Γ[P ∪ Q] is one of the two doors:
  - (−4) Γ[P ∪ Q] is the incidence graph of the 2-(7, 4, 2) design with points P and blocks Q, with no edges inside
    P or inside Q. Then Sr = 7r.
  - (+3) Γ[P] ≅ Γ[Q] ≅ G₇, and exactly one edge joins P and Q, between the two vertices of degree 4. Then Sr = −7r.
- (c) Conversely, every induced copy of a door gives a vector of norm 14 in L_S.
- (d) The neighbour is W = s_r S = S − rrᵀ in case (−4) and S + rrᵀ in case (+3).
  - It has hub 7·**1**, the hub of S.
  - On T × T, with T = P ∪ Q, it has ∓1 on the diagonal and 0 or ±2 off it, with exactly three entries ±2 in each row.
  - Outside T × T it equals S, and E(W) = 84.

**G₇** is the hexagon with one long diagonal, plus a hub joined to the four hexagon vertices off the diagonal.
Equivalently, it is the six-spoke wheel without two opposite spokes, plus the chord between their rim ends.
- It has degrees (4, 3, 3, 3, 3, 3, 3), two triangles meeting at the hub, and |Aut G₇| = 4.
- It is the only graph with these degrees in which every edge lies in at most one triangle and no two non-adjacent
  vertices have three common neighbours (D1(b): a brute force over all 352 716 graphs on 7 vertices with 11 edges).

The proof occupies the rest of this section.

**Lemma 2.2** (spectral cosets). Let P₃ and P₋₄ be the orthogonal projections onto E₃ and E₋₄. Then
P₃ = (A + 4I)/7 − (2/77)J and P₋₄ = −(A − 3I)/7 + (1/63)J. For r ∈ L_S,

    P₃r ∈ (6σ/11)·1 + Z⁹⁹,    P₋₄r ∈ −(5σ/9)·1 + Z⁹⁹.

*Proof.*
- The two formulas take the values 0, 1, 0 and 0, 0, 1 on **1**, E₃ and E₋₄.
- Sr = σ**1** − r − 2Ar. Multiplying by −4 turns −1 − 2A into 4 + 8A ≡ A + 4I ≡ A − 3I (mod 7). So r ∈ L_S if and
  only if (A − 3I)r = 4σ**1** + 7m for some m ∈ Z⁹⁹.
- Then P₃r = ((A − 3I)r + 7r)/7 − (2σ/77)**1** = m + r + (4/7 − 2/77)σ**1**, and 4/7 − 2/77 = 6/11.
- Likewise P₋₄r = −m − (4/7 − 1/63)σ**1**, and 4/7 − 1/63 = 5/9. ∎

**Lemma 2.3** (the coset bound). For r ∈ L_S, with f₁ = {6σ/11} and f₂ = {−5σ/9} (fractional parts),

    |r|² ≥ σ²/99 + 99·[f₁(1 − f₁) + f₂(1 − f₂)].

*Proof.*
- |r|² = σ²/99 + |P₃r|² + |P₋₄r|².
- P₃r has coordinates in f₁ + Z, sums to 0, and 99f₁ is an integer.
- Let x have coordinates in f + Z and sum 0, with nf an integer. Then Σx_i² ≥ nf(1 − f). Indeed, x_i² is strictly
  convex in the integer part, so at a minimum all coordinates lie in {f − 1, f}. The sum then fixes the counts at nf
  and n(1 − f). The same holds for P₋₄r. ∎

*Proof of (a).*
- |r|² ≡ σ (mod 2), because x² ≡ x.
- Cauchy–Schwarz gives |σ| ≤ 37 for |r|² ≤ 14. Over that range the bound has minimum 9 over odd σ (at σ = ±9) and
  minimum 18 over even σ ≠ 0 (at σ = ±2 and ±18) (D1(a)).
- Norm 7 needs σ odd, so |r|² ≥ 9. Norm 14 needs σ even, so σ = 0. ∎

**Lemma 2.4** (vectors with σ = 0). The vectors of L_S with σ = 0 form (E₃ ∩ Z⁹⁹) ⊕ (E₋₄ ∩ Z⁹⁹).

*Proof.*
- For σ = 0, Lemma 2.2 makes both components integral.
- Conversely, for integral eigenvectors r₁ ∈ E₃ and r₂ ∈ E₋₄, (A − 3I)(r₁ + r₂) = −7r₂ ≡ 0. ∎

**Lemma 2.5** (local reduction). Let x ∈ Z⁹⁹ be supported on T, with **1**ᵀx = 0 and A[T, T]x_T = θx_T for
θ ∈ {3, −4}. Then Ax = θx.

*Proof.*
- Let y = (A − θI)x. It vanishes on T.
- Let θ′ = −1 − θ be the other eigenvalue. (A − θ′I)(A − θI) = A² + A − 12I = 2J, so (A − θ′I)y = 2σ**1** = 0.
  Hence y = (θ′ − θ)x_θ′, where x = x_θ + x_θ′ is the eigen-decomposition.
- The supports of x and y are disjoint, so 0 = xᵀy = (θ′ − θ)|x_θ′|². Hence x_θ′ = 0 and y = 0. ∎

So an integral eigenvector is a local object: a set T, the induced graph B = Γ[T], and a vector x with Bx = θx and
sum 0. Since λ = 1 and μ = 2, B must also satisfy two local conditions: adjacent vertices have at most one common
neighbour in T, and non-adjacent vertices have at most two. This gives (c).

**Lemma 2.6** (maximum modulus). A nonzero integral eigenvector x with M = max|x_i| has |x|² ≥ M² + 7M. So
eigenvectors of norm at most 14 have entries in {0, ±1}.

*Proof.*
- Take x_v = M > 0. The equation at v gives a positive (θ = 3) or negative (θ = −4) neighbour mass of at least
  |θ|M ≥ 3M. Together with v and the zero sum, both signs then carry mass at least 4M.
- Since x² ≥ |x| on the integers, |x|² ≥ M² + 3M + 4M. For M ≥ 2 this is at least 18. ∎

**Lemma 2.7** (±1 eigenvectors). Let x = **1**_P − **1**_Q with |P| = |Q| = p be a θ-eigenvector, and let c be the
number of edges between P and Q.

- (θ = −4) Then p ≥ 7. If p = 7, Γ[P ∪ Q] is the incidence graph of the complement of the Fano plane.
- (θ = 3) Then (p, c) ∈ {(6, 0), (7, 1)}.
  - For p = 6, Γ[P] and Γ[Q] are triangular prisms with no edges between them. This vector has norm 12.
  - For p = 7, (+3) of Theorem 2.1 holds.

*Proof.*

θ = −4:
- Every w ∈ Q has d_P(w) = 4 + d_Q(w) ≥ 4.
- Count paths u–w–u′ with u, u′ ∈ P and w ∈ Q. A pair in P has at most 2 common neighbours, so the count is at
  most p(p − 1) − e_P. It is at least 6p + 8e_Q.
- So 6p ≤ p(p − 1), that is, p ≥ 7. At p = 7 everything is tight:
  - e_P = e_Q = 0, and every w ∈ Q has exactly 4 neighbours in P;
  - every pair of points has exactly 2 common neighbours, all in Q.
- So the neighbourhoods of the blocks form a 2-(7, 4, 2) design. Two equal blocks would have 4 common neighbours,
  so the 7 blocks are distinct.
- Its complement is a 2-(7, 3, 1) design, the Fano plane, which is unique (D1(b): the 30 labelled Fano planes form
  one orbit).

θ = 3:
- Every v ∈ P has d_P(v) = 3 + d_Q(v), so 2e_P = 3p + c.
- Count paths inside P, using C(3 + d, 2) = 3 + 3d + C(d, 2): 3p + 3c ≤ 2·C(p, 2) − e_P. With 2e_P = 3p + c this
  gives 7c ≤ 2p² − 11p. That leaves (6, 0), (7, 1) and (7, 3) (D1(b)).
- (7, 3): equality holds throughout, so every edge of Γ[P] lies in exactly one triangle. The edges then split into
  triangles and every degree is even. But four vertices have d_P = 3.
- (6, 0): Γ[P] is 3-regular on 6 vertices. K₃,₃ has non-adjacent pairs with 3 common neighbours, so Γ[P] is the
  prism.
- (7, 1): exactly one vertex of P has degree 4 in Γ[P], namely the end of the single cross edge, and the others have
  degree 3. No vertex of Q has two neighbours in P, so all common-neighbour conditions on P live inside Γ[P]. The
  graphs passing them are the copies of G₇ (brute force above), and the cross edge joins the two hubs.
- All cross pairs have at most one common neighbour, so every double G₇ is admissible. ∎

*Proof of (b).*
- By (a) and Lemma 2.4, r = r₁ + r₂ with integral eigenvectors r₁ ∈ E₃, r₂ ∈ E₋₄ and |r₁|² + |r₂|² = 14.
- By Lemmas 2.6 and 2.7, a nonzero r₂ has norm at least 14, and a nonzero r₁ has norm 12 or at least 14. So one of
  them is 0, and the other is one of the two doors.
- Sr = −(1 + 2θ)r gives Sr = 7r for θ = −4 and Sr = −7r for θ = 3. ∎

*Proof of (d).*
- W = S − (2/14)·r(Sr)ᵀ = S ∓ rrᵀ.
- Since σ = 0, s_r fixes the hub 7·**1** (the hub transforms by the same reflection, WHY_SYMMETRIC.md Lemma 4.1).
- On T × T, an off-diagonal entry is S_uv ∓ r_u r_v with both terms ±1, so it is 0 or ±2. A diagonal entry is ∓1.
- W is symmetric and every column has norm 98. In a column of T this is 85 (outside T, unchanged) + 1 (diagonal)
  + 4·(number of ±2 entries), so there are exactly three entries ±2.
- Hence E(W) = 2 · 42 = 84 for either door. ∎

Three independent derivations agree (D1(b)):
- the counting proofs above;
- the brute force over 7-vertex graphs;
- a CP-SAT enumeration of all local configurations of norm at most 14, over all 22 integer shapes and both
  eigenvalues. It uses a single worker, so OPTIMAL means a complete search, and lex-leader symmetry breaking, which
  is sound. It returns exactly three classes: the prism pair (norm 12) and the two doors.
- Control: without symmetry breaking, the norm-12 search returns 3600 = 6!·6!/144 labelled solutions, which is
  exactly the orbit size.

## 3. The two doors as induced subgraphs

Both doors pass the local tests for an srg(99, 14, 1, 2) (D1(c)).

- *Common neighbours.* Adjacent vertices have at most 1 common neighbour in T, non-adjacent at most 2.
- *Interlacing.*
  - Fano door: spectrum ±4 and ±√2 (six times each).
  - Double G₇: characteristic polynomial (λ − 3)(λ − 1)³(λ + 1)²(λ² − 2λ − 5)(λ² + 2λ − 1)³.
  - Both spectra lie in [−4, 14], with at most one eigenvalue above 3 (exact root counts).
- *The 85 outside vertices.* Each outside vertex v meets T in a pattern N(v) ∩ T with three properties:
  - zero x-sum (the eigen-equation at v);
  - it induces a matching (N(v) is a perfect matching);
  - every pair in it may still share a neighbour.

  The patterns must also give exactly the remaining common-neighbour counts. An integer program finds solutions
  for both doors, and they are re-checked by direct arithmetic.
  - Fano door: the counts force the solution. Two points already have both common neighbours inside T, and so do
    two blocks. So an outside vertex meets T in nothing, or in one point and one block. That gives 28·1 + 21·2 = 70
    vertices next to T and 15 away from it.
  - Double G₇: the solution found has 61 outside vertices meeting T in 2 vertices and 7 meeting it in 4.

So nothing local excludes either door. Whether every 99-graph, or some, must contain one is open.

## 4. What it means for the descent

- **A well of depth 84.**
  - Every reflection neighbour of a graph simplex has excess exactly 84.
  - The graph sits at the bottom of a well with one door for each induced copy of the two configurations.
  - A walk guided by excess sees no slope near a graph: from excess 84 it has to hit one of these few points exactly.
- **The hub arrives first.**
  - The last step keeps the hub, since r·t = 7σ = 0 (for DSP, r·t = 7(Dᵀr)·**1** = 0 as well).
  - WHY_SYMMETRIC.md §5 showed that the walk needs moves with r·t ≠ 0 to spread the hub from (49, 5, …, 5) to
    (±7, …, ±7). Now we know when: all such moves must come before the final step.
- **Isolation.**
  - A 99-graph with neither door has no integral reflection neighbour at all. Then no walk of norm-7 and norm-14
    reflections ends at it.
  - This refines Proposition 5.1 of WHY_SYMMETRIC.md, which said only that no neighbour is a graph.
  - A walk that must reach every 99-graph needs longer moves.
- **Longer moves.**
  - A reflection keeps integrality whenever |r|² divides 2(r·v_j) for all j.
  - The reflection in a column, r = v_j (norm 98), always qualifies: Vᵀv_j = 49(e_j + **1**) gives
    s_{v_j}V = V − v_j(e_j + **1**)ᵀ. Its columns are v_k − v_j and −v_j. This is the same simplex with v_j as the
    new origin: re-basing is a reflection.
  - Products of reflections with non-integral intermediate steps are not covered here.
- **Remark: the shortest vectors of L_S** (proved, D1(e)).
  - Every nonzero r ∈ L_S has |r|² ≥ 9. Equality holds exactly for r = ±**1**_U with U a 3 × 3 grid, that is, an
    induced srg(9, 4, 1, 2).
  - Equality at σ = ±9 forces r = ±**1**_U with (A − 3I)**1**_U = **1**. So U induces a 4-regular graph and every
    other vertex has exactly one neighbour in U, which is the grid as a perfect code (earlier work; THREE_AND_SEVEN.md
    Remark 3.5, TWIST99.md Theorem 1). Then S**1**_U = 7·**1**_{outside U}.
  - With σ = 0 the shortest possible vectors are the prism pairs (norm 12). Neither norm 9 nor norm 12 gives a
    reflection.

## 5. What is new here

- Theorem 2.1: the complete list of integral reflection neighbours of a 99-graph simplex. There are two doors (the
  Fano-complement incidence graph and the double G₇), the neighbour has excess 84, and the hub is fixed.
- The classification of the {0, ±1} eigenvectors of norm at most 14 of an srg(99, 14, 1, 2).
  - θ = −4: only the Fano-complement incidence graph (norm 14).
  - θ = 3: the prism pair (norm 12) and the double G₇ (norm 14).
  - For comparison, the general weight-distribution bound on eigenvector supports gives only 8 here, for both
    eigenvalues (Lemma 1 of the survey by Sotnikova and Valyuzhenich, [arXiv:2102.11142](https://arxiv.org/abs/2102.11142)).
- The lattice reading of grids (norm-9 vectors of L_S) is a reformulation of the earlier perfect-code fact.
- Cited ingredients: WHY_SYMMETRIC.md Lemma 4.1 and Proposition 5.1; FREY_SEARCH.md Theorems 4.3 and 4.4; the
  uniqueness of the Fano plane and of srg(9, 4, 1, 2).

## Reproduce

    python3 -I scripts/descent.py      # D1(a)-(e), about 30 s; prints the report
