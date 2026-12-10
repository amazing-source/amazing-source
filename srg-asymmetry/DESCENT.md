# The descent: the last step onto a 99-graph

WHY_SYMMETRIC.md §5 left a walk open: start from a known integer simplex (FREY_SEARCH.md Theorem 4.3) and move by
integral reflections until the excess reaches 0, which is exactly a 99-graph. Before taking such a walk, we check the
rope. Which simplices are one step from a graph? This note answers that completely. Part 2 calibrates the walk in the
50-world. Part 3 shows that this start cannot reach a graph: its first row never changes (Theorem 10.1). Part 4
widens the steps from reflections to all 7-neighbour steps, classifies them (13 types), and shows that none of them
changes the first row at the start. Part 5 reads the frozen row mod 5, completes the list of first steps, and looks
at second steps and at steps of index 49. Part 6 follows walks of any length. No walk that only goes up, and no walk
of pair steps, ever changes the first row. Experiments with walks that mix every kind of step suggest that no walk of
7-neighbour steps does. Part 7 finds a stronger invariant, the shadow of the start, that every up-step keeps. It
reduces the open case to two linear conditions on each down-step. Part 8 gives the first condition a geometric
meaning: the start stays below exactly when the frame stays as close to the start as its 7-rank allows, so a
down-step keeps it below exactly when it moves toward the start. Part 9 looks for starts without a frozen row. Every
integral reflection of every simplex keeps the hub mod 10, so a reflection walk reaches a graph only from a start
whose hub entries are all ≡ ±3 (mod 10). Starts without a frozen row exist, but the ones found there still fail
this test. Part 10 finds a start that passes it, with the hub 7·𝟏 of a graph, from a cyclic group of order 11.
Part 11 enumerates all the moves of the walks from it. The start stays below, so the walk lives in a cone above the
start and runs dry about thirteen up-steps up, near excess 1950. A graph reachable from the start would have the
start's 21-dimensional code inside its own, which a start not built from a graph is unlikely to meet. Part 12 shows
that no simplex has 7-rank 2 or 3. So every start fixes at least 4 dimensions of the code, and then the count of
Part 11 tolerates no start at all. Part 13 shows that the ratchet breaks: two reflections lose the start, so the count
no longer applies. The walks still stall, though. At every stall most of the remaining excess is forced by the
residues of the simplex mod 7. In the 50-world all of it is, and the 26-world stalls the same way.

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

# Part 2. Calibration in the 50-world

Before walking in the 99-world, we walked where the answer is known.

## 6. The 50-world

**Short answer.**
- The walk from 7I does not reach the Paley conference matrix C. Every annealed excess descent we ran stalls at
  excess 500 to 720, and the target sits at 0 (§7).
- The guide works near the target. From 5 to 40 random moves away, a cold descent usually finds its way back, in
  5 to 18 steps (§7).
- The reason is the code mod 7, which acts as a ratchet:
  - every move changes the 7-rank by exactly one;
  - the rank drops only through in-code moves, and these depend on the code alone (Lemma 6.1);
  - the Paley code has none, because its code lattice has minimum norm 42 (Theorem 6.2).

  So the walk commits to a code in its first steps and cannot take it back.
- Two exact consequences follow. Every path from 7I to the target has at least 18 steps (Theorem 6.2). The walk can
  never land on C itself, only on signed copies DCP with det D · det P = −1 (spinor parity, Proposition 6.4).
- For the 99-world (§8), the start has 7-rank 16 and a 99-graph has 7-rank between 26 and 44. That is past the
  point where a random code of that dimension would allow any moves. The last rank increases must use structural moves, and an
  excess-guided walk does not find them. The descent has to be steered by the code.

### 6.1 Setting

- V is an integer 50 × 50 matrix with VᵀV = 49I, so VVᵀ = 49I as well. Moves and excess are as in §1, with n = 50.
- Excess 0 means each column, and each row, has 49 entries ±1 and one 0. After a column permutation the zeros lie
  on the diagonal, and V is a conference matrix of order 50.
- **Start: 7I**, with excess 2100. Up to signed permutations this is the unique maximum: E(V) = 2450 − ‖V‖₁, and
  every column has ‖v‖₁ ≥ ‖v‖₂ = 7, with equality only for ±7e_i.
- **Target: the Paley conference matrix** C = [[0, **1**ᵀ], [**1**, Q]], where Q_xy = χ(y − x) on F₄₉ (q = 49).
- **Codes.**
  - C_V is the column space of V mod 7, and ρ(V) = dim C_V = rank₇ V.
  - C_V is self-orthogonal (VᵀV ≡ 0), so ρ ≤ 25.
  - The code lattice is Λ(C_V) = C_V + 7Z⁵⁰. The reflection lattice of §1 is L_V = C_V^⊥ + 7Z⁵⁰, which contains
    Λ(C_V).
- A move r is **in-code** if r mod 7 lies in C_V.

**Lemma 6.1** (code dynamics; proved, D2(b)). Let r be a move at V and V′ = s_r V. Write r̄ for r mod 7.

- (i) C_V′ ⊂ C_V + ⟨r̄⟩.
- (ii) If r̄ ∉ C_V, then ρ(V′) = ρ(V) + 1 and C_V′ = C_V + ⟨r̄⟩.
- (iii) If r̄ ∈ C_V, then ρ(V′) = ρ(V) − 1 and C_V′ is a hyperplane of C_V.
- The in-code moves at V are exactly the vectors of norm 7 or 14 in Λ(C_V). This set depends only on the code.
- So every move changes the 7-rank by exactly one, and along any walk ρ(V_k) ≡ ρ(V_0) + k (mod 2).

*Proof.*
- V′ = V − c·r uᵀ with u = Vᵀr/7 integral and c = 14/|r|². Mod 7, each column of V′ is a column of V minus a
  multiple of r̄. This gives (i).
- For (ii), let r̄ ∉ C_V. If V̄′x = 0 then V̄x = c(ūᵀx)r̄, so both sides vanish. Hence ker V̄′ = ker V̄ ∩ ū^⊥, and
  ρ(V′) = ρ(V) + 1 unless ū lies in the row space of V̄.
- That cannot happen. If u = Vᵀy + 7w, then Vᵀ(r − 7y) = 49w. Multiplying by V and using VVᵀ = 49I gives
  r − 7y = Vw, so r̄ ∈ C_V. Then C_V + ⟨r̄⟩ has dimension ρ + 1 and contains C_V′.
- For (iii), write r = Vy + 7w. Then u = 7y + Vᵀw, so V̄′ = V̄ − c·V̄ȳ·w̄ᵀV̄ = V̄(I − c·ȳw̄ᵀV̄). The factor
  I − c·ȳw̄ᵀV̄ is singular exactly when c·(w̄ᵀV̄ȳ) = c·(r·w) ≡ 1, and then V̄′ has rank ρ − 1 (its kernel gains ȳ,
  and V̄ȳ = r̄ ≠ 0). Expanding |r|² = r·(Vy) + 7r·w with VᵀV = 49I gives |r|² = 49(|y|² − |w|²) + 14·r·w. So
  |r|²/7 ≡ 2·r·w (mod 7), and c·(r·w) ≡ 1 holds for both norms: r·w ≡ 1 with c = 1 for norm 14, and r·w ≡ 4 with
  c = 2 for norm 7.
- Every vector of Λ(C_V) satisfies Vᵀr ≡ 0, because C_V ⊥ C_V. So its vectors of norm 7 or 14 are moves. ∎

The lemma holds verbatim in the 99-world. There VᵀV = 49(I + J) and VVᵀ = 49I + ttᵀ, and the two places where the
proof multiplies through pick up terms along **1** and the hub t = V**1**/10. These terms are 7-integral, because 10
and 100 are units mod 7.

**Theorem 6.2** (the Paley target; computed exactly, D2(a), (c), (d)).

- (a) C is symmetric, C² = 49I and ρ(C) = 16.
- (b) The moves at C are 37800 vectors of norm 14, and there are none of norm 7.
  - Each is a ±1 vector on 14 coordinates and an eigenvector, Cr = ±7r, with 18900 for each sign.
  - Every neighbour is C ∓ rrᵀ with excess 84, exactly as in Theorem 2.1(d).
  - L_C also has 350 vectors of norm 8 and 14700 of norm 12, all ±1 eigenvectors. They are not moves.
- (c) The code lattice Λ(C_C) has minimum norm 42, attained by 2800 vectors. Hence:
  - no matrix whose code is the Paley code has an in-code move;
  - every move at C raises the 7-rank to 17;
  - a reflection path from 7I to C, or to any DCP with D and P signed permutations, has at least 18 steps.

*Proof of the consequences in (c).*
- By Lemma 6.1, only in-code moves lower the rank, and Λ(C_C) has no vector of norm 7 or 14.
- ρ(7I) = 0, each step changes ρ by at most one, and the state just before C has ρ = 17. So reaching it takes at
  least 17 steps, plus the last one.
- The neighbours of DCP are D·(neighbours of C)·P, with the same ranks. ∎

Both enumerations are exact. They use a Fincke–Pohst search in rational arithmetic, in which floats only propose
candidates that are then filtered exactly; D2(d) takes about 5 minutes.

**Lemma 6.3** (proved, D2(e)). Let V be symmetric with V² = 49I. Let U be its −7-eigenspace and Λ_U = U ∩ Z⁵⁰.
Then the 7-adic valuation of det Λ_U is ρ(V).

*Proof.*
- Λ_U and Λ_U⊥ are primitive and orthogonal in Z⁵⁰, so det Λ_U = [Z⁵⁰ : Λ_U ⊕ Λ_U⊥].
- An integral x lies in Λ_U ⊕ Λ_U⊥ exactly when P_U x is integral, where P_U = (7I − V)/14.
- At the prime 7 (where 2 is a unit) this says (7I − V)x ≡ 0, that is, Vx ≡ 0 (mod 7). This is a condition of
  codimension rank₇ V. ∎

This is the 50-world form of CODE99.md Theorem 3.1(a), det L_s = 9·7^g.

**Proposition 6.4** (spinor parity; proved, D2(e)). For V with VᵀV = 49I put π(V) = v₇(θ(V/7)) + [det V < 0]
(mod 2). Here θ is the spinor norm on O(50, Q), with values in Q*/Q*².

- (i) Integral reflections preserve π, and π(7I) = 0.
- (ii) Multiplying by a signed permutation D, on either side, changes π by [det D < 0].
- (iii) For symmetric V, π(V) ≡ ρ(V) + dim U (mod 2).
- (iv) For the Paley matrix, π(C) ≡ 16 + 25 ≡ 1. So no reflection path from 7I ends at C itself. A path can end at
  DCP only if det D · det P = −1.

*Proof.*
- (i): θ is a homomorphism, and s_r has θ(s_r) = |r|² ∈ {7, 14}, of valuation 1, and determinant −1.
- (ii): D is a product of reflections in vectors of norm 1 and 2.
- (iii): V/7 is the reflection in U. So θ(V/7) ≡ det Λ_U, of valuation ρ by Lemma 6.3, and det(V/7) = (−1)^dim U.
- (iv): C has trace 0, so dim U = 25. ∎

So π splits every class in two halves, and the walk from 7I lives in one of them. It does not keep the walk away
from the Paley class, but it decides which copies the walk can land on. A symmetric V stays symmetric under s_r
exactly when r is an eigenvector of V. So a walk through symmetric matrices can only end at symmetric matrices with
π = 0, and never at C.

## 7. Experiments (observed)

The runs use `scripts/descent_walks.py`, with the seeds listed in its header. Output is in
`results/descent/walks.txt`; the long runs (explore, and kicks with k ≥ 100) are in `results/descent/walks_*.txt`.

| run | what it does | outcome |
|---|---|---|
| walk 1 | annealed excess descent from 7I, 200 steps, T from 20 to 0.5 | best 590 (7-rank 22) |
| walk 2 | the same, with the 7-rank capped at 16 | best 522 (7-rank 16), then locked |
| phi 21, phi 22 | potential excess + β·rank₇, with β = 30 and β = 80 | best 500 and 514 |
| explore 11, 12 | explore-and-quench from 7I, 142 and 150 rounds | best 562 and 672 |
| kicks | from C, k random moves, then a cold descent (T from 2 to 0.2) | k = 5, 10, 20: 4 of 4 return to 0; k = 40: 3 of 4; k = 100: 1 of 2 |
| ascent | excess ascent from C (7I is the unique maximum) | stops at a local maximum, 792, after 17 steps |
| rank | from C, minimize the 7-rank | lowest 15; it ends at 7-rank 21, where every move is one of its last 20 steps |

- **The stall.**
  - All descents from 7I end at excess 500 to 720 and 7-rank 16 to 24.
  - Their columns have about 18 zeros and 3 to 7 entries ±2. The target has one zero per column.
- **A wide basin, reached only from nearby.**
  - After 10 or more kicks, the states have the same excess (470 to 630) and 7-rank (20 to 24) as the stalled
    ones, and they still return, in 10 to 18 steps.
  - Excess and rank do not tell the two kinds apart. What the kicked states still carry is the Paley code: they
    keep 13 to 16 of its 16 dimensions (run `keep`).
- **No monotone road from the top.** An ascent from C that reached 2100 would reverse into a monotone descent from
  7I. It stops at 792.
- **The moves are structural.** The walks enumerate all moves once ρ ≥ 12. At 7-rank 21 to 24 they see tens to
  hundreds of moves, where a random code of that dimension would allow about 0.01 to 0.00004 (D2(g)). By that count,
  essentially every move used above 7-rank 19 comes from structure in the current matrix, not from chance.

## 8. What the calibration says for the 99-world

- **Ranks.**
  - The start (FREY_SEARCH.md Theorem 4.3) has 7-rank 16 and excess 3724 (D2(f)).
  - A 99-graph's simplex S has 7-rank g = dim C_Γ, with 26 ≤ g ≤ 44 (CODE99.md Theorems 3.1 and 7.4). The
    7-part of det L_s = 9·7^g there is the 99-world form of Lemma 6.3.
  - Lemma 6.1 holds in the 99-world (D2(f) checks it on 51 moves along a walk from the start). So every walk from
    the start to a 99-graph has at least g − 16 ≥ 10 steps, and its length has the parity of g.
- **Where moves come from.**
  - A random code of dimension ρ in length 99 allows about (r₉₉(7) + r₉₉(14))/(2·7^ρ) moves: 80 at ρ = 22, 1.6 at
    ρ = 24 and 0.03 at ρ = 26 (D2(g)).
  - A 99-graph is past that threshold. Its moves are exactly the doors of Theorem 2.1, and possibly there are none.
  - The moves a quick search finds at the start (the LLL basis vectors of L_V and their sums and differences, about
    a thousand per state) all keep the hub: r·t = 0 (D2(f)). So do both families of WHY_SYMMETRIC.md §4. A walk to a
    graph has to move the hub from (49, 5, …, 5) to (±7, …, ±7), so it needs moves these searches do not see.
- **Verdict.**
  - In the 50-world the target sits below the random threshold (244 expected moves at ρ = 16) and has 37800
    doors. The blind walk still does not find it.
  - In the 99-world the target sits past the threshold, with only door moves. An excess-guided walk is therefore
    not a search method for the 99-graph.
  - What the calibration does give is the right coordinate, the code. A 99-graph is determined by its code
    (FOUR_VERTEX.md Theorem 9.12, CODE99.md Corollary 2.2), so a steered descent is a search for the code.
- **The test for any new move design.** A rule that picks moves by their effect on the code must first take 7I to a
  conference matrix in the 50-world.
- **Part 3 settles this start.** The moves that would spread the hub from (49, 5, …, 5) do not exist anywhere on a
  walk from it: row 0 never changes (Theorem 10.1).

## 9. What is new in Part 2

- Lemma 6.1: every integral reflection of an integer frame or simplex changes its 7-rank by exactly one. It adds
  r mod 7 to the code, or, for an in-code move, cuts the code to a hyperplane.
- Theorem 6.2: the reflection neighbours of the Paley conference matrix of order 50 (37800 doors, excess 84), its
  code lattice (minimum 42), and the bound of 18 steps from 7I.
- Proposition 6.4: spinor parity separates C from 7I; only the copies DCP with det D · det P = −1 can be reached.
- The calibration data of §7, with the reading that the code, not the excess, decides whether a walk can arrive.
- Standard ingredients: the spinor norm and the glue of primitive sublattices of Z^n.

# Part 3. The frozen row

The walk starts at the simplex V₀ of FREY_SEARCH.md Theorem 4.3. Its row 0 is (0, 5, …, 5). This part shows that
this row never changes, so the walk cannot reach a graph.

## 10. The theorem

**Short answer.**
- **Theorem 10.1.** At any simplex whose row 0 is (0, 5, …, 5), every move has norm 14 and r₀ = 0. So s_r fixes e₀
  and keeps row 0.
- **Corollary 10.2.** No walk of moves from the start reaches a 99-graph, even with relabelling and re-basing.
  - Along a walk of moves, row 0 stays (0, 5, …, 5), the hub keeps t₀ = 49, and the excess stays at least 1960
    (row 0 alone).
  - A graph simplex has all entries in {0, ±1} and all hub entries ±7.
- **Proposition 10.3.** Other integral reflections do not help. At these simplices they are signed row
  permutations, moves of norm 14, re-basings and column swaps.
- The proof is a short count mod 7. An exhaustive search at the start, by a different method, gives the same answer
  there (§11).
- The start does have moves that change the hub: 3 211 264 of them, from pairs of lines in AG(2, 7) (§11). Each
  changes 14 hub entries by −10 and keeps row 0.

**Theorem 10.1** (proved, D3(a), (b)). Let V be an integer 99 × 99 matrix with VᵀV = 49(I + J) whose row 0 is
(0, 5, …, 5). Then every move r at V has |r|² = 14, r₀ = 0 and r·t ∈ {0, ±70, ±140}.

*Proof.*
- **The shape.** Let c be column 0 of V below row 0, and V′ the other 98 columns below row 0.
  - The Gram matrix gives V′ᵀV′ = 49I + 24J and V′ᵀc = 49·**1**.
  - Since V′ᵀ(V′**1**) = 2401·**1** and V′ is invertible, c = V′**1**/49.
  - Hence the hub is t = V**1**/10 = (49; 5c). The lower right block of VVᵀ = 49I + ttᵀ gives V′V′ᵀ = 49I + 24ccᵀ.
- **Two equations.** Let r = (a; x) be a move, with m = |x|² = |r|² − a².
  - Vᵀr ≡ 0 says c·x ≡ 0 and u = V′ᵀx ≡ −5a·**1** (mod 7). Put c·x = 7γ.
  - Then Σu_j = (V′**1**)·x = 49 c·x = 343γ.
  - And |u|² = xᵀV′V′ᵀx = 49m + 24·49γ².
- **The count.** Write u_j = e + 7k_j with e ∈ {0, …, 6} and e ≡ −5a (mod 7).
  - The two equations become Σk_j = 49γ − 14e and Σk_j² = m + 24γ² + 2e² − 14eγ.
  - So Σk_j² − (Σk_j)²/98 = m − γ²/2.
  - For 98 integers with sum S, Σk_j² ≥ S²/98 + ρ(98 − ρ)/98, where ρ = S mod 98 (spread S as evenly as
    possible). Also Σk_j² ≡ S (mod 2).
  - Hence m ≡ γ (mod 2), and m ≥ m − γ²/2 ≥ ρ(98 − ρ)/98. Here ρ ≡ −14e if γ is even, and ρ ≡ 49 − 14e if γ is
    odd. For e = 0, …, 6 the bound is

    | γ | e = 0 | 1 | 2 | 3 | 4 | 5 | 6 |
    |---|---|---|---|---|---|---|---|
    | even | 0 | 12 | 20 | 24 | 24 | 20 | 12 |
    | odd | 24.5 | 22.5 | 16.5 | 6.5 | 6.5 | 16.5 | 22.5 |

- **The cases.** |r|² ≤ 14 gives |a| ≤ 3, and the parity of γ is that of m.

  | a | e | norm 7 | norm 14 |
  |---|---|---|---|
  | 0 | 0 | m = 7, γ odd: 7 < 24.5 | m = 14, γ even: possible when γ² ≤ 28 |
  | ±1 | 2, 5 | m = 6, γ even: 6 < 20 | m = 13, γ odd: 13 < 16.5 |
  | ±2 | 4, 3 | m = 3, γ odd: 3 < 6.5 | m = 10, γ even: 10 < 24 |
  | ±3 | 6, 1 | (m < 0) | m = 5, γ odd: 5 < 22.5 |

- Only a = 0 at norm 14 survives, with γ ∈ {0, ±2, ±4}. Then r·t = 49a + 5c·x = 35γ. ∎

D3(b) runs this count in exact arithmetic. It can fail, and its controls show it is not empty. It allows a = 0 at
norm 14. It also allows a = ±2 at norm 11 (with equality), and such lattice vectors exist: r = (2; **1**_ℓ; 0) for
a line ℓ of square direction (see Proposition 11.2). They are not moves.

**Corollary 10.2** (proved). Start at V₀ and apply any sequence of moves, signed permutations of rows, permutations
of columns and re-basings (§4). No simplex on the way is a graph simplex DSP.

*Proof.*
- A move at a simplex with this row has r₀ = 0, so s_r e₀ = e₀. Row 0 of s_r V is e₀ᵀ s_r V = (s_r e₀)ᵀ V = e₀ᵀ V.
  By induction, row 0 stays (0, 5, …, 5) along any walk of moves.
- A signed row permutation moves the row and may negate it. A column permutation moves its zero. Theorem 10.1
  applies to DVP, whose moves are Dr. So "some row equals ±5(**1** − e_j)ᵀ" survives these.
- Re-basing keeps the code. The columns of s_{v_j}V are v_k − v_j and −v_j, so C_V, L_V and the moves are
  unchanged. Moves commute with re-basing: s_r s_{v_j} V = s_{s_r v_j} s_r V is the re-basing of s_r V at its column
  j. So every simplex on the way is a re-basing of one with the frozen row. It has an entry ±5: re-basing at a column
  with 5 in that row turns the row into −5 at two places and 0 elsewhere.
- A graph simplex DSP has all its entries in {0, ±1}. ∎

In terms of the 100 vertices of the simplex (the origin and the columns), a frozen row is a coordinate that takes
one value on 2 vertices and a value 5 apart on the other 98. Moves keep this coordinate on every vertex, and
re-basing only shifts it. For a graph simplex every coordinate takes values within 2 of each other.

The walk could also use other reflections. An *integral reflection* of V is a reflection s_r with s_r V integral.
Take r primitive and put N = |r|². Call a simplex *sealed* if, up to signed row permutations, column permutations
and one re-basing, its row 0 is (0, 5, …, 5) and its hub is t ≡ (−1; 5·**1**) (mod 10). V₀ is sealed.

**Proposition 10.3** (proved, D3(g)). Every integral reflection of a sealed simplex is one of these:
- a signed row permutation (N = 1, 2);
- a move of norm 14;
- a re-basing or a swap of two columns (N = 98).

Each maps a sealed simplex to a sealed one. So no sequence of integral reflections from V₀ reaches a graph simplex.

*Proof.*
- **The equation.** Put g = gcd(N, 2) and M = N/g. Since r is primitive, s_r V = V − (2/N) r (Vᵀr)ᵀ is integral
  exactly when Vᵀr = Mw with w integral.
  - From VVᵀ = 49I + ttᵀ, M²|w|² = |Vᵀr|² = 49N + (t·r)². Also t·r = **1**ᵀVᵀr/10 = MΣw/10.
  - So N·D = 4900g², where D = 100|w|² − (Σw)².
- **The bound.** D ≥ 99 for w ≠ 0.
  - If |w|² ≥ 100, Cauchy–Schwarz gives (Σw)² ≤ 99|w|², so D ≥ |w|².
  - Otherwise |Σw| ≤ |w|², so D ≥ |w|²(100 − |w|²) ≥ 99.
- **The filters.** N divides 4900g², and N ≤ 4900g²/99. Also (Σw)² ≡ −D (mod 100).
  - The kernels mod 2 and mod 5. det V = ±2 · 5 · 7⁹⁹, so V has rank 98 mod 2 and mod 5. Vᵀt = 490·**1**, so
    the kernel of Vᵀ mod 2 and mod 5 is spanned by t. Here t is odd in every entry, and t ≡ −e₀ (mod 5) after the
    permutations.
  - If 4 divides N, then M is even and Vᵀr ≡ 0 (mod 2). So r ≡ t (mod 2): all 99 entries are odd, and
    N ≡ 99 ≡ 3 (mod 8), a contradiction.
  - Only N ∈ {1, 2, 7, 14, 25, 49, 98} survive these filters.
- **The cases.** N = 1 and 2 are the signed row permutations, and N = 14 are the moves.
  - Re-basing keeps L_V (proof of Corollary 10.2). So Theorem 10.1 applies at the simplex before the re-basing,
    and there is no move of norm 7.
  - N = 25: r lies in the kernel mod 5, so r ≡ r₀e₀ (mod 5) with r₀ ≢ 0, since r is primitive. Then
    N ≡ r₀² ≢ 0 (mod 25).
  - N = 49 and 98: M = 49, and t·r = 49Σw/10 is an integer, so Σw = 10j. Then |w|² = 1 + j² or 2 + j².
  - In both cases |w|² is at least the least sum of squares of 99 integers with sum 10j, and |w|² ≡ Σw (mod 2).
  - N = 49 has no solution. N = 98 has two:
    - j = 0 and w = ±(e_a − e_b). Then r = ±(v_a − v_b), which swaps columns a and b.
    - j = ±10 and w = ±(**1** + e_a). Then r = ±v_a, the re-basing at column a.
- **Sealed to sealed.** A move has r·t ∈ {0, ±70, ±140} (Theorem 10.1, at the simplex before the re-basing), so
  t′ = t − (r·t/7) r ≡ t (mod 10). Re-basing at column j changes t to t − 10v_j. A move at a re-basing W of V is a
  move at V, and s_r W is a re-basing of s_r V (Corollary 10.2). The rest is relabelling.
- A sealed simplex has an entry ±5, and a graph simplex DSP does not. ∎

## 11. The start in detail

**Proposition 11.1** (computed exactly, D3(c)). At V₀ write r = (r₀; r₁; r₂) with r₁, r₂ ∈ Z⁴⁹ and s = r₁ + r₂.
Let Q be the core of the Paley conference matrix of §6.1, Q_xy = χ(y − x) on F₄₉.

- (a) r ∈ L_{V₀} exactly when Q̄s ≡ 3r₀·**1** (mod 7). This already forces Σs ≡ 0 (see the moment form below).
- (b) |r|² = r₀² + cost(s) + 2j for some j ≥ 0, where cost(s) = Σ⌈s_i²/2⌉ ≡ Σs (mod 2).
- (c) Every move at V₀ has norm 14 and r₀ = 0. So r·t = 5Σs with Σs ∈ {0, ±14}, and k = r·t/7 ∈ {0, ±10}.

*Proof.*
- (a): Modulo 7 both blocks 4I + A and A − 3I equal 4(J − Q). So V₀ᵀr ≡ (Σs; 5r₀**1** + 4(J − Q)s; the same),
  and r ∈ L_{V₀} exactly when Σs ≡ 0 and Q̄s ≡ 3r₀·**1**.
- (b): |r₁|² + |r₂|² = (|s|² + |d|²)/2 with d = r₁ − r₂ ≡ s (mod 2).
- (c): By (b), r₀ = ±3, and norm 7 with r₀ = ±2, fail on parity and size, since 7 divides Σs. Four finite
  families remain: r₀ = 0 at norm 7, r₀ = ±2 at norm 14, r₀ = ±1 at norms 7 and 14.
  - A meet-in-the-middle search on exact syndromes mod 7 finds no vector in any of them.
  - It pins a point by the maps x ↦ λx + b with λ a square, which preserve Q. It fixes the sign of Σs by x ↦ nx
    with n a non-square, which negates Q.
  - Each search shape finds a planted vector. A control with target −**1** returns exactly the four lines of square
    direction through 0. ∎

This is Theorem 10.1 at V₀, found by a method that does not use it, and it adds k ∈ {0, ±10}.

*Moment form.* Since Q_xy = N(y − x)³, with N the norm to F₇, expanding (y − x)³(ȳ − x̄)³ writes (Q̄s)_x as a
polynomial in x and x̄ of degree at most 3 in each. Its coefficients are nonzero multiples of the moments
M_ij = Σ_y s(y) y^i ȳ^j, and the monomials x^i x̄^j = x^(i+7j) are independent functions on F₄₉. So Q̄s ≡ 3r₀·**1** says M_ij ≡ 0 for 0 ≤ i, j ≤ 3 with (i, j) ≠ (3, 3), and
M_33 = Σ_y s(y) χ(y) ≡ 3r₀. In particular M_00 = Σs ≡ 0.

**Proposition 11.2** (proved; checked exactly, D3(d)). Let ℓ and ℓ′ be lines of AG(2, 7) = F₄₉ through a point p,
whose directions d and d′ have different quadratic character. Put p in both blocks and each other point of
ℓ ∪ ℓ′ in one block of your choice, and let r be the 0/1 vector of these 14 coordinates.
- Then r is a move at V₀ with r·t = 70, and s_r V₀ has hub t − 10r.
- This gives 784 · 2¹² = 3 211 264 moves.
- Two lines of the same character give no move.

*Proof.*
- For a line ℓ with direction d, Q̄**1**_ℓ ≡ −χ(d)·**1**.
  - At x ∈ ℓ: Σ_{y ∈ ℓ, y ≠ x} χ(y − x) = 6χ(d), because F₇* consists of squares in F₄₉.
  - At x ∉ ℓ: the sum is χ(d)·Σ_{s ∈ F₇} N(w + s)³ for some w ∉ F₇. This is a polynomial in s of degree 6 with
    leading coefficient 1, and Σ_s s^k ≡ 0 (mod 7) unless k is a positive multiple of 6. So the sum is −χ(d).
- So s = **1**_ℓ + **1**_ℓ′ has Q̄s ≡ 0, and r has r₀ = 0, |r|² = 14 and r·t = 5 · 14 = 70.
- For two lines of the same character, Q̄s ≡ −2χ(d)·**1** ≢ 0. ∎

**Lemma 11.3** (pull-back; proved, D3(e)). Let r be a move at V with r̄ ∉ C_V (an up-move), and V′ = s_r V. Then
L_{V′} = s_r(L_V ∩ {x : x·r ≡ 0 (mod 7)}).

- So the moves at V′ are the vectors s_r ρ for the moves ρ at V with ρ·r ≡ 0 (mod 7), with the same norm and the
  same ρ·t.
- Along a walk of up-moves the set of moves can only shrink, and every move pulls back to a move at the start of
  the walk.

*Proof.*
- If x·r ≡ 0, then s_r x is integral and V′ᵀ s_r x = Vᵀx. So s_r maps the right side into L_{V′}.
- L_V has index 7^ρ(V) in Z⁹⁹. The condition x·r ≡ 0 cuts it by exactly 7, because r̄ ∉ C_V = (L_V mod 7)^⊥.
- s_r preserves volume, and L_{V′} has index 7^(ρ(V)+1) by Lemma 6.1. So the two lattices are equal. ∎

D3(e) checks the lemma along a walk of five up-moves. D3(f) goes down from its end, through the undo of each step.
Every move found there still has r₀ = 0, as Theorem 10.1 requires.

## 12. What it means for the descent

- **The start is sealed.**
  - A walk by norm-7 and norm-14 reflections from FREY_SEARCH.md Theorem 4.3 never changes its row 0. With
    relabelling and re-basing it still never reaches a graph. Nor does a walk by any integral reflections
    (Proposition 10.3).
  - The same holds from every simplex reachable from it, including V₉ and the asymmetric simplices of
    WHY_SYMMETRIC.md §4.
  - This answers, for this start, the question WHY_SYMMETRIC.md §5 left open.
- **It explains what the walks saw.** Part 2 (§8) and WHY_SYMMETRIC.md §4 found only moves that keep the hub. The
  hub can move (Proposition 11.2), but only by multiples of 10, and never in entry 0.
- **What a start must avoid.** No coordinate may take one value on 2 vertices of the simplex and a value 5 apart
  on the other 98.
  - The proof uses only this row shape: for a ≠ 0 it puts all 98 entries of u in one nonzero class mod 7.
  - For other row shapes the count gives less. Whether other rows can freeze is open.
- **Next.** A walk to a 99-graph needs a different start: an integer simplex with VᵀV = 49(I + J) and no frozen
  row. Constructing one is the next step for the descent. Part 4 first tries wider steps from this start.

## 13. What is new in Part 3

- Theorem 10.1 and Corollary 10.2, the frozen row. At a simplex with row (0, 5, …, 5), every move has norm 14 and
  fixes that row, so the start of the descent cannot reach a 99-graph.
- Proposition 10.3: all integral reflections of these simplices. Only signed permutations, moves, re-basings and
  column swaps occur.
- Proposition 11.1: the moves at the start through the Paley conference code, by an exhaustive search that does
  not use Theorem 10.1.
- Proposition 11.2: 3 211 264 hub-moving moves at the start, from pairs of lines of different character.
- Lemma 11.3: up-moves only remove moves.
- Standard ingredients: the least sum of squares of integers with a given sum, and character sums along affine
  lines of F₄₉.

# Part 4. Wider steps

A reflection is the simplest rational isometry that keeps V integral, but not the only small one. This part takes
every step of index 7, classifies these steps, and asks whether one of them can change the frozen row.

## 14. Seven-neighbour steps

**Short answer.**
- A *7-neighbour step* replaces V by gV, where g is rational orthogonal, gV is integral, and the lattice g⁻¹Z⁹⁹
  meets Z⁹⁹ with index 7. Moves of norm 7 and 14 are such steps.
- There are 13 types of steps (Theorem 14.2). Eight are reflections, and five are new.
- Steps are local: one changes at most 14 rows of V.

**Lemma 14.1** (proved). Let g be a 7-neighbour step at V.
- g⁻¹Z⁹⁹ is the Kneser 7-neighbour N_v = {x ∈ Z⁹⁹ : x·v ≡ 0 (mod 7)} + Z·ṽ/7 along an isotropic vector v ∈ F₇⁹⁹,
  where ṽ is a lift with ṽ·ṽ ≡ 0 (mod 49).
- gV is integral exactly when Vᵀv ≡ 0 (mod 7), that is, v ∈ L_V/7Z⁹⁹. This is the condition for moves.
- Let S be the support of v and s = |S|. Then N_v = Z^(99−s) ⊕ N′, where N′ is the 7-neighbour of Z^S along v_S. So
  N_v ≅ Z⁹⁹ exactly when N′ ≅ Z^s.
- In that case the norm-1 vectors of N′ are ±w_k/7 (k = 1, …, s), with w_k ∈ Z^S, |w_k|² = 49 and w_k ≡ λ_k v_S
  (mod 7). The matrix W = (w_1 … w_s) has WᵀW = 49I. Up to signed row permutations, the step replaces the rows S of V
  by WᵀV_S/7 and keeps the other rows.

*Proof.*
- An index-7 sublattice of Z⁹⁹ that is the intersection with another unimodular lattice is {x : x·v ≡ 0}, with
  v isotropic. The unimodular lattices containing it are Z⁹⁹ and N_v. This is Kneser's construction.
- gV is integral when V Z⁹⁹ ⊆ g⁻¹Z⁹⁹ = N_v. Since V Z⁹⁹ ⊆ Z⁹⁹ already, this means V Z⁹⁹ ⊆ Z⁹⁹ ∩ N_v, that is,
  Vᵀṽ ≡ 0.
- With a lift ṽ supported on S, the condition x·ṽ ≡ 0 involves only x_S, which gives the splitting. A unimodular
  lattice decomposes uniquely as Z^m ⊕ (no norm-1 vectors), so Z^(99−s) ⊕ N′ ≅ Z⁹⁹ forces N′ ≅ Z^s.
- No e_i (i ∈ S) lies in N′. So the norm-1 vectors of N′ are (λṽ + 7y)/7 with norm 1, that is, w = λṽ + 7y with
  |w|² = 49. Such a w has all s entries nonzero.
- The rows of gV are (g⁻¹e_j)ᵀV, and {g⁻¹e_j} is an orthonormal basis of N_v: the e_i with i ∉ S, and the w_k/7. ∎

**Theorem 14.2** (classification; computed exactly, D4(a)). Change the signs of the coordinates so that v_S has
entries in {1, 2, 3}. Let (a, b, c) count the entries equal to 1, 2 and 3. Then N′ ≅ Z^s exactly when (a, b, c) is one
of the following, up to the rotation (a, b, c) ↦ (c, a, b), which is multiplication of v by 2:

| s | (a, b, c) | the step |
|---|---|---|
| 4 | (3, 1, 0) | reflection of norm 7, r = (1, 1, 1, 2) |
| 7 | (7, 0, 0) | reflection of norm 7, r = **1** |
| 3 | (1, 1, 1) | reflection of norm 14, r = (1, 2, 3) |
| 5 | (2, 3, 0) | reflection of norm 14, r = (1, 1, 2, 2, 2) |
| 6 | (5, 0, 1) | reflection of norm 14, r = (1, 1, 1, 1, 1, 3) |
| 8 | (6, 2, 0) | reflection of norm 14, r = (1, …, 1, 2, 2) |
| 11 | (10, 1, 0) | reflection of norm 14, r = (1, …, 1, 2) |
| 14 | (14, 0, 0) | reflection of norm 14, r = **1** |
| 6 | (2, 2, 2) | new |
| 7 | (1, 4, 2) | new |
| 8 | (1, 3, 4) | new |
| 9 | (3, 3, 3) | new |
| 10 | (4, 6, 0) | new |

*Proof.*
- By Lemma 14.1, N′ ≅ Z^s exactly when N′ has s pairs ±w/7 of norm-1 vectors.
- The number of w with w_i ≡ λv_i and |w|² = 49 is a coefficient of a product of theta series. The residue r
  allows x² ∈ {1, 36} for r = ±1, x² ∈ {4, 25} for r = ±2, and x² ∈ {9, 16} for r = ±3, among x² ≤ 49.
- So the number of pairs is the q⁴⁹ coefficient of θ₁^a θ₂^b θ₃^c + θ₁^c θ₂^a θ₃^b + θ₁^b θ₂^c θ₃^a, where
  θ₁ = q + q³⁶, θ₂ = q⁴ + q²⁵ and θ₃ = q⁹ + q¹⁶. It depends only on (a, b, c).
- Every entry of w is nonzero, so s ≤ 49. Over all (a, b, c) with s ≤ 49 and a + 4b + 2c ≡ 0 (mod 7), the count
  equals s for exactly 33 triples: the 13 rows above and their rotations. It never exceeds s.
- A step is a reflection s_r (|r|² = 7 or 14) exactly when some r ≡ λv has norm 7 or 14. That happens for the first
  eight rows and fails for the last five, whose shortest such r has norm at least 21. ∎

For example, for (2, 2, 2) with v = (1, 1, 2, 2, 3, 3), W is

    [ 1   1  -5   2   3   3 ]
    [ 1   1   2  -5   3   3 ]
    [-5   2  -3  -3  -1  -1 ]
    [ 2  -5  -3  -3  -1  -1 ]
    [ 3   3  -1  -1  -5   2 ]
    [ 3   3  -1  -1   2  -5 ]

Kneser neighbours of Zⁿ are the main tool of G. Chenevier, *Unimodular hunting* (arXiv:2410.18788), a method that
goes back to Bacher and Venkov. Its §1.8 describes the norm-1 vectors of the common sublattice. We did not find the
criterion or the table above there; they are our computation.

## 15. The frozen row under 7-neighbour steps

**Short answer.**
- A step keeps row 0 unless v₀ ≠ 0 (Proposition 15.1).
- At the start, no step has v₀ ≠ 0, so every 7-neighbour step keeps row 0 there (Theorem 15.3). The circles of
  AG(2, 7) give new steps at the start, and they keep row 0.
- Beyond the start, Theorem 10.1's count rules out v₀ ≠ 0 for the reflection types and for (2, 2, 2). For the other
  four new types the local tests we tried do not decide it (Proposition 15.2).

**Proposition 15.1** (proved). Let V have row 0 equal to (0, 5, …, 5) and hub t ≡ (−1; 5·**1**) (mod 10). Let g
be a 7-neighbour step along v with v₀ = 0. Then gV has the same row 0, and again its hub is ≡ (−1; 5·**1**)
(mod 10). So steps with v₀ = 0 map sealed simplices to sealed ones.

*Proof.*
- 0 ∉ S, so row 0 and t₀ = 49 are kept.
- By the proof of Theorem 10.1, t = (49; 5c), where c is column 0 of V below row 0. So c is odd in every entry.
  The new hub is gt. On S it is Wᵀt_S/7 = 5γ, with γ_k = c·w_k/7.
- Each w_k lies in L_V, with w_k,0 = 0 and |w_k|² = 49. The count in the proof of Theorem 10.1 holds for every
  vector of L_V, and it gives m ≡ γ (mod 2). Here m = 49, so every γ_k is odd.
- Steps commute with re-basing as moves do (g s_u = s_(gu) g), and re-basing keeps L_V. So the same holds for a
  re-basing of V. ∎

**Proposition 15.2** (computed exactly, D4(c)). Let V be as in Proposition 15.1. Then c is odd with |c|² = 98, so
c ∈ {±1}⁹⁸; sign the rows so that c = **1**. Let v ∈ L_V/7 be of one of the 13 types, with v₀ ≠ 0.
- Every vector of Zṽ + 7Z^S lies in L_V, so it must pass the count in the proof of Theorem 10.1.
- For the eight reflection types and for (2, 2, 2), every residue pattern of v fails it on a vector of norm at most
  70. (For the reflection types this is Theorem 10.1 again.)
- For (1, 4, 2), (1, 3, 4), (3, 3, 3) and (4, 6, 0), it leaves 54, 48, 108 and 36 residue patterns.
- A sharper local test does not decide them either. Let z_j be column j of V (j = 1, …, 98) on the rows S∖{0}.
  These satisfy Σz_j z_jᵀ = 49I + 24J, Σz_j = 49·**1** and v_rest·z_j ≡ −5v₀ (mod 7). The linear program for
  these moments, with every z_j of norm at most 10, is feasible for the first three patterns of each type (in floating
  point; capping the norm can only make it harder).

**Theorem 15.3** (computed exactly, D4(d), (e)). Every 7-neighbour step at V₀ has v₀ = 0, so it keeps row 0.

*Proof.*
- Suppose a step has v₀ = a ≠ 0. By Theorem 10.1 it is not a reflection. So it has one of the five new types, and
  its support has at most 10 points.
- Write v = (a; r₁; r₂) as in Proposition 11.1, and s = r₁ + r₂. By Proposition 11.1(a), Q̄s ≡ 3a·**1** ≢ 0, and
  s has weight at most 9.
- An exhaustive search (D4(d)) finds every s of weight at most 9 with Q̄s ≡ κ·**1** for some κ ∈ F₇, up to the
  symmetries of Q̄:
  - for κ ≠ 0, only λ·**1**_ℓ for lines ℓ, of weight 7;
  - for κ = 0, only vectors of weight 8 supported on the 294 circles N(y − p) = r (r ≠ 0).
- So s = λ·**1**_ℓ. Since Q̄**1**_ℓ ≡ −χ(d)·**1** (proof of Proposition 11.2), 3a ≡ −χ(d)λ, so a ≡ ±2λ.
- Outside row 0, v has at most 9 entries: the 7 points of ℓ and at most two more. These come from up to two split
  points (y ∈ ℓ with r₁(y) and r₂(y) both nonzero), or from one point y ∉ ℓ with r₁(y) = −r₂(y) ≠ 0.
- None of the residue patterns this allows is a type of Theorem 14.2 (D4(e)). ∎

*The search.*
- The maps x ↦ λx + b of F₄₉ preserve Q (λ a square) or negate it (λ a non-square). So we may assume that 0 and 1
  lie in the support.
- The search goes through all C(47, 6) = 10 737 573 sets of six more points. For each it finds, by exact
  elimination mod 7, every ninth point that completes a solution.
- The counts are exactly those that the lines and the circles predict.
  - 63 of the eight-point sets already carry a solution. 42 contain the line through 0 and 1. The other 7 + 7 + 7
    are the circles through 0 and 1, and the lines through just one of 0, 1 together with the other.
  - The other sets have 10 332 completing points in all, 4305 + 3·1722 + 82·7 + 41·7:
    - the line through 0 and 1 with two more points (861 sets, 5 choices of the point left out);
    - a circle through 0 and 1, or a line through just one of them, with one more point (287 sets each, 6 choices);
    - a circle through just one of them (82 circles, 7 choices);
    - a line through neither (41 lines, 7 choices).
- A planted vector of weight 9 through 0 and 1 is found.

The circles give new steps at the start. For example, take the circle N(y) = 1, where the circle functional is +1
on {±1, ±i} and −1 on {±2 ± 2i}, and split two of its points. This gives a step of type (4, 6, 0). The result is an
integral simplex with the same row 0. Its hub changes in 5 entries by multiples of 10, and its 7-rank rises from 16
to 17 (D4(b)). The search does not cover steps with v₀ = 0 whose s has weight 10. Proposition 19.4 covers them and
completes the list.

## 16. What it means for the descent

- **The first step from the start keeps the frozen row, whatever its kind.** Part 3 covers every integral reflection
  (Proposition 10.3), and Theorem 15.3 covers every 7-neighbour step.
- **Deeper in, it is open.** Steps of the new types with v₀ = 0 lead to new sealed simplices with new codes. Whether
  one of these has a step of type (1, 4, 2), (1, 3, 4), (3, 3, 3) or (4, 6, 0) with v₀ ≠ 0 is not decided by the
  count or by the moment LP.
- **Small steps are the point.** Any two integer simplices V, V′ with VᵀV = V′ᵀV′ = 49(I + J) differ by
  g = V′V⁻¹ ∈ O(99, Z[1/7]).
  - g is orthogonal and integral at every prime not dividing det V = ±2 · 5 · 7⁹⁹.
  - At 2 and 5 the lattice VZ⁹⁹ has cyclic discriminant group (Z/4 and Z/25), so it has only one unimodular
    overlattice there. Both Z⁹⁹ and g⁻¹Z⁹⁹ contain it.
  - So with steps of any index, every simplex is one step from the start. The frozen row is a statement about steps
    of index 7.
- **Next.** Search for a step with v₀ ≠ 0 after one or two circle steps. Alternatively, find an invariant finer than
  the count.

## 17. What is new in Part 4

- Lemma 14.1 and Theorem 14.2: the 7-neighbour steps between integer simplices, and their 13 types. Five of these
  types are not reflections.
- Theorem 15.3: no 7-neighbour step at the start changes the frozen row. Up to weight 9, the only solutions of
  Q̄s ≡ κ·**1** are the lines and the circles of AG(2, 7).
- Propositions 15.1 and 15.2: steps with v₀ = 0 keep the seal, and the count rules out v₀ ≠ 0 for nine of the 13
  types at every sealed simplex.
- Standard ingredients: Kneser neighbours of Zⁿ (as in Bacher–Venkov and Chenevier) and theta series.

# Part 5. The first step of every kind

Part 4 showed that no 7-neighbour step at the start changes the frozen row. This part reads that row mod 5,
completes the list of steps at the start, and looks one step further: after every first step, and through lattices
other than Z⁹⁹.

## 18. The frozen row mod 5

**Short answer.**
- A frozen row is the same as a row ≡ 0 (mod 5), and the same as a hub with t ≡ ±e_j (mod 5) (Lemma 18.1).
- So the number w₅ of hub entries prime to 5 measures the distance to a graph. It is 1 at the start and 99 at a
  graph simplex, whose hub entries are all ±7.
- A 7-neighbour step either keeps the frozen row where it is or removes it altogether. It never moves it
  (Lemma 18.2).

**Lemma 18.1** (proved; checked, D5(a)). Let V be an integer 99 × 99 matrix with VᵀV = 49(I + J), and t = V**1**/10.
These are equivalent:
- (i) V has a frozen row: a coordinate that takes one value on 2 of the 100 vertices (the origin and the columns)
  and a value 5 apart on the other 98;
- (ii) some row of V is ≡ 0 (mod 5);
- (iii) t ≡ ±e_j (mod 5) for some j.

The row in (i) and (ii) is row j of (iii), and there is only one.

*Proof.*
- det V = ±2 · 5 · 7⁹⁹, so V has rank 98 mod 5. Also Vᵀt = 490·**1** ≡ 0. From VVᵀ = 49I + ttᵀ,
  |t|² = tr VᵀV − 49 · 99 = 4851 ≡ 1 (mod 5). So the kernel of Vᵀ mod 5 is spanned by t.
- (ii) ⇔ (iii). Row j is ≡ 0 exactly when e_j lies in that kernel, that is, t ≡ λe_j with λ ≢ 0. Then
  λ² ≡ |t|² ≡ 1, so λ = ±1, and j is unique.
- (i) ⇒ (ii). The origin has value 0 in every coordinate, so all 100 values are ≡ 0 (mod 5).
- (ii) ⇒ (i). Write row j as 5m and give the origin the value 0. From VVᵀ = 49I + ttᵀ, 25|m|² = 49 + t_j², with
  t_j = Σm/2. So the 100 values satisfy Σ_{a<b} (m_a − m_b)² = 100|m|² − (Σm)² = 196.
  - Values on three or more levels give at least 1·1 + 1·98 + 1·98 = 197 unequal pairs. So there are two levels, on
    k and 100 − k vertices at distance δ, with k(100 − k)δ² = 196.
  - This forces k ∈ {2, 98} and δ = 1. ∎

**Lemma 18.2** (proved). Let V have its frozen row at j, and let g be a 7-neighbour step along v.
- If v_j = 0, then gV has its frozen row at j.
- If v_j ≠ 0, then the hub of gV has at least two entries prime to 5, so gV has no frozen row.

*Proof.*
- The new hub is gt. Off the support S of v it equals t, and on S it is Wᵀt_S/7 (Lemma 14.1).
- If j ∉ S, then t_S ≡ 0 (mod 5), so gt ≡ t.
- If j ∈ S, then (Wᵀt_S/7)_k ≡ ±3w_k(j) (mod 5), and t ≡ 0 off S.
  - The entries w_k(j), k = 1, …, s, form row j of W, so Σ_k w_k(j)² = 49, since WWᵀ = 49I. Each is prime to 7
    (Lemma 14.1), so |w_k(j)| ≤ 6.
  - If at most one of them were prime to 5, the others would be ±5, and 25(s − 1) < 49 with s ≥ 3 is impossible. ∎

So a walk to a graph must raise w₅ from 1 to 99, and the first step that raises it must touch the frozen row. Moves
at sealed simplices keep the hub mod 10 (Proposition 10.3), so they keep w₅ = 1.

## 19. The first step of every kind

**Short answer.**
- Every move at the start is an up-move (Proposition 19.1). So after one move, every 7-neighbour step still keeps
  row 0 (Corollary 19.2).
- Besides the circle steps, the start has *pair steps* (0; d; −d) (Proposition 19.3).
- These are all the non-reflection steps at the start (Proposition 19.4). The reason: up to weight 10, the code
  {s : Q̄s ∈ ⟨**1**⟩} has only the line words (weight 7) and the circle words (weight 8).

**Proposition 19.1** (computed exactly, D5(b)). Every move r at V₀ is an up-move: r̄ ∉ C_{V₀}.

*Proof.*
- Mod 7 the two blocks of V₀ agree, since 4I + A ≡ A − 3I. So every column of V₀ is (c₀; y; y) mod 7, with y in
  P = ⟨**1**, columns of Q̄⟩. Both C_{V₀} and P have dimension 16.
- P has minimum weight at least 8.
  - The maps x ↦ λx + b of F₄₉ map Q to ±Q, so they preserve P, and they act 2-transitively. So a word of weight
    2 to 7 can be moved to one whose support contains 0 and 1.
  - None of the 1 533 939 sets of 7 points containing 0 and 1 carries a nonzero word of P. No word has weight 1.
- A move has r₀ = 0 and |r|² = 14 (Theorem 10.1). If r̄ were in C_{V₀}, it would be (0; y; y) with y ∈ P ∖ 0. Then
  r would have at least 16 nonzero entries, and |r|² ≥ 16. ∎

A control: adding the indicator of a line to P creates a word on that line.

**Corollary 19.2** (proved; checked, D5(c)). Let V₁ be reached from V₀ by up-moves, for example by any single move.
Then L_{V₁} ⊆ L_{V₀}, and every 7-neighbour step at V₁ keeps row 0.

*Proof.*
- For an up-move r at V, L_{s_r V} = s_r(L_V ∩ r^⊥) (Lemma 11.3). There s_r x = x − (x·r/7)r lies in L_V, since
  r ∈ L_V. So L only shrinks.
- A 7-neighbour step at V₁ is along an isotropic v ∈ L_{V₁}/7 of one of the 13 types. Then v ∈ L_{V₀}/7, so v is
  also a step at V₀, and v₀ = 0 by Theorem 15.3. ∎

D5(c) checks 30 two-line moves and 20 pair moves: each raises the 7-rank to 17, and C_{V₀} lies in the new code.

**Proposition 19.3** (proved; checked, D5(d)). For every d ∈ Z⁴⁹, V₀ᵀ(0; d; −d) = 7(0; d; −d).
- So v = (0; d; −d) lies in L_{V₀}/7, and it is isotropic when |d|² ≡ 0 (mod 7). Its residue pattern is twice
  that of d.
- For d of pattern (3, 1, 0) or (7, 0, 0) this is a move of norm 14, a *pair move*.
- For d of pattern (1, 1, 1) or (2, 3, 0) it is a step of type (2, 2, 2) or (4, 6, 0) that is not a reflection, a
  *pair step*.
- Pair steps keep row 0 and the hub mod 10, and raise the 7-rank to 17. Unlike moves, they do not shrink L: their
  codes do not contain C_{V₀}, and neither do those of the circle steps. So Corollary 19.2 does not apply after
  them.

*Proof.* Column 0 of V₀ is (0; **1**; **1**), and the two blocks of V₀ differ by (4I + A) − (A − 3I) = 7I. The rest
is checked in D5(d). ∎

**Proposition 19.4** (computed exactly, D4(d), D5(f)). The 7-neighbour steps at V₀ that are not reflections are
exactly these:
- the pair steps, of types (2, 2, 2) and (4, 6, 0);
- the circle steps: v = (0; r₁; r₂), where s = r₁ + r₂ is a nonzero multiple of a circle word, two circle points
  y are split as r₁(y) = r₂(y) = 4s_y, and each other circle point lies in one block. Their type is (4, 6, 0).

All of them keep row 0.

*Proof.*
- By Theorem 15.3, v₀ = 0. The step is not a reflection, so its type is one of the five new ones, and |S| ≤ 10. By
  Proposition 11.1(a), Q̄s ≡ 0.
- If s = 0, then v = (0; d; −d). Its pattern has even entries, so its type is (2, 2, 2) or (4, 6, 0).
- If s ≠ 0, then s has weight at most 10. By D4(d) and D5(f), s is a multiple of a circle word: weight 8, values
  ±μ.
- Each circle point that is not split gives one entry in the class of μ. The five new types have at most 6 entries
  in one class, so at least two circle points are split. Since |S| ≤ 10, exactly two are, v has no other entries,
  and the type is (4, 6, 0).
- So the 4 entries at the split points lie in one other class. At a split point y, r₁(y) and r₂(y) are then equal
  up to sign, and r₁(y) = −r₂(y) would give s_y = 0. So r₁(y) = r₂(y) = 4s_y, and the pattern is (6, 0, 4), a rotation
  of (4, 6, 0). ∎

*The search D5(f).* As in D4(d), we may assume that 0 and 1 lie in the support.
- The search goes through all C(47, 7) = 62 891 499 sets of seven more points. For each, exact elimination mod 7
  finds every tenth point that completes a solution, or shows that the set already carries one.
- It finds exactly what the lines and circles produce, and no solution of weight 10:
  - 1845 dependent sets: 41 lines through neither 0 nor 1, 14 · 41 for the lines through just one, 861 for the line
    through both, 82 circles through just one, and 7 · 41 for the circles through both;
  - 196 800 completions, each a line or circle with one point left out.
- A planted vector of weight 10 through 0 and 1 is found.
- With the symmetries, the code {s : Q̄s ∈ ⟨**1**⟩} has 336 words of weight 7, 1764 of weight 8, and none of weight 9
  or 10.

## 20. Steps of index 49

**Short answer.**
- At the start, L_{V₀}/7 does contain isotropic vectors with v₀ ≠ 0. But their Kneser neighbours are not Z⁹⁹ (for
  example Z⁹¹ ⊕ E₈), so they do not lead to integer simplices.
- A walk could pass through such a lattice and come back. Two steps compose to a step of index 49, and Lemma 20.1
  describes all of these.
- In the family built from a line vector and a pair vector, no step of index 49 returns to Z⁹⁹ (Proposition 20.2).

For example, take a line ℓ of square direction and u = (2; r₁; r₂) with r₁ + r₂ = **1**_ℓ, one point of ℓ split as
(4, 4) and the other six in one block each.
- Q̄**1**_ℓ ≡ −**1** = 3 · 2 · **1** (proof of Proposition 11.2), so u ∈ L_{V₀}/7. And u is isotropic, with pattern
  (6, 1, 2) on 9 coordinates.
- The theta count of Theorem 14.2 gives 1 pair of norm-1 vectors instead of 9. The unimodular lattices of rank 9 are
  Z⁹ and Z ⊕ E₈, so N_u ≅ Z⁹¹ ⊕ E₈. It contains V₀Z⁹⁹, but it is not Z⁹⁹.

**Lemma 20.1** (proved; checked, D5(e)). Let U ⊆ F₇ⁿ be a totally isotropic plane whose support is all n
coordinates, and L_U = {x ∈ Zⁿ : x·u ≡ 0 (mod 7) for all u ∈ U}.
- The unimodular lattices containing L_U are Zⁿ, the 8 neighbours N_y along the lines y of U, and 7 lattices
  N_{U,c} (c ∈ F₇) that meet Zⁿ exactly in L_U.
- Each w ∈ Zⁿ with |w|² = 49 and w mod 7 ∈ U ∖ 0 gives a norm-1 vector w/7 of exactly one N_{U,c}. So
  N_{U,c} ≅ Zⁿ exactly when 2n of these w lie in it. A residue of w against lifts of U that are isotropic mod 49
  tells which.

*Proof.*
- L_U^# = Zⁿ + Ũ/7 for a lift Ũ of U, and L_U^#/L_U ≅ F₇⁴ carries the non-degenerate form x·y mod Z. A unimodular
  lattice containing L_U is a totally isotropic plane there.
- Zⁿ/L_U is one, so the form is hyperbolic. Its 16 isotropic planes form two rulings of 8. Planes of one ruling
  meet only in 0, and planes of different rulings meet in a line.
- The other 7 planes in the ruling of Zⁿ/L_U meet it in 0: these are the N_{U,c}. The planes of the other ruling
  meet it in a line y: these are the N_y.
- w/7 is a nonzero isotropic vector outside Zⁿ/L_U, and each isotropic point lies on exactly one plane of each
  ruling. So w/7 lies in exactly one N_{U,c} (and in N_y for y = F₇w).
- N_{U,c} contains no e_i, because it meets Zⁿ in L_U. A unimodular lattice is Z^m ⊕ (no norm-1 vectors), so
  N_{U,c} ≅ Zⁿ exactly when it has n pairs ±w/7. ∎

Two steps in a row give a lattice that meets Z⁹⁹ with index at most 49. When the intersection is L_U for a plane U,
the composite step is one of the N_{U,c}. D5(e) checks the residue rule against the 7 explicit lattices for four
planes, two of them uneven (pair counts 2 and 10).

**Proposition 20.2** (computed exactly, D5(e)). Consider the planes U = ⟨u, u′⟩ in L_{V₀}/7 with:
- u = (±2; r₁; r₂), where r₁ + r₂ = **1**_ℓ for a line ℓ;
- u′ = (0; d; −d);
- all nonzero entries on the 7 points of ℓ and at most two more points, with any differences r₁ − r₂ and any d.

Of these, 2 492 857 are totally isotropic, and 7035 pass a first count of available pairs. None has a lattice
N_{U,c} ≅ Zⁿ; the best reaches 0.58 of the pairs it needs. So no step of index 49 in this family changes row 0.

These planes are where a pair step followed by a step along a line vector would land. Larger supports, and steps
of index 49 with cyclic quotient Z/49, are not covered.

## 21. The second step

**Short answer.**
- After a pair step or a circle step, every 7-neighbour step still keeps row 0 (Theorem 21.3). With Corollary 19.2,
  no walk of two 7-neighbour steps from the start changes row 0.
- The reason is a pull-back criterion (Lemma 21.1) and a sparse shape of the step tables (Lemma 21.2): each new
  row adds to the block sum of one point only. So a second step with v₀ ≠ 0 would have block sums of weight at most
  9, which must be a line word, and a count of residue classes then rules out every step type.
- The second steps themselves are new: many use the new rows, so they are not steps at the start (D6(d)). The
  proof does not need to list them.

*Setting.* Let g be a 7-neighbour step at V₀ along v, with v₀ = 0, support S and table W (Lemma 14.1). Write the
columns of W as w_k ≡ λ_k v_S (mod 7) with λ_k ∈ {−3, …, 3}, and put Y = (W − v_Sλᵀ)/7, an integer matrix. Let
V₁ = gV₀ and u* = V₀ᵀv/7. Call g an *up-step* if v̄ ∉ C_{V₀}. Pair steps and circle steps are up-steps: every word
of C_{V₀} is (c₀; y; y) (proof of Proposition 19.1), and their two blocks differ.

**Lemma 21.1** (pull-back; proved; checked, D6(a)). Let g be an up-step at V₀. For x ∈ Z⁹⁹ let z agree with x off S,
with z_S = Yx_S. Then V₁ᵀx = V₀ᵀz + (λ·x_S)u*, and x ∈ L_{V₁} exactly when λ·x_S ≡ 0 and Q̄σ ≡ 3x₀·**1** (mod 7),
where σ is the vector of block sums of z.

*Proof.*
- The rows of V₁ off S are those of V₀. Row S_k of V₁ is w_kᵀV₀,S/7 = λ_k u* + Σ_a Y_ak V₀[S_a], since
  vᵀV₀ = v_SᵀV₀,S. Summing x_i times the rows gives the identity.
- Suppose V₁ᵀx ≡ 0 and λ·x_S ≡ c ≢ 0. Then u* ≡ V₀ᵀy for y = −z/c, so V₀ᵀ(v − 7y) ≡ 0 (mod 49).
  - Since V₀ᵀV₀ = 49(I + J), this gives v − 7y = V₀(I − J/100)m = V₀m − (Σm/10)t for an integer vector m. Here
    (Σm/10)t is integral and t = (49; 5·**1**), so Σm/10 is an integer.
  - Also t = V₀**1**/10 lies in C_{V₀} mod 7. So v̄ ∈ C_{V₀}, which is excluded.
- So λ·x_S ≡ 0, and then V₁ᵀx ≡ V₀ᵀz. By Proposition 11.1(a), z ∈ L_{V₀} exactly when Q̄σ ≡ 3z₀·**1**, and
  z₀ = x₀. ∎

On points, σ_p is the sum of the coordinates of x at p outside S, plus Σ_k Yp_kp x_(S_k). Here Yp is the matrix of
block sums of Y: Yp_kp sums Y_ak over the coordinates S_a at the point p.

**Lemma 21.2** (homes; proved; checked, D6(b)). Let g be a pair step or a circle step, and P its set of points (3, 5
or 8). There is u ∈ F₇^P such that every row of Yp − λuᵀ is ±e_(h(k)) for one point h(k) ∈ P, the *home* of the
new row k. So when λ·x_S ≡ 0, the new coordinate x_(S_k) enters σ only at its home, with coefficient ±1.

*Proof.*
- **Pair steps**, v = (0; d; −d) on points D, with u = 0.
  - At p ∈ D a column w has entries w₁ ≡ λd_p ≡ −w₂. Put a_p = w₁ − w₂ ≢ 0 and b_p = w₁ + w₂ = 7β_p. Then
    Σ_p (a_p² + 49β_p²) = 2|w|² = 98, and a_p ≡ b_p (mod 2).
  - Every a_p is nonzero, so 49Σβ_p² ≤ 95. If every β_p were 0, every a_p would be even, and 98 is not a multiple
    of 4. So exactly one β_p is ±1.
  - The block sums of v vanish on D, so Yp_kp = β_p.
- **Circle steps.** The 6 single points carry s_y = ±1 in one block, the 2 split points carry 4s_y in both. A column
  w ≡ λv_S with |w|² = 49 has entries ≡ λs_y at the single points and ≡ 4λs_y at the 4 split coordinates.
  - λ = ±1: absolute values 1 or 6 at single points, 4 or 3 at split coordinates. With a entries 6 and b entries
    3, the norm is 70 + 35a − 7b = 49, so a = 0 and b = 3. This gives 4 columns, one for each split coordinate
    that carries the 4.
  - λ = ±2: absolute values 2 or 5, and 1 or 6. The norm is 28 + 21a + 35b, so a = 1, b = 0: 6 columns, one for
    each single point that carries the 5.
  - λ = ±3: the single entries alone have norm at least 54.
  - Now compute Yp_ky = (block sum of w_k at y − λ_k · block sum of v at y)/7, with the lift 4s_y at the split
    coordinates. A λ = ±2 column is ±1 at its own single point, 0 at the other single points, and −λ_k s_p at both
    split points. A λ = ±1 column is 0 at the single points, −λ_k s_p at the split point that carries its 4, and
    −2λ_k s_q at the other split point q.
  - Take u = −s at the split points and 0 at the single points. Then the rows of Yp − λuᵀ are ±e at the own single
    point (λ = ±2) and ±e at the split point that does not carry the 4 (λ = ±1). Another lift of v_S changes Yp by
    a term λuᵀ. ∎

The choice λ_k ∈ {−3, …, 3} matters. Changing λ_k by 7 adds −σ(v) to row k of Yp, and for a circle step this
breaks the shape (D6(b) checks this).

**Theorem 21.3** (proved; checked, D6(c)–(e)). Let V₁ be reached from V₀ by a pair step or a circle step. Then every
7-neighbour step at V₁ keeps row 0. With Corollary 19.2 and Proposition 19.4: no walk of two 7-neighbour steps from
V₀ changes row 0.

*Proof.*
- V₁ is sealed (Proposition 15.1). Let x be a step at V₁ with x₀ ≠ 0. By Proposition 15.2 it is not a reflection
  and not of type (2, 2, 2). So it has type (1, 4, 2), (1, 3, 4), (3, 3, 3) or (4, 6, 0), and |supp x| ≤ 10.
- By Lemma 21.1, λ·x_S ≡ 0 and Q̄σ ≡ 3x₀·**1** ≢ 0.
- Every coordinate of x other than x₀ has a home: a coordinate outside S its own point, a new coordinate its home
  h(k). By Lemma 21.2, σ_p is a signed sum of the coordinates at home p. So wt(σ) ≤ |supp x| − 1 ≤ 9.
- By D4(d) (Theorem 15.3), σ = μ**1**_ℓ for a line ℓ. Since Q̄**1**_ℓ ≡ −χ(d)·**1**, x₀ = 2χ(d)μ, which lies in
  the class of 2μ.
- *The class count.* Each of the 7 points of ℓ is the home of a nonzero coordinate. If it is the home of only one,
  that coordinate is ±μ. So with e = |supp x| − 8 ≤ 2, at least 7 − e ≥ 5 coordinates lie in the class of μ.
- Count the coordinates in the classes of μ, 2μ and 3μ. This triple is a rotation of the type of x, so a rotation
  of one of the four types. Among these rotations only (6, 0, 4) has first entry at least 5, and it has no entry in
  the class of 2μ. But x₀ is one. ∎

*The checks.*
- D6(c) does not use the class count. For every pair step (all sequences d) and the circle steps of two circles,
  one of each radius class with all 28 split pairs, it takes every set J of points of the step that ℓ could meet
  and every μ. It lists all x with σ = μ**1**_ℓ and |supp x| ≤ 10. None has the pattern of a step type. Every
  pattern found has at least 15 − |supp x| entries in the class of μ, as the class count says. Without x₀ the same
  lists do contain step types: x₀ is what the count catches.
- D6(d) runs the same enumeration with the real geometry and all 56 line words and 294 circle words. It checks
  every vector built against V₁ᵀx ≡ 0 exactly. The circle words give steps at V₁ with x₀ = 0. Many use the new rows,
  so they are not steps at V₀, and each one checked leads to an integral simplex with row 0 kept.
- D6(e) checks the circle steps by a search that does not use Lemma 21.2. Off the circle, σ must satisfy 8 linear
  checks. The search lists every such σ of weight at most 7, and the cheapest way to complete it on the circle by old
  coordinates and new rows. Only line words survive, and none gives a step type.

## 22. What it means for the descent

- **Every first step keeps the frozen row, and the list is complete.** Integral reflections are covered by
  Proposition 10.3. The 7-neighbour steps are the moves, the pair steps and the circle steps (Proposition 19.4),
  and all keep row 0.
- **So does every second step.** After a move this is Corollary 19.2, after a pair step or a circle step Theorem
  21.3.
- **The frozen row is a statement mod 5.** It says w₅ = 1, a graph needs w₅ = 99, and the first step that raises
  w₅ must touch the frozen row (Lemma 18.2).
- **What carries the proof.** Three facts: the homes of Lemma 21.2, that the only short words with κ ≠ 0 are lines,
  and that x₀ falls in the class of 2μ. A third step would need homes for the composite of two steps. The second
  steps that use new rows (D6(d)) are where to look.
- **Open.** A step that changes row 0 after two or more steps, or after a walk that leaves Z⁹⁹ for a while. §20
  settles one family of the latter.

## 23. What is new in Part 5

- Lemmas 18.1 and 18.2: the frozen row is the condition t ≡ ±e_j (mod 5), and a step keeps it or destroys it.
- Proposition 19.1 and Corollary 19.2: every move at the start is an up-move, and after it no step changes row 0.
- Propositions 19.3 and 19.4: pair steps, and the complete list of non-reflection steps at the start. The code
  {s : Q̄s ∈ ⟨**1**⟩} of length 49 has no words of weight 9 or 10.
- Lemma 20.1 and Proposition 20.2: steps of index 49, and the line family.
- Lemmas 21.1 and 21.2 and Theorem 21.3: the pull-back criterion for up-steps, the homes of the new rows, and no
  second step changes row 0.
- Standard ingredients: Kneser neighbours, the two rulings of a hyperbolic quadric, and the least sum of squares.

# Part 6. Walks of any length

Parts 4 and 5 followed one and two steps from the start. This part follows walks of any length.
- Every 7-neighbour step changes the 7-rank by exactly one, so a walk has a direction, up or down (§24).
- Along every walk that only goes up, the start keeps a structure that forbids changing row 0 (§25).
- The same holds along every walk of pair steps, in both directions (§26).
- Experiments find the structure on every mixed walk tried (§27).

## 24. Up and down

**Short answer.**
- Every 7-neighbour step raises or lowers the 7-rank by exactly one: up when v̄ ∉ C_V, down when v̄ ∈ C_V
  (Lemma 24.1). The reverse of an up-step is a down-step.
- An up-step shrinks the kernel of V mod 7. So along a walk that only goes up, the 7-rank counts the steps and the
  start stays "below" (Corollary 24.2).
- The code col(Q̄) has minimum weight exactly 25 (Lemma 24.3). Hence near the start, every down-step comes from the
  kernel at the start (Proposition 24.4).

*Setting.* Write L = Z⁹⁹ for the frame of V, Λ = VZ⁹⁹ and M = Λ/7.
- Indices below are 7-parts (work over Z localized at 7). There M is unimodular, since its Gram matrix I + J has
  determinant 100.
- Λ ⊆ L gives 7M ⊆ L, and taking duals 7L ⊆ M. So L_V = {x ∈ L : x·Λ ⊆ 7Z} = L ∩ M, and 7^r = [L : L ∩ M], where
  r = r(V) = dim C_V is the 7-rank.
- A step along v has a new frame L′ with L ∩ L′ = {x ∈ L : x·v ≡ 0 (mod 7)}. In the frame of L′ the same lattice is
  {x : λ·x_S ≡ 0}, with λ from the table (§21); the step back from V′ to V is the step along λ.

**Lemma 24.1** (proved; checked, D7(a)). Let V′ = gV for a 7-neighbour step along v.
- If v̄ ∉ C_V, then r(V′) = r(V) + 1, and λ̄ ∈ C_{V′}.
- If v̄ ∈ C_V, then r(V′) = r(V) − 1, and λ̄ ∉ C_{V′}.

*Proof.*
- Put K = L ∩ L′ and N = L + L′. Since L and L′ are unimodular, K is the dual of N. So N/K = L/K ⊕ L′/K is a
  nondegenerate plane over F₇, whose only isotropic lines are L/K and L′/K.
- Count [K : K ∩ M] through L: [L : K][K : K ∩ M] = [L : L ∩ M][L ∩ M : K ∩ M]. So it is 7^(r−1+ε), with ε = 0 if
  L ∩ M ⊆ L′ and ε = 1 if not. Through L′ it is 7^(r′−1+ε′), with ε′ defined the same way. So r′ = r + ε − ε′.
- L ∩ M ⊆ L′ means v·x ≡ 0 for all x ∈ L_V, that is, v̄ ∈ (C_V^⊥)^⊥ = C_V. Likewise L′ ∩ M ⊆ L means λ̄ ∈ C_{V′}.
- The lattice (M ∩ N) + K is integral, since M is integral and N pairs integrally with its dual K. So the image of
  M ∩ N in N/K is isotropic: it is 0, L/K or L′/K.
  - It is not 0. Otherwise M ∩ N ⊆ K, and taking duals N ⊆ K + M. Then [N : N ∩ M] = [N + M : M] = [K + M : M] =
    [K : K ∩ M], while N ∩ M = K ∩ M and N ≠ K.
  - If it is L/K, then L ∩ M = N ∩ M ⊄ K, so ε = 1; and L′ ∩ M ⊆ N ∩ M ⊆ L, so ε′ = 0. If it is L′/K, the other way
    round.
- So ε + ε′ = 1. If v̄ ∉ C_V, then ε = 1 and ε′ = 0: r′ = r + 1 and λ̄ ∈ C_{V′}. If v̄ ∈ C_V, then ε = 0 and
  ε′ = 1: r′ = r − 1 and λ̄ ∉ C_{V′}. ∎

**Corollary 24.2** (proved; checked, D7(a)). For an up-step, ker V̄′ ⊆ ker V̄ (kernels of y ↦ Vy mod 7). So along a
walk of up-steps V₀ → V₁ → ⋯ → V_k:
- r(V_k) = 16 + k;
- ker V̄_k ⊆ ker V̄₀: *the start lies below* V_k;
- B_k = V_k·ker V̄₀ (mod 7) is a k-dimensional subspace of C_{V_k}.

*Proof.* V′y ≡ 0 means that x = Vy ∈ Λ lies in 7L′, that is, x/7 ∈ L′ ∩ M. For an up-step L′ ∩ M ⊆ L (ε′ = 0
above), so Vy ≡ 0. Then dim B_k = 83 − (83 − k) = k. ∎

Down-steps do the opposite and enlarge the kernel. D7(a) checks both, and that the step along λ returns to V.

**Lemma 24.3** (proved; checked exactly, D7(b) and D7(b′)). The code col(Q̄) ⊆ F₇⁴⁹, of dimension 16, has minimum
weight 25.

*Proof.*
- Write z̄ = z⁷ for z ∈ F₄₉. Column p of Q is z ↦ χ(z − p) = N(z − p)³ = (z − p)³(z̄ − p̄)³. So col(Q̄) lies in the
  space B₃ of F₇-valued functions Σ_{a,b≤3} c_ab z^a z̄^b. Since c_ba = c̄_ab, B₃ has dimension 16, so col(Q̄) = B₃.
- *At most 25.* For distinct r₁, r₂, r₃ ∈ F₇^×, the function Π_i (N(z) − r_i) lies in B₃ and vanishes exactly on
  three disjoint circles, 24 points.
- *At least 25.* The pairs (z, z̄) are the F₇-points of P¹ × P¹ with the twisted Frobenius φ(x, y) = (y⁷, x⁷): the
  elliptic quadric, whose 50 rational points are P¹(F₄₉). A nonzero f ∈ B₃ cuts out a curve C of bidegree (d, d),
  d ≤ 3, defined over F₇, and the zeros of f are rational points of C. We show #C(F₇) ≤ 24.
  - Suppose C is absolutely irreducible. Its arithmetic genus is (d − 1)².
    - If d = 3 and C is smooth, C has genus 4 and at most 24 rational points: N₇(4) = 24 (A. Rigato, *The maximum
      number of rational points for a genus 4 curve over F₇ is 24*, arXiv:1005.4660).
    - If C is singular, its normalization has genus g ≤ 3, so at most 8 + 5g rational points (Serre's bound), and C
      has at most 4 − g singular points. In all, at most 24.
    - For d ≤ 2, at most 13.
  - Otherwise, use that φ swaps the two rulings.
    - A component that φ fixes has bidegree (a, a).
    - The rational points on a component D that φ moves lie in D ∩ φ(D): at most a² + b² of them, for D of bidegree
      (a, b).
    - Going through the ways to write (d, d) as a sum, the largest count is three rational conics, 3·8 = 24 points.
      Every other case gives at most 21.
- So a nonzero word has at most 24 zeros. ∎

*The checks.*
- D7(b) checks col(Q̄) = B₃ and the word of weight 25. As a control, four concentric circles give a function of
  weight 17, which is not in col(Q̄).
- D7(b′) confirms the minimum distance by an exact enumeration that does not use the curves (Brouwer–Zimmermann).
  - It finds three disjoint information sets of 16 coordinates each. It lists every word with at most 7 nonzero
    coordinates on one of them, and every word with 8 on the first: 5 409 045 696 words up to scalars.
  - A word of weight at most 24 has at most 7 nonzero coordinates on one of the sets, or exactly 8 on each of them.
    So it is on the list, and the list has none.
  - With the four-circle function added to the code, the same enumeration finds a word of weight 17.

**Proposition 24.4** (proved; checked, D7(f)). Let V be reached from V₀ by a walk of steps with v₀ = 0, and let U be
the union of their supports. If |U| ≤ 35, then every word of C_V of weight at most 14 vanishes off U and lies in
V·ker V̄₀. In particular every down-step at V does, so listing the words of C_V on U lists all down-steps at V.

*Proof.*
- The rows of V off U are those of V₀, and 0 ∉ U. So for y ∈ F₇⁹⁹, Vy and V₀y agree off U.
- Suppose V₀y ≢ 0. Then it is a nonzero word (c₀; s; s) of C_{V₀} with s ∈ col(Q̄) (Proposition 19.1; P =
  col(Q̄) since Q̄² ≡ −J, and s = 0 forces c₀ = 0).
- By Lemma 24.3, it has at least 50 nonzero entries among the 98 block coordinates. So at least 50 − |U| ≥ 15 of
  them lie outside U, and wt(Vy) ≥ 15. ∎

## 25. Home structures

**Short answer.**
- Theorem 21.3 rested on one structure at V₁: every coordinate has a *home*, a point of F₄₉, with two coordinates
  per point, and L_{V₁} satisfies the condition of Proposition 11.1(a) on the home sums. Call this (H).
- (H) survives every up-step. The new homes come from Lemma 21.2, which is local (Lemma 25.2).
- So along every walk that only goes up, no 7-neighbour step at any simplex of the walk changes row 0 (Theorem
  25.3).

**Definition.**
- A *home structure* on V is a two-to-one map h from the coordinates 1, …, 98 to F₄₉, with signs ε_i = ±1. Its
  home sums are σ_h(x)_p = Σ_{h(i)=p} ε_i x_i.
- It satisfies *(H)* if Q̄σ_h(x) ≡ 3x₀·**1** (mod 7) for every x ∈ L_V.
- With f_p = Σ_{h(i)=p} ε_i e_i in the frame of V, (H) says that the 49 vectors g_q = Σ_p χ(q − p) f_p − 3e₀ lie in
  Λ + 7L, because g_q·x = (Qσ_h(x))_q − 3x₀ and L_V/7 = C_V^⊥.
- At the start, the homes h(i) = i − 1 (block 1) and h(i) = i − 50 (block 2), with ε = 1, satisfy (H)
  (Proposition 11.1(a)).

**Lemma 25.1** (proved, with the exhaustive list D7(c)). Let V carry a home structure with (H), and let v be a
7-neighbour step at V with v₀ = 0.
- (a) v is not a reflection of type (3, 1, 0) or (7, 0, 0). The other six reflection types have norm 14.
- (b) If v is not a reflection, it is one of these:
  - a *pair step in home terms*: σ_h(v) = 0, the two coordinates at each point carry entries ε-signed (a, −a), and
    the type is (2, 2, 2) or (4, 6, 0);
  - a *circle step in home terms*: σ_h(v) = μs for a circle word s, six circle points carry one entry ε_iμs_y, two
    carry 4ε_iμs_y on both coordinates, and the type is (4, 6, 0).

*Proof.*
- By (H), Q̄σ_h(v) ≡ 0. A point carries two coordinates, so wt σ_h(v) ≤ |supp v|. A block sum ≡ 0 comes from
  entries (a, −a), since |a + b| ≤ 6.
- Up to weight 10, the only nonzero s with Q̄s ≡ 0 are the multiples of circle words, of weight 8 (Theorem 15.3 and
  Proposition 19.4).
- (a) Types (3, 1, 0) and (7, 0, 0) have support 4 and 7, so σ_h(v) = 0, and the entries would pair off as
  (a, −a). Neither three entries ±1 with one ±2, nor seven entries ±1, can.
- (b) Here |supp v| ≤ 10. D7(c) lists every placement of at most 10 entries on points, two coordinates per point,
  whose block sums are all zero, or nonzero at exactly 8 points with values ±μ.
  - Zero sums give only (2, 2, 2), (4, 6, 0) and the reflection (6, 2, 0).
  - A circle gives only (4, 6, 0): two split points, each carrying 4μs_y on both coordinates, one entry μs_y at each
    other circle point, and nothing else. ∎

**Lemma 25.2** (proved; checked, D7(d)). Let V carry (H), and let v be an up-step at V of a kind in Lemma 25.1: a
norm-14 reflection, a pair step or a circle step in home terms.
- Take the representative of F₇v of norm 14 (reflections) or with μ = 1 (circle steps), and its table W, λ, Y (§21).
- Let Yh be the matrix of signed home sums of the rows of Y: Yh_kp = Σ_{a : h(S_a)=p} ε_{S_a} Y_ak.

Then:
- there is u ∈ F₇⁴⁹ such that every row k of Yh − λuᵀ is ±e_p (mod 7) for a single point p; put h′(S_k) = p with
  that sign, and h′ = h off S;
- h′ is again two-to-one, and (H) holds at V′ = gV with h′.

*Proof.*
- **Reflections of norm 14.** W = 7I − vvᵀ up to the order and signs of its columns, λ = −v, and Y is a signed
  permutation matrix. Take u = 0: each new row takes over the home of an old one.
- **Pair steps and circle steps.** The proof of Lemma 21.2 uses only the entries of v at each point. Replacing e_i by
  ε_ie_i turns them into the start's situation, so the same u works (u = 0 for pair steps).
- **Two coordinates per point.** For pair steps, by Lemma 26.2 below. For circle steps, the six new rows with λ = ±2
  have their homes at their own single points, whose other coordinates keep theirs. The four with λ = ±1 have their
  homes at the split point that does not carry their 4, two at each.
- **(H).** Let x′ ∈ L_{V′}, and let z agree with x′ off S, with z_S = Yx′_S.
  - Since v is an up-step, L′ ∩ M ⊆ L (Lemma 24.1, ε′ = 0). In the frame of L′, L ∩ L′ is {x′ : λ·x′_S ≡ 0}, so
    λ·x′_S ≡ 0.
  - The identity V′ᵀx′ = Vᵀz + (λ·x′_S)u* in the proof of Lemma 21.1 holds at any simplex. So Vᵀz ≡ 0, and
    z ∈ L_V.
  - Summing at each point, σ_h(z) ≡ σ_{h′}(x′) + (λ·x′_S)u ≡ σ_{h′}(x′).
  - Since z₀ = x′₀, (H) at V gives Q̄σ_{h′}(x′) ≡ 3x′₀·**1**. ∎

**Theorem 25.3** (proved; checked, D7(d)). Let V₀ → V₁ → ⋯ → V_n be a walk of up-steps.
- Every V_k carries a home structure with (H), obtained by Lemma 25.2 step by step.
- Every 7-neighbour step at every V_k, up or down, has v₀ = 0. So row 0 never changes along the walk, nor at the
  step after it.

*Proof.* Induction on k; at V₀ this is Proposition 11.1(a) and Theorem 15.3. Suppose V_k carries (H) and is sealed
(Proposition 15.1).
- Let x be a step at V_k with x₀ ≠ 0. By Proposition 15.2, x is not a reflection and not of type (2, 2, 2), so
  |supp x| ≤ 10.
  - By (H), Q̄σ_h(x) ≡ 3x₀·**1** ≢ 0, and wt σ_h(x) ≤ 9. So σ_h(x) = μ**1**_ℓ for a line ℓ (Theorem 15.3), and x₀
    lies in the class of 2μ.
  - The class count in the proof of Theorem 21.3 uses only that every other coordinate has a home, two per point.
    At least 5 coordinates lie in the class of μ, and with x₀ in the class of 2μ no rotation of the four types fits.
- So the step to V_{k+1} has v₀ = 0, and V_{k+1} is sealed (Proposition 15.1). By Lemmas 25.1 and 25.2, it carries
  (H). ∎

## 26. Pair walks

**Short answer.**
- At the start, the vectors γ_q = Σ_p χ(q − p) f_p − 10e₀ lie in Λ itself (Lemma 26.1). (H) is the statement
  γ_q + 7e₀ ∈ Λ + 7L.
- A pair step, up or down, moves neither e₀ nor any home sum f_p as a vector of the ambient space (Lemma 26.2). Λ
  never moves either. So (H) holds after every walk of pair steps, in any order of up and down (Theorem 26.3).
- Circle steps and two-line moves do move the f_p. After them, Theorem 26.3 says nothing about down-steps. Theorem
  25.3 still covers every walk that goes up.

**Lemma 26.1** (proved; checked, D7(e)). With the start homes, γ_q = V₀(e₀ − e_{1+q} − e_{50+q}). So γ_q ∈ Λ, and the
Gram matrix of the γ_q is 98(I + J).

*Proof.*
- Column 0 of V₀ is (0; **1**; **1**). Columns 1 + q and 50 + q are (5; (4I + A)e_q; (A − 3I)e_q) and
  (5; (A − 3I)e_q; (4I + A)e_q).
- So the combination is (−10; **1** − (2A + I)e_q; the same). Since 2A + I = J − Q, this is (−10; Qe_q; Qe_q) = γ_q.
- The Gram matrix is 49·nᵀ(I + J)n′ for the coefficient vectors n, n′. ∎

**Lemma 26.2** (proved; checked, D7(e)). Let v be a pair step in home terms at a simplex V with a home structure,
going up or down, with the new homes of Lemma 25.2. This includes the reflections of type (6, 2, 0) and (14, 0, 0)
with σ_h(v) = 0. Then:
- e₀ and every f_p are the same vectors of the ambient space before and after;
- every point is again the home of exactly two coordinates.

*Proof.*
- Nothing changes off S, and 0 ∉ S. So e₀, and f_p for every point p off the step, stay as they are. The new frame
  vectors are e′_k = Σ_a W_ak e_(S_a)/7.
- Let p be a point of the step. Then f_p·e′_k is the ε-signed block sum of the column w_k at p, divided by 7. Since
  w_k = λ_k v_S + 7Y_{·k}, it equals λ_kσ_h(v)_p/7 + Yh_kp = Yh_kp. That is ±1 at the home of row k and 0
  elsewhere (u = 0).
- Both coordinates at p lie in S, so f_p lies in the span of the e_a with a ∈ S, which is also the span of the
  e′_k. So f_p = Σ_{h′(S_k)=p} ε′_{S_k}e′_k = f′_p, and |f′_p|² = |f_p|² = 2. ∎

The proof of Lemma 21.2 for pair steps does not use that the step goes up, so the new homes are defined for
down-steps too.

**Theorem 26.3** (proved; checked, D7(e)). Take any walk from V₀ of pair steps in home terms, up or down in any order.
Then every simplex of the walk carries (H) with the transported homes, and every 7-neighbour step at every simplex of
the walk has v₀ = 0.

*Proof.*
- By Lemma 26.2, e₀ and the f_p, and so the γ_q, are the same ambient vectors at every simplex of the walk, and e₀
  is a frame vector at each.
- By Lemma 26.1, γ_q ∈ Λ. So g_q = γ_q + 7e₀ ∈ Λ + 7L, which is (H).
- The rest is the first bullet of the proof of Theorem 25.3. ∎

## 27. Experiments (observed)

- **Up-walks** (D7(d)). Eight random up-walks of up to 20 steps, 138 steps in all. A walk stops when the random
  search finds no further up-step.
  - The steps: 77 pair steps, 40 pair moves and reflections (6, 2, 0) in pair position, 17 circle steps and 4
    two-line moves. The walks reach 7-ranks 31 to 36.
  - (H) holds at every simplex with the carried homes, as Theorem 25.3 says.
  - The controls fail: after a circle step the old homes violate (H), and so does swapping the homes of two new
    rows after a pair step.
- **Pair walks** (D7(e)). Six random walks of 25 pair steps, up and down: 129 up-steps and 21 down-steps (11 from
  the complete list near the start, 10 from short words of all of C_V). e₀ and all 49 home sums f_p stay the same
  vectors of the ambient space, and (H) holds throughout, as Lemma 26.2 and Theorem 26.3 say.
- **Down-steps near the start** (D7(f)). 42 simplices of up-walks that touch at most 35 coordinates.
  - At each, the words of C_V on the touched coordinates are exactly B = V·ker V̄₀, of dimension r − 16
    (Proposition 24.4).
  - The complete lists there have 108 down-steps. Each lies in B and keeps (H), and from each, down-steps lead back
    to V₀ itself.
- **Mixed walks** (D7(f), and `descent_long.py walk` with seeds 21 to 24). These walks use every kind of step.
  - Down-steps come from short words of all of C_V found by information-set decoding (forced once r ≥ 28), not
    only from B. Two-line moves are found exhaustively for random pairs of lines, up or down. The other up-steps
    are random.
  - D7(f) runs one walk of 150 steps: 79 up-steps (18 of them two-line moves) and 71 down-steps.
  - The four long walks have 1000 steps: 519 up and 481 down. The up-steps are 319 pair steps, 97 reflections
    (6, 2, 0) in pair position, 32 circle steps and 71 two-line moves. Three of the down-steps are two-line moves.
  - Most down-steps are not covered by Theorems 25.3 and 26.3: such a down-step is not a pair step, or it starts at
    a simplex where some γ_q lies outside Λ. That holds for all 71 down-steps of the D7(f) walk, and for 452 of the
    481 in the long walks.
  - (H) and the start below (ker V̄ ⊆ ker V̄₀) held at every simplex of every walk, 1150 in all.

**Conjecture 27.1.** Every simplex in the 7-step component of V₀ has the start below it (ker V̄ ⊆ ker V̄₀) and carries
a home structure with (H). By the first bullet of the proof of Theorem 25.3, no 7-neighbour step anywhere in that
component would then change row 0.

## 28. What it means for the descent

- **A walk has a direction.** The 7-rank goes up or down by one at every step. Along a walk that only goes up, it
  counts the steps and the start stays below.
- **The frozen row survives every up-walk and every pair walk** (Theorems 25.3 and 26.3). For a step to change row
  0, the walk must first take a down-step the theorems do not cover. Such a step is not a pair step, or it is taken
  where some γ_q has left Λ, as happens after a circle step or a two-line move.
- **Near the start, even those down-steps are tame.** Every down-step comes from the kernel at the start
  (Proposition 24.4). Every one tried keeps (H) and leads back to V₀.
- **If Conjecture 27.1 holds,** row 0 is frozen on the whole 7-step component of the start, and so is w₅ = 1
  (Lemma 18.2). A descent to a 99-graph would then have to leave that component: through steps of index 49 into
  other lattices (§20), or from another start.
- **What a proof needs.** (H) after a down-step that is not a pair step. The obstacle can be seen in the γ_q.
  - After one circle step, 8 of the 49 vectors γ_q (with the new homes) are no longer in Λ. After one two-line
    move, 12 or 14 are not (D7(e)).
  - They stay in Λ + 7L, which is (H). But Λ + 7L depends on the frame, and a down-step changes it.

## 29. What is new in Part 6

- Lemma 24.1 and Corollary 24.2: every step moves the 7-rank by exactly one, and up-steps nest the kernels. The proof
  is a short argument in the plane N/K.
- Lemma 24.3: mod 7, the column code of the core Q of the Paley conference matrix of order 50 has minimum weight 25.
  The proof uses curves of bidegree (3, 3) on the elliptic quadric, and an exact enumeration checks it. We have not
  seen this value stated elsewhere, but we did not search the coding literature for it.
- Proposition 24.4: near the start, every down-step comes from the kernel at the start.
- Lemmas 25.1 and 25.2 and Theorem 25.3: home structures, and no walk that goes up ever changes row 0.
- Lemmas 26.1 and 26.2 and Theorem 26.3: the vectors γ_q lie in Λ, and pair walks keep (H) in both directions.
- Standard ingredients: Kneser neighbours, duals of unimodular lattices, Serre's bound, and Rigato's N₇(4) = 24.

# Part 7. The shadow of the start

Part 6 left one gap: (H) after a down-step that is not a pair step. This part finds a stronger invariant that
up-steps keep, and reduces the gap to two linear conditions on each down-step.
- (H) says that C_V contains the *home code* G_h, a copy of the start's code written onto the homes (§30).
- While the start lies below V, the map V̄y ↦ V̄₀y sends C_V onto the start's code. Property (S) says that it sends
  each home vector to the start's. Up-steps keep (S), and then C_V = B ⊕ G_h (§31).
- A down-step keeps the start below exactly when its word lies in B. It keeps (H) exactly when it keeps (S), exactly
  when 49 numbers φ_q vanish. For a reflection, the φ_q are the values of one functional on G_h (§32).
- Experiments find (S) at every simplex of every walk, also on walks aimed at breaking it (§33).

## 30. The home code

**Short answer.** (H) says that the 49 vectors ḡ_q = g_q mod 7 lie in C_V. They span a code G_h of dimension 16: the
code col(Q̄), written onto the homes (Lemma 30.1). At the start G_{h₀} = C_{V₀}.

*Setting.* Keep the notation of §24 and §25. For a home structure h on V, the *home code* G_h ⊆ F₇⁹⁹ is the span of
the ḡ_q, in the frame of V.

**Lemma 30.1** (proved; checked, D8(a)).
- (H) holds exactly when G_h ⊆ C_V.
- G_h = {(−3Σa; ε_i(Q̄a)_{h(i)}) : a ∈ F₇⁴⁹}. In words: a word s = Q̄a of col(Q̄) is written on the 98 coordinates,
  s_p on both coordinates at p with the signs ε_i, and coordinate 0 carries −3Σa, which s determines. So G_h has
  dimension 16, for every home structure.
- At the start, G_{h₀} = C_{V₀}.

*Proof.*
- The first bullet is the definition of (H) in §25: g_q·x ≡ 0 for every x ∈ L_V says ḡ_q ∈ (C_V^⊥)^⊥ = C_V.
- Since −1 is a square in F₄₉, Q is symmetric, and Σ_q a_q g_q = Σ_p (Qa)_p f_p − 3(Σa)e₀. Coordinate i ≥ 1 of the
  first sum is ε_i(Qa)_{h(i)}.
- From Q̄² ≡ −J, **1** = Q̄(−Q̄e_q) lies in col(Q̄), so ker Q̄ ⊆ **1**^⊥. Every point is a home, so the map from a to
  its word has kernel ker Q̄, and dim G_h = rank Q̄ = 16 (Lemma 24.3).
- At the start (H) holds and r(V₀) = 16, so G_{h₀} = C_{V₀}. ∎

So (H) is a statement about one fixed code: the start's code, doubled onto the homes. Its nonzero words have weight
at least 50, by Lemma 24.3. D8(a) compares the inclusion with the syndrome test of (H) used in D7, at 321 simplices.
Swapping the homes of two coordinates at different points breaks both tests at each of them.

## 31. The shadow

**Short answer.**
- While the start lies below V, the *shadow* θ(V̄y) = V̄₀y is a well-defined map from C_V onto C_{V₀}. Its kernel is
  B = V̄·ker V̄₀.
- A down-step keeps the start below exactly when its word lies in B (Lemma 31.1).
- Property (S): θ sends each ḡ_q to the start's ḡ_q. Then (H) holds, θ maps G_h isomorphically onto C_{V₀}, and
  C_V = B ⊕ G_h (Proposition 31.2).
- Every step carries g_q to g′_q up to a multiple of the reverse word λ (Lemma 31.3). Hence up-steps keep (S)
  (Theorem 31.4).

*Setting.*
- The coefficient vectors y ∈ F₇⁹⁹ refer to the basis of Λ, which is the same at every simplex. Let the start lie
  below V: ker V̄ ⊆ ker V̄₀ (Corollary 24.2).
- Then θ: C_V → C_{V₀}, V̄y ↦ V̄₀y, is well defined and onto. Its kernel B = V̄·ker V̄₀ has dimension r − 16.
- Put n_q = e₀ − e_{1+q} − e_{50+q}. At the start ḡ_q = V̄₀n_q (Lemma 26.1).

**Definition.** V with homes h has property *(S)* if ḡ_q − V̄n_q ∈ B for every q ∈ F₄₉.
- Equivalently, for each q some y_q with y_q − n_q ∈ ker V̄₀ has V̄y_q = ḡ_q.
- While the start lies below V, (S) says that ḡ_q ∈ C_V and that θ(ḡ_q) is the start's ḡ_q.
- At the start, (S) holds with y_q = n_q.

**Lemma 31.1** (proved; checked, D8(d)(a)). Let v be a down-step at V, and let R be a simplex below V
(ker V̄ ⊆ ker V̄_R). Then:
- ker V̄′ = V̄⁻¹(F₇v̄);
- so R lies below V′ exactly when v̄ ∈ V̄·ker V̄_R. In particular, the start stays below exactly when v̄ ∈ B.

*Proof.*
- Since v̄ ∈ C_V, the proof of Lemma 24.1 has ε = 0 and ε′ = 1. So L ∩ M ⊆ L′, which gives ker V̄ ⊆ ker V̄′, and some
  x ∈ L′ ∩ M lies outside L.
- The vector v/7 pairs integrally with K = {x ∈ L : x·v ≡ 0}, so it lies in K* = N, but not in L. So N = L + Zv/7
  and 7N = 7L + Zv.
- Write x = Vy/7. Then Vy ∈ 7L′, so V̄′y = 0. And Vy ∈ 7N, so V̄y = cv̄, with c ≠ 0 since x ∉ L.
- dim ker V̄′ = dim ker V̄ + 1 (Lemma 24.1). So ker V̄′ = ker V̄ + F₇y = V̄⁻¹(F₇v̄).
- Since ker V̄ ⊆ ker V̄_R, the space V̄⁻¹(F₇v̄) lies in ker V̄_R exactly when some y with V̄y = v̄ does, that is,
  when v̄ ∈ V̄·ker V̄_R. ∎

Up-steps keep every R below (Corollary 24.2). D8(d)(a) checks the rule at every down-step of the mixed walks, with R
the start and with later simplices of the same walk, where both answers occur.

**Proposition 31.2** (proved; checked, D8(c)).
- If V has (S), then (H) holds.
- If moreover the start lies below V, then θ maps G_h isomorphically onto C_{V₀}, by (c; ε_is_{h(i)}) ↦ (c; s; s),
  and C_V = B ⊕ G_h.

*Proof.*
- ḡ_q = V̄n_q + b with b ∈ B ⊆ C_V.
- θ(ḡ_q) = V̄₀n_q is the start's ḡ_q, so θ maps G_h onto G_{h₀} = C_{V₀} (Lemma 30.1). Both have dimension 16, so θ
  is injective on G_h, that is, G_h ∩ B = 0. And dim B + dim G_h = (r − 16) + 16 = r. ∎

**Lemma 31.3** (transport; proved; checked, D8(b)). Let V carry homes h with (H), and let v be a step at V, up or
down, with v₀ = 0.
- Let h′ be new homes given by the rule of Lemma 25.2: some u ∈ F₇⁴⁹ makes every row of Yh − λuᵀ equal to ±e_p.
- Form ḡ′_q with h′ in the frame of V′.

Then for every q and every y with V̄y = ḡ_q, ḡ′_q − V̄′y = φ_qλ̄ for some φ_q ∈ F₇.

*Proof.*
- Let z ∈ K, with coordinates z in L and z′ in L′. From the table, z = z′ off S, and z_S = Yz′_S + c·v_S with
  c = (λ·z′_S)/7 ∈ Z.
- Summing at each point with the rule for h′ gives σ_h(z) ≡ σ_{h′}(z′) + (λ·z′_S)u + cσ_h(v) ≡ σ_{h′}(z′) + cσ_h(v)
  (mod 7).
- Since v ∈ L_V and v₀ = 0, (H) gives Q̄σ_h(v) ≡ 0. With z₀ = z′₀, this gives
  (g_q − g′_q)·z = (Qσ_h(z))_q − (Qσ_{h′}(z′))_q ≡ 0 (mod 7).
- So g_q − g′_q ∈ 7K* = 7N. Also Vy − g_q ∈ 7L ⊆ 7N.
- The vector λ̃ with coordinates λ in L′ has λ̃/7 ∈ K* = N, and λ̃/7 ∉ L′. So 7N = 7L′ + Zλ̃.
- Hence Vy − g′_q ∈ 7L′ + Zλ̃. In the frame of V′ this says V̄′y − ḡ′_q ∈ F₇λ̄. ∎

The rule gives homes for down-steps too. For a reflection, u = 0 and Y is a signed permutation. For pair steps and
circle steps, the proofs of Lemmas 21.2 and 25.2 use only the entries of v at each point. By Lemma 25.1, every step
with v₀ = 0 at a simplex with (H) is of one of these kinds. D8(d)(s) confirms it on every down-step word that the
walks found.

**Theorem 31.4** (proved; checked, D8(c)). Let V have the start below and (S), and let v be an up-step at V with
v₀ = 0 and the new homes of Lemma 25.2.
- V′ has the start below and (S), and C_{V′} = B′ ⊕ G_{h′}.
- So every simplex of a walk of up-steps from V₀ has the start below and (S).

*Proof.*
- The start stays below by Corollary 24.2.
- The step along λ goes down from V′ to V (Lemma 24.1), and the start lies below V. So λ̄ ∈ B′, by Lemma 31.1 at V′.
- Take y_q from (S) at V. By Lemma 31.3, ḡ′_q − V̄′n_q = V̄′(y_q − n_q) + φ_qλ̄, and both terms lie in B′.
- The splitting is Proposition 31.2. ∎

This reproves (H) along up-walks (Theorem 25.3) through (S). The new homes still come from Lemma 25.2.

## 32. Down-steps

**Short answer.**
- After a down-step from a simplex with (H), (H) holds exactly when the 49 multiples φ_q of Lemma 31.3 vanish. Then
  (S) carries over as well (Proposition 32.1).
- For a reflection, φ_q = −π_v(ḡ_q) for a functional π_v on C_V with π_v(v̄) = 1, and the new code is ker π_v. So
  the reflection keeps (H) exactly when π_v vanishes on G_h (Proposition 32.2).
- So Conjecture 27.1 follows if every down-step word lies in B and has all φ_q = 0 (Corollary 32.3).

**Proposition 32.1** (proved; checked, D8(d)(b)). Let V carry (H) with homes h, and let v be a down-step at V with
v₀ = 0 and the new homes h′ of the rule.
- The φ_q of Lemma 31.3 do not depend on the choice of y.
- (H) holds at V′ exactly when φ_q = 0 for every q.
- If V has the start below and (S), and v̄ ∈ B, then the start lies below V′, and (S) holds at V′ exactly when every
  φ_q = 0.

*Proof.*
- Two choices of y differ by an element of ker V̄ ⊆ ker V̄′ (Lemma 31.1), so V̄′y does not depend on the choice.
- If (H) holds at V′, then ḡ′_q and V̄′y lie in C_{V′}, and so does φ_qλ̄. Since λ̄ ∉ C_{V′} (Lemma 24.1), φ_q = 0.
  Conversely, φ_q = 0 gives ḡ′_q = V̄′y ∈ C_{V′}.
- The start stays below by Lemma 31.1. Take y = y_q from (S) at V. If every φ_q = 0, then
  ḡ′_q − V̄′n_q = V̄′(y_q − n_q) ∈ B′. And (S) implies (H). ∎

**Proposition 32.2** (proved; checked, D8(d)(c)). Let v be a reflection of norm 14 at V with v₀ = 0, and
ρ_v = Vᵀv/7 ∈ Z⁹⁹. Up to the order and signs of the rows in S, V′ = V − vρ_vᵀ, and each new row takes over the home
of the old row it comes from.
- (a) φ_q = −ρ_v·y (mod 7) for every q and every y with V̄y = ḡ_q, whether the step goes up or down.
- (b) If v is a down-step, then ρ̄_v is orthogonal to ker V̄, so π_v(V̄y) = ρ̄_v·y is a well-defined functional on
  C_V. It has π_v(v̄) = 1, and C_{V′} = ker π_v. So (H) holds at V′ exactly when π_v(G_h) = 0.

*Proof.*
- In the table, W = (7I − vvᵀ)P for a signed permutation P, so λ = −Pᵀv, Y = P and u = 0. The new frame vectors are
  the reflections of the old ones, permuted and re-signed by P. So V′ = Pᵀ(V − vρ_vᵀ), with P extended by the
  identity off S, and ḡ′_q = Pᵀḡ_q.
- (a) ḡ′_q − V̄′y = Pᵀ(ḡ_q − V̄y + (ρ_v·y)v̄) = (ρ_v·y)Pᵀv̄ = −(ρ_v·y)λ̄.
- (b) For k ∈ ker V̄ ⊆ ker V̄′, 0 = V̄′k = −(ρ_v·k)Pᵀv̄, so ρ_v·k ≡ 0.
  - Let V̄y_v = v̄. By Lemma 31.1, y_v ∈ ker V̄′, so 0 = Pᵀ(v̄ − π_v(v̄)v̄) and π_v(v̄) = 1.
  - Then C_{V′} = Pᵀ{c − π_v(c)v̄ : c ∈ C_V} = Pᵀ ker π_v.
  - (H) at V′ says that G_{h′} = PᵀG_h lies in C_{V′}, that is, π_v(G_h) = 0. ∎

*The dual picture* (proved). Pair C_V with T_V = row(V̄) = (ker V̄)^⊥ by ⟨V̄y, t⟩ = t·y. The pairing is perfect.
- While the start lies below V, T_{V₀} = row(V̄₀) is a 16-dimensional subspace of T_V, and B is its annihilator.
- For a down-step reflection, ρ̄_v ∈ T_V and ⟨v̄, ρ̄_v⟩ = 1. The start stays below exactly when ⟨v̄, T_{V₀}⟩ = 0, and
  (H) holds after the step exactly when ⟨G_h, ρ̄_v⟩ = 0.
- Under (S), C_V = B ⊕ G_h and T_V = G_h^⊥ ⊕ T_{V₀}, and the pairing is block diagonal. Call the two 16-dimensional
  spaces G_h ⊆ C_V and T_{V₀} ⊆ T_V, paired perfectly with each other, the *skeleton*: they carry the start's code.
- A down-step reflection keeps the start below and (S) exactly when (v̄, ρ̄_v) lies in B × G_h^⊥, the block away
  from the skeleton.

**Corollary 32.3** (proved). Suppose that at every simplex reachable from V₀ by 7-neighbour steps that has the start
below and (S), every down-step v has v̄ ∈ B and φ_q = 0 for all q. Then every simplex reachable from V₀ has the start
below and (S), and Conjecture 27.1 holds.

*Proof.* Induction along a walk from V₀. Suppose the walk so far has only steps with v₀ = 0, so that V is sealed
(Proposition 15.1), and that V has the start below and (S), so (H) holds. Then every step at V has v₀ = 0 (first
bullet of the proof of Theorem 25.3) and is of a kind in Lemma 25.1, so the rule gives the new homes, up or down.
Up-steps keep the start below and (S) by Theorem 31.4, and down-steps by Lemma 31.1 and Proposition 32.1. ∎

Conversely, if every reachable simplex has the start below and (S), then every down-step between them satisfies both
conditions, by the same two results. So the hypothesis of Corollary 32.3 is equivalent to its conclusion.

## 33. Experiments (observed)

- **D8, mixed walks** (`descent_shadow.py`). Four walks of 80 steps of every kind, 177 up and 143 down, chosen as in
  D7(f).
  - Lemma 30.1: both tests of (H) agree at all 321 simplices; swapping two homes breaks both at each.
  - Lemma 31.3 holds at all 320 steps, for all 49 q. Swapping the homes of two new rows breaks it at every step. At
    up-steps the φ_q depend on the choice of y_q; for the y_q of (S), some φ_q ≠ 0 at 138 of the 177.
  - Lemma 31.1 holds at all 143 down-steps, and in 22 more tests with later simplices as references, where both
    answers occur.
  - Proposition 32.1: (H) after a down-step exactly when every φ_q = 0, at all 143.
  - Proposition 32.2 at all 145 reflection steps: φ_q = −ρ_v·y_q. At the 68 down-steps among them ρ̄_v ⊥ ker V̄
    and π_v(v̄) = 1.
  - No selection: the down-step searches found 1174 words that give a step to Z⁹⁹. All have v₀ = 0 and the shape of
    Lemma 25.2, so the walks take every down-step they find.
  - (S) and the start below at all 320 simplices. At 41 of them even ḡ_q = V̄n_q for every q.
- **D8, up-walks.** Six up-walks, 94 up-steps. After each, the start lies below, (S) holds, C_V = B ⊕ G_h with
  dimensions r − 16 and 16, and λ̄ ∈ B′.
- **Long walks** (`descent_shadow.py walk`, seeds 6 to 8, 200 steps each). 315 up-steps and 285 down-steps. (H),
  (S), the start below and C_V = B ⊕ G_h hold at all 600 simplices.
  - The down-step searches found 2863 words that give a step. All have v₀ = 0 and the shape of Lemma 25.2.
  - Each line of the log gives the kind of step, the weight of σ_h(v), the 7-rank, the four properties, and the
    number of q with ḡ_q ≠ V̄n_q.
  - That number is above 15 at 405 of the 600 simplices, and reaches 44. So the homes move far from the start's, and
    (S) still holds.
- **Aimed walks** (`descent_shadow.py break`, seeds 1 to 3, up to 120 steps). They try to create a light word outside
  B, which a failing down-step needs.
  - Take a word of weight 25 of col(Q̄) (Lemma 24.3). Its support is three circles with a common centre, and the
    centre.
  - Steps concentrate on the support: circle steps on circles that meet it in at least 6 points (often the three
    circles themselves), two-line moves through the centre, and pair steps on its points. Down-steps come from short
    words of all of C_V.
  - At each simplex, information-set decoding looks for the lightest word of C_V outside B, up to weight 30.
  - The walks ran 15, 19 and 23 steps: 45 up and 12 down. Each stopped at 7-rank 27, when the random search found no
    further step of its kinds. Seed 3 touched both coordinates of all 25 points of the support.
  - (H), (S) and the start below held at all 57 simplices, and the search found no word outside B of weight at most
    30.
  - This is weak evidence on its own. A random code of length 99 and dimension 27 over F₇ has about 7·10⁻¹³ nonzero
    words of weight at most 30, and minimum distance about 42 (Gilbert–Varshamov). The light words of C_V all lie in
    B, which the walk itself builds.

**Conjecture 33.1.** Every simplex reachable from V₀ by 7-neighbour steps has the start below and (S). Equivalently
(Corollary 32.3), every down-step word there lies in B and has all φ_q = 0; for a reflection, v̄ ⊥ T_{V₀} and
ρ̄_v ⊥ G_h. It implies Conjecture 27.1.

## 34. What it means for the descent

- **(H) is the shadow of the start.** At every simplex of every walk tried, C_V is the sum of B, the part the walk
  built, and G_h, a copy of the start's code that the shadow sends back to C_{V₀} word for word.
- **Up-steps cannot break it** (Theorem 31.4), because the reverse word of an up-step always lies in B.
- **What a down-step would need to break it.** One of two linear conditions fails: its word lies outside B, or (for a
  reflection) π_v does not vanish on G_h. No walk met either.
- **Why this is plausible** (a heuristic).
  - A word of C_V outside B is b + g with g ≠ 0 in G_h, and g has weight at least 50. A down-step needs a word of
    weight at most 14, so b would have to cancel g on at least 36 coordinates.
  - Near the start, Proposition 24.4 proves that this cannot happen. Far from it, the walks find no word outside B
    up to weight 30, while B has many light words.
- **If Conjecture 33.1 holds,** row 0 is frozen on the whole 7-step component of the start (Conjecture 27.1), and so
  is w₅ = 1. A descent to a 99-graph would then have to leave that component.
- **What a proof needs.** A reason why light words of C_V lie in B. For reflections, also why π_v kills G_h.

## 35. What is new in Part 7

- Lemma 30.1: (H) as the inclusion of the home code, a 16-dimensional copy of col(Q̄) on the homes.
- Lemma 31.1: the kernel after a down-step, and when a simplex below stays below.
- Proposition 31.2 and Theorem 31.4: the shadow property (S), the splitting C_V = B ⊕ G_h, and that up-steps keep
  (S).
- Lemma 31.3: how the home vectors move under any step.
- Propositions 32.1 and 32.2 and Corollary 32.3: a down-step keeps (H) exactly when 49 multiples vanish; for a
  reflection they are the values of one functional on G_h; and Conjecture 27.1 reduces to two linear conditions per
  down-step.
- Standard ingredients: Kneser neighbours, duals of unimodular lattices, and linear algebra over F₇.

# Part 8. Distance from the start

Part 7 reduced the open case to two linear conditions on each down-step. This part gives the first condition a
geometric meaning.
- Two frames are at distance d when [L : L ∩ L_R] = 7^d. A step moves the frame by one, and d is at least the change
  of the 7-rank (§36).
- The start stays below along a walk exactly when the frame stays as close to the start as its 7-rank allows,
  d = r − 16. Up-steps move one step away from the start. A down-step keeps the start below exactly when it moves
  one step closer (§37).
- Then 7L₀ ⊆ L, B is the image of 7L₀, and (S) is a congruence between the homes and the start's homes on L ∩ L₀.
  In the start's frame, the walk builds a totally isotropic code I, and a down-step keeps the start below exactly
  when its word lies in I (§37).
- Experiments find the identity d = r − 16 at every simplex of every walk tried (§38).

## 36. The distance between two frames

**Short answer.** For simplices with frames L and L_R, the index [L : L ∩ L_R] = 7^d defines a distance d(V, R). It
is at least r(V) − r(R), and equality holds exactly when L_R = (L_R ∩ M) + (L_R ∩ L) (Lemma 36.1).

*Setting.* Keep the notation of §24 and §31.
- Indices are 7-parts. Λ is the same at every simplex, and M = Λ/7 is unimodular at 7, so M* = M there.
- All simplices are reached from V₀ by 7-neighbour steps. So their frames contain Λ and agree away from 7.
- For simplices V and R with frames L and L_R, put d(V, R) = log₇[L : L ∩ L_R].
- V̄y = 0 says that the vector x = Vy/7 of M lies in L. So R lies below V (ker V̄ ⊆ ker V̄_R) exactly when
  L ∩ M ⊆ L_R.

**Lemma 36.1** (proved; checked, D9(a)).
- (a) d is symmetric, and d(V, R) = 0 only when L = L_R. It satisfies the triangle inequality, and a 7-neighbour step
  has d = 1. So d(V, R) is at most the length of any walk from R to V.
- (b) d(V, R) ≥ r(V) − r(R).
- (c) Equality holds in (b) exactly when L_R = (L_R ∩ M) + (L_R ∩ L), or equivalently M ∩ (L + L_R) ⊆ L_R. Then R lies
  below V, and 7L_R ⊆ L ⊆ L_R/7.

*Proof.*
- (a) Both frames are unimodular, so [L : L ∩ L_R] = [L_R : L ∩ L_R].
  - For the triangle inequality through a third frame L_T, [L : L ∩ L_R] ≤ [L : L ∩ L_T ∩ L_R], which is
    [L : L ∩ L_T][L ∩ L_T : L ∩ L_T ∩ L_R].
  - The last index is [(L ∩ L_T) + L_R : L_R] ≤ [L_T + L_R : L_R] = [L_T : L_T ∩ L_R].
  - A step has [L : L ∩ L′] = 7 (§24).
- (b) Likewise 7^r(V) = [L : L ∩ M] ≤ [L : L ∩ L_R ∩ M] = [L : L ∩ L_R][L ∩ L_R : L ∩ L_R ∩ M]. The last index is
  [(L ∩ L_R) + (L_R ∩ M) : L_R ∩ M] ≤ [L_R : L_R ∩ M] = 7^r(R).
- (c) Equality holds exactly when L ∩ M ⊆ L_R and (L ∩ L_R) + (L_R ∩ M) = L_R.
  - By the modular law, the second condition says L_R ⊆ (L ∩ L_R) + M. Taking duals, it says M ∩ (L + L_R) ⊆ L_R.
  - That lattice contains L ∩ M. So the second condition implies the first, which says that R lies below V.
  - Finally 7L_R ⊆ 7M + L = L, since 7M = Λ ⊆ L. Taking duals gives L ⊆ L_R/7. ∎

So the 7-rank changes by at most one per unit of distance. D9(a) checks the lemma on pairs of simplices of mixed
walks, where equality holds for some pairs and fails for others.

## 37. The distance from the start

**Short answer.**
- The start stays below along a walk exactly when d(V, V₀) = r − 16 all along (Theorem 37.1). Up-steps then move one
  step away from the start. A down-step keeps the start below exactly when it moves one step closer, and exactly when
  its vector is orthogonal mod 7 to L ∩ L₀.
- Then 7L₀ ⊆ L, and B is the image of 7L₀ in L/7L. So (S) becomes a congruence on L ∩ L₀, and a down-step keeps (S)
  exactly when one new vector of L′ ∩ L₀ satisfies it (Corollary 37.2).
- A walk that keeps the start below and comes back to 7-rank 16 comes back to the start (Corollary 37.3).
- In the start's frame, the image I of 7L is a totally isotropic code that the walk builds from its step words. A
  down-step keeps the start below exactly when its word, read in the start's frame, lies in I (Proposition 37.4).

Write (★) for the equality d(V, V₀) = r(V) − 16. By Lemma 36.1(c) it says L₀ = (L₀ ∩ M) + (L₀ ∩ L).

**Theorem 37.1** (proved; checked, D9(a), (b)). Let V₀ → V₁ → ⋯ → V_n be a walk of 7-neighbour steps.
- The start lies below every V_k exactly when every V_k has (★).
- Along such a walk, every up-step increases d(V_k, V₀) by one. A down-step v at V_k keeps the start below exactly
  when it decreases d(V_k, V₀) by one, and exactly when v·z ≡ 0 (mod 7) for every z ∈ L ∩ L₀, where L is the frame
  of V_k.
- The same holds for walks from any simplex R, with R and r(R) in place of V₀ and 16.

*Proof.*
- (★) implies that the start lies below, by Lemma 36.1(c).
- For the converse, induct on k; V₀ has (★). Let V_k have (★), and let the start lie below V_{k+1}. Write L and L′
  for the two frames and r for the 7-rank of V_k.
- *Up-step.* By Lemma 36.1(a), d(V_{k+1}, V₀) ≤ d(V_k, V₀) + 1 = (r + 1) − 16. Lemma 36.1(b) gives the reverse
  inequality.
- *Down-step.*
  - By Lemma 31.1, v̄ ∈ B: v̄ = V̄y for some y with V̄₀y = 0. Then Vy and V₀y are the coordinates of one vector of
    Λ, and it lies in 7L₀. So v ∈ 7L₀ + 7L, and v·z ∈ 7Z for every z ∈ L ∩ L₀.
  - That is, L ∩ L₀ ⊆ K = L ∩ L′. Hence L₀ = (L₀ ∩ M) + (L₀ ∩ L) ⊆ (L₀ ∩ M) + (L₀ ∩ L′). This is (★) at V_{k+1},
    whose distance r − 1 − 16 is one less.
- So for a down-step at a simplex with (★), the start below V_{k+1} implies L ∩ L₀ ⊆ K, which implies (★) at
  V_{k+1}, which implies the start below V_{k+1}. And (★) at V_{k+1} says that the distance drops by one.
- The start enters only through (★) at V₀, so any R can replace it, using Lemma 31.1 with R. ∎

**Corollary 37.2** (proved; checked, D9(c), (d), (e)). Let V have (★), with frame L.
- (a) 7L₀ ⊆ L ⊆ L₀/7, and L/(L ∩ L₀) ≅ F₇^(r−16).
  - In the frame of V, the vectors of L₀ are the columns of VV₀⁻¹ = S/49, where S = (100VV₀ᵀ − (V𝟏)(V₀𝟏)ᵀ)/100.
  - So 2VV₀ᵀ ≡ (V𝟏)(V₀𝟏)ᵀ (mod 7), and S/7 has 7-rank r − 16.
- (b) B is the image of 7L₀ in L/7L. Its annihilator is the image F of L ∩ L₀, of dimension 115 − r.
  - So a word c of C_V lies in B exactly when c·z ≡ 0 for every z ∈ L ∩ L₀. For a step vector v, this says
    v/7 ∈ L + L₀.
  - The start's frame can be rebuilt from V: L₀ = {x ∈ L : x̄ ⊥ B} + {Vy/7 : V̄₀y = 0}. So L₀ is the neighbour of L
    along B, in one move of index 7^(r−16).
- (c) If every step of the walk to V has v₀ = 0, then (S) holds exactly when Q̄σ_h(z) ≡ Q̄σ_{h₀}(z) (mod 7) for every
  z ∈ L ∩ L₀. Here σ_h(z) is computed in the frame of V and σ_{h₀}(z) in the start's.
- (d) Let V also carry (S), and let v be a down-step at V with v₀ = 0, v̄ ∈ B, and the new homes h′ of the rule.
  - Then L′ ∩ L₀ = (L ∩ L₀) + Zw for any w ∈ L′ ∩ L₀ outside L. After scaling, w ∈ v/7 + L.
  - V′ has (S) exactly when Q̄σ_{h′}(w) ≡ Q̄σ_{h₀}(w).

*Proof.*
- (a) Lemma 36.1(c) gives 7L₀ ⊆ L ⊆ L₀/7. So L/(L ∩ L₀) ≅ (L + L₀)/L₀ is killed by 7, and its order is 7^(r−16).
  - Since V₀ᵀV₀ = 49(I + J) and (I + J)⁻¹ = I − J/100, the change of frame VV₀⁻¹ is S/49.
  - 7L₀ ⊆ L says that S ≡ 0 (mod 7). Since 100 ≡ 2, this is the congruence.
  - (L + L₀)/L is spanned by the columns of S/49 modulo L, so its order is 7 to the 7-rank of S/7.
- (b) For y ∈ ker V̄₀, the vector Vy lies in 7L₀ (proof of Theorem 37.1). So B lies in the image of 7L₀ ⊆ L.
  - That image has dimension log₇[7L₀ + 7L : 7L] = r − 16 = dim B, so the two are equal.
  - Its annihilator is the image of {x ∈ L : x·7L₀ ⊆ 7Z} = L ∩ L₀. This lattice contains 7L by (a), so
    dim F = 99 − (r − 16).
  - A vector x ∈ L lies in L₀ when x·L₀ ⊆ Z. By (★), it suffices to test the vectors Vy/7 of L₀ ∩ M, with
    V̄₀y = 0. So L ∩ L₀ = {x ∈ L : x̄ ⊥ B}, and (★) gives the formula.
- (c) By (b), (S) says (g_q − Vn_q)·z ≡ 0 for every z ∈ L ∩ L₀.
  - Here Vn_q is the start's vector γ_q = Σ_p χ(q − p)f⁰_p − 10e₀ (Lemma 26.1), with f⁰_p the start's home vectors.
  - e₀ is a frame vector of both L and L₀, since no step moved row 0.
  - So (g_q − Vn_q)·z = (Qσ_h(z))_q − (Qσ_{h₀}(z))_q + 7z₀.
- (d) By Theorem 37.1, L ∩ L₀ ⊆ L′ and the distance drops by one. So
  [L′ ∩ L₀ : L ∩ L₀] = [L′ : L ∩ L₀]/[L′ : L′ ∩ L₀] = 7^(r−16)/7^(r−17) = 7.
  - Such a w lies in N = L + Zv/7 (Lemma 31.1) but not in L, which gives the scaling.
  - For z ∈ L ∩ L₀ ⊆ K, the proof of Lemma 31.3 gives Q̄σ_{h′}(z) ≡ Q̄σ_h(z), and (c) at V gives Q̄σ_h(z) ≡
    Q̄σ_{h₀}(z). So the condition of (c) at V′ holds on L ∩ L₀, and only w remains. ∎

**Corollary 37.3** (proved). Suppose the start lies below every simplex of a walk from V₀, and the walk ends at 7-rank
16. Then it ends at the start's frame, L = L₀, so V = V₀ up to the order and signs of the coordinates.
- If the first half of Conjecture 33.1 holds, then 16 is the least 7-rank in the component of the start, and only
  the start has it.
- Then every frame in the component also lies between 7L₀ and L₀/7.

*Proof.* d(V, V₀) = r − 16 = 0. In general d ≥ 0 gives r ≥ 16. ∎

**Proposition 37.4** (proved; checked, D9(f)). Let V have (★), with frame L. Let I ⊆ F₇⁹⁹ be the image of 7L in
L₀/7L₀, in the start's frame.
- (a) I is totally isotropic, lies in C_{V₀}^⊥, has dimension r − 16, and meets C_{V₀} only in 0. It vanishes off the
  union U of the supports of the steps of the walk, as in Proposition 24.4.
- (b) Every v ∈ L with v̄ ∈ C_V lies in L₀.
  - Its word v̄⁽⁰⁾ in the start's frame lies in C_{V₀} ⊕ I, and v̄ ∈ B exactly when v̄⁽⁰⁾ ∈ I.
  - So the shadow θ reads a word in the start's frame and projects it to C_{V₀} along I.
- (c) A step vector v at V lies in L₀.
  - An up-step adds its word to I: I′ = I ⊕ F₇v̄⁽⁰⁾.
  - A down-step that keeps the start below has v̄⁽⁰⁾ ∈ I, and I′ is a hyperplane of I.
- (d) Suppose every word of C_{V₀} ⊕ I of weight at most 14 lies in I. Then every reflection down-step at V keeps the
  start below. If this holds up to weight 28 and V carries (H), then every down-step with v₀ = 0 does, since those
  have norm 14 or 28 (Lemma 25.1).

*Proof.*
- (a) Since Λ ⊆ L, we have L = L* ⊆ Λ* = M/7, so 7L ⊆ M. Also 7L ⊆ L₀ by Corollary 37.2(a).
  - So 7L ⊆ L₀ ∩ M, whose image is C_{V₀}^⊥. And 7L·7L ⊆ 49Z, so I is totally isotropic.
  - The dimension is log₇[7L + 7L₀ : 7L₀] = d(V, V₀).
  - Suppose a word V̄₀y of C_{V₀} lies in I. Then the vector x = Vy/7 of M lies in L + L₀. By (★) in the form
    M ∩ (L + L₀) ⊆ L₀, x ∈ L₀, so V̄₀y = 0.
  - Off U, the frame vectors of L and L₀ agree. So the vectors of 7L have coordinates divisible by 7 there.
- (b) Λ + 7L ⊆ L₀. Write v = Vy + 7ℓ with ℓ ∈ L.
  - In the start's frame, its word is V̄₀y plus the image of 7ℓ, which lies in I. The sum C_{V₀} + I is direct by (a).
  - V̄₀y depends only on v̄, since ker V̄ ⊆ ker V̄₀. And v̄ ∈ B exactly when V̄₀y = 0.
- (c) 7L′ ⊆ 7N = 7L + Zv, since the proof of Lemma 31.1 gives N = L + Zv/7 for every step.
  - For a down-step, v̄ ∈ C_V, so v ∈ L₀ by (b).
  - For an up-step, I′ has dimension r − 15 by Theorem 37.1, so I′ ⊄ I. So some 7ℓ + tv ∈ 7L′ ⊆ L₀ has
    t ≢ 0 (mod 7), and v ∈ L₀.
  - In both cases I′ ⊆ I + F₇v̄⁽⁰⁾, and the dimensions give the rest. For a down-step that keeps the start below,
    v̄⁽⁰⁾ ∈ I by (b).
- (d) A vector of norm n has at most n nonzero coordinates in any frame where it is integral. ∎

So the walk carries two codes in the start's frame: the fixed code C_{V₀}, of minimum weight 50, and the code I that
its up-steps build and its down-steps take apart.
- The word of a down-step outside I would be c + i, with c ∈ C_{V₀} nonzero and i ∈ I. For a reflection, i would
  have to cancel c on at least 36 of its at least 50 nonzero coordinates.
- If |U| ≤ 35, then c has at least 15 nonzero coordinates off U. There i vanishes and the two frames agree. So the
  step vector would have weight at least 15 in the frame of V, while every step has weight at most 14.
- This is the down-step part of Proposition 24.4, along walks that keep the start below.

## 38. Experiments (observed)

- **D9** (`descent_distance.py`). Three mixed walks of 60 steps, chosen as in D8: 180 simplices, 76 of them reached by
  down-steps.
  - (a) Lemma 36.1 holds on all 5490 pairs of simplices of the same walk. Symmetry was tested on 783 of them.
    - Equality d(V, R) = r(V) − r(R) holds at 463 pairs and fails at the other 5027. At all 463, R lies below V.
    - At every pair where R lies below every simplex from R to V, equality holds, as Theorem 37.1 with reference R
      says.
    - In these walks, a reference that stopped lying below never lay below again. So "below at the end" and "below
      all along" did not separate here. A step back along λ would separate them.
  - (b) Exact lattice arithmetic, independent of the formula of Corollary 37.2(a): [L : L ∩ L₀] = 7^(r−16) and
    L₀ = (L₀ ∩ M) + (L₀ ∩ L) at all 180 simplices, and 7L₀ ⊆ L at all of them.
  - (c) The congruence 2VV₀ᵀ ≡ (V𝟏)(V₀𝟏)ᵀ and the rank r − 16 of S/7 at all 180, with the same d as (b).
  - (d) B is the image of 7L₀, and dim F = 115 − r, at all 180.
    - Of 720 words of C_V, 180 lie in B, and a word lies in B exactly when it is orthogonal to F.
    - All 76 down-step words lie in B and are orthogonal to L ∩ L₀.
  - (e) (S) agrees with the congruence on L ∩ L₀ at all 180. With two homes swapped, both fail at all 180.
  - (f) Proposition 37.4(a)–(c) at all 180 simplices and steps. I has support up to 87 coordinates.
- **Long walks** (`descent_distance.py walk`, seeds 6 to 8, 200 steps each). These are the walks of §33, with
  315 up-steps and 285 down-steps.
  - d(V, V₀) = r − 16, L₀ = (L₀ ∩ M) + (L₀ ∩ L), 7L₀ ⊆ L, the congruence, (S) = (A), and Proposition 37.4 hold at all
    600 simplices.
  - The 7-rank ranges from 17 to 28, so the frame reaches distance 12 from the start. Its distance always equals
    r − 16.
  - The support of I has at most 35 coordinates at only 57 of the 600 simplices, and reaches 86. Since I
    vanishes off U, the walks touch far more than the 35 coordinates that the argument after Proposition 37.4 needs.
    Every down-step word still lies in I.

So, in the language of this part, Conjecture 33.1 says two things about every simplex V reachable from V₀:
- *the frame does not wander:* d(V, V₀) = r(V) − 16, so every down-step moves toward the start;
- *the homes agree on the common part:* Q̄σ_h ≡ Q̄σ_{h₀} on L ∩ L₀, so each down-step needs one congruence, on its
  new vector w.

## 39. What it means for the descent

- **The frame never wanders.** On every walk tried, after hundreds of steps the frame lies exactly r − 16 steps from
  the start: the least distance the 7-rank allows. Its distance from the start is the number of up-steps minus the
  number of down-steps.
- **The first condition is geometric.** A down-step keeps the start below exactly when it moves the frame toward the
  start (Theorem 37.1). A down-step that broke Conjecture 33.1 this way would have to lower the 7-rank while moving
  sideways or away.
- **The second condition is one congruence per down-step** (Corollary 37.2(d)).
- **The walk never forgets the start.** The start's frame is rebuilt from V and B in one move (Corollary 37.2(b)). If
  the first half of Conjecture 33.1 holds, the start is the only simplex of 7-rank 16 in its component.
- **What a proof needs, in the start's frame.** The fixed code C_{V₀} has minimum weight 50 (Lemma 24.3). The code I
  is totally isotropic and built from the up-step words (Proposition 37.4). The first condition follows if C_{V₀} ⊕ I
  has no word of weight at most 14 (28 for all kinds of steps) outside I. Every walk tried is consistent with this,
  with I supported on up to 87 coordinates.

## 40. What is new in Part 8

- Lemma 36.1: a distance between frames, bounded below by the change of 7-rank, with equality exactly when
  L_R = (L_R ∩ M) + (L_R ∩ L).
- Theorem 37.1: the start stays below exactly when the frame stays at distance r − 16. Up-steps move away, and a
  down-step keeps the start below exactly when it moves closer.
- Corollaries 37.2 and 37.3 and Proposition 37.4: 7L₀ ⊆ L, B as the image of 7L₀, the start's frame rebuilt from V,
  (S) as a congruence on L ∩ L₀, one new vector per down-step, a walk that keeps the start below returns to the start
  when it returns to 7-rank 16, and the code I in the start's frame.
- Standard ingredients: duals of unimodular lattices, the modular law, and Kneser neighbours.

# Part 9. Starts without a frozen row

Parts 3 to 8 show that the start V₀ keeps its first row along every walk tried. This part looks for starts
without a frozen row, and finds the condition such a start really needs.
- **Every integral reflection keeps the hub mod 10, up to sign and order.** This holds at every simplex. A graph
  has hub ±7·𝟏. So a walk of reflections can reach a graph only from a start whose hub entries are all ≡ ±3
  (mod 10). The frozen row is one way to fail this, not the only one (§41).
- **Starts without a frozen row exist.** The construction behind V₀ has a family of variants, and two thirds of it
  has no frozen row. One of them, V₁, has hub (35; 5·𝟏; 7·𝟏), so it still has 50 entries ≡ 5 (mod 10). The same holds
  for every start with coordinates 1 + 49 + 49 and a group of order 49 acting regularly on each block (§42).
- **Symmetry is limited.** For hubs ≡ ±3 (mod 10), every symmetry fixes exactly one more vertex than coordinates. No
  group of order 99 acts regularly on the coordinates of any simplex (§43).
- **A start with every hub entry ≡ ±3 (mod 10)** is a 100 × 100 integer matrix P with PᵀP = 4900 I, P ≡ 3J (mod 10)
  and a column −7·𝟏 (§43). None was known at the time of this part; Part 10 gives one. V₁ has no 7-neighbour step of
  small support except reflections (§44).

## 41. The hub mod 10

**Short answer.** At every simplex the hub t is odd, and an integral reflection changes t by a multiple of 10, up to
a signed permutation. So the classes ±t_j (mod 10) are invariant. In terms of geometry, the circumcenter t/10 is fixed
mod Z⁹⁹ up to signed permutations.

*Setting.* V is an integer 99 × 99 matrix with VᵀV = 49(I + J). Then VVᵀ = 49I + ttᵀ with t = V𝟏/10, so t_j² is an
integer and t is integral. Its norm is |t|² = 4851, from the traces. The vertices of the simplex are 0 and the
columns v_a, and its circumcenter is c = t/10. A reflection s_r (r ∈ Z⁹⁹ primitive, N = |r|²) is *integral* at V
when s_r V is integral.

**Lemma 41.1** (proved; checked, D10(b)). Every entry of t is odd.

*Proof.* Row j of V has sum 10t_j and sum of squares 49 + t_j². These agree mod 2, so t_j² is odd. ∎

So each t_j is ≡ ±1, ±3 or 5 (mod 10). Write (n₁, n₃, n₅) for the numbers of entries in each class. Since
|t|² ≡ 1 (mod 5), n₁ − n₃ ≡ 1 (mod 5). V₀ has (1, 0, 98), and a graph has (0, 99, 0).

**Theorem 41.2** (proved; checked, D10(b)). Let s_r be an integral reflection at V. Put g = gcd(N, 2), M = N/g and
Vᵀr = Mw. Then N ∈ {1, 2, 14, 98}, and:
- N = 1, 2: s_r is a signed permutation of the rows;
- N = 14: t·r = 7m with m ∈ {0, ±10, ±20, ±30}, and t′ = t − m r;
- N = 98: r = v_a − v_b, which swaps columns a and b (t′ = t), or r = ±v_a, which re-bases the simplex at vertex a
  (t′ = t − 10v_a).

In every case t′ ≡ t (mod 10) up to a signed permutation.

*Proof.*
- s_r V = V − (2/N) r(Vᵀr)ᵀ is integral exactly when M divides Vᵀr, since r is primitive. From VVᵀ = 49I + ttᵀ and
  𝟏ᵀVᵀr = 10 t·r:
  - |w|² = (49N + (t·r)²)/M² and Σw = 10 t·r/M;
  - so N·D = 4900g², where D = 100|w|² − (Σw)² = |w|² + Σ_{a<b}(w_a − w_b)².
- D ≥ 99, since w ≠ 0: either w is constant, or at least 98 pairs a < b have w_a ≠ w_b.
- *4 ∤ N.* If M is even, then VVᵀr = 49r + (t·r)t ≡ 0 (mod 2). Since t is odd, r ≡ 𝟏 (mod 2), and N ≡ 99 is odd,
  a contradiction.
- *5 ∤ N.* If 5 | M, then 49r + (t·r)t ≡ 0 (mod 5), so r ≡ λt with λ ≢ 0, and N ≡ λ²|t|² ≡ λ² ≢ 0 (mod 5).
- So N divides 98, and N ≤ 4900g²/99. For N ∈ {7, 14, 49, 98}, 7 divides t·r; write t·r = 7m for N = 7, 14 and
  t·r = 49m for N = 49, 98. Then Σw = 10m and |w|² = N + m² resp. N/49 + m². An integer vector w with these
  values needs |w|² ≡ Σw (mod 2), |w|² ≥ |Σw|, Cauchy–Schwarz, and |w|² at least the least sum of squares of 99
  integers with sum 10m.
  - N = 7 (|w|² = 7 + m², m odd) and N = 49 (|w|² = 1 + m², m odd): no m passes.
  - N = 14 (|w|² = 14 + m², m even): exactly m ∈ {0, ±10, ±20, ±30}. Then t′ = t − (2 t·r/14) r = t − m r.
  - N = 98 (|w|² = 2 + m², m even): exactly m ∈ {0, ±10}, with w = e_a − e_b or ±(𝟏 + e_a), the only vectors with
    these values. Since (Vᵀ)⁻¹ = V(I − J/100)/49, r = 49(Vᵀ)⁻¹w is v_a − v_b or ±v_a. Finally t·v_a = 490. ∎

**Corollary 41.3** (proved). The multiset of classes ±t_j (mod 10), so the triple (n₁, n₃, n₅), is the same at the
two ends of any walk of integral reflections, signed row permutations, column permutations and re-basings. Such a
walk reaches a graph only from a start with every t_j ≡ ±3 (mod 10). Equivalently, after negating some rows, the
start's circumcenter is ≡ 0.7·𝟏 (mod Z⁹⁹).

The frozen row of Part 5 is the hub condition t ≡ ±e_j (mod 5), the class (1, 0, 98). Corollary 41.3 explains
from the hub alone why a reflection walk from V₀ cannot reach a graph, and it rules out every other start whose hub
has an entry ≡ ±1 or 5 (mod 10).

*Remarks.*
- No simplex has an integral reflection of norm 7 or 49, so every move has norm 14 (compare Theorem 2.1(a) at a
  graph and Theorem 10.1 at a frozen row).
- Theorem 41.2 is about reflections only. Every two integer simplices differ by an orthogonal U = V′V⁻¹ with
  entries in Z[1/7]:
  - U⁻¹Z⁹⁹ is a unimodular lattice that contains the vertex lattice Λ = VZ⁹⁹, of index |det V| = 7⁹⁹·10.
  - 2-adically, Λ is {x : 𝟏·x even}. Its discriminant group is cyclic of order 4, so Z⁹⁹ is its only unimodular
    overlattice there. 5-adically, Λ is {x : t·x ≡ 0}, with a cyclic discriminant group of order 25 generated by
    t/5, and again Z⁹⁹ is the only one.
  - So t′ = Ut with U orthogonal mod 5. A 7-neighbour step that is not a reflection can change the classes.

## 42. Net starts

**Short answer.**
- V₀ belongs to a family built from the eight parallel classes of AG(2, 7). Two thirds of the family has no frozen
  row (checked, D10(a), (c)).
- One member, V₁, has hub (35; 5·𝟏; 7·𝟏), excess 2982 and 7-rank 32. Its first row is (7, 4·𝟏, 3·𝟏).
- Every hub in the family is (±49; ±5; ±5) (frozen) or (±35; ±5; ±7) up to order of the blocks. Theorem 42.1 shows
  the same for every simplex with coordinates 1 + 49 + 49 and a group of order 49 acting regularly on each block. So
  such a start has at least 50 hub entries ≡ 5 (mod 10), and Corollary 41.3 rules it out.

*The construction.*
- Index the coordinates as 0, then two blocks of 49 indexed by F₇². For each of the 8 directions c, let N_c be the
  49 × 49 matrix with N_c[x, y] = 1 when y − x lies on the line through 0 in direction c. Then N_c² = 7N_c,
  N_c N_d = J for c ≠ d, and Σ_c N_c = J + 7I.
- Take an integer 3 × 3 matrix N₀′ with N₀′ᵀN₀′ = I + uuᵀ, u = (1, 7, 7), and a signed 2 × 2 permutation matrix
  σ_c for each direction, with Σ_c σ_c ≡ (n_ij)_{i,j=1,2} (mod 7). Put

  V = [[7n₀₀, n₀₁𝟏ᵀ, n₀₂𝟏ᵀ], [n₁₀𝟏, B₁₁, B₁₂], [n₂₀𝟏, B₂₁, B₂₂]],  B_ij = k_ij J + Σ_c σ_c[i, j] N_c,

  where 7k_ij = n_ij − Σ_c σ_c[i, j].
- V is an integer simplex. The 98 block coordinates split by the characters ψ of F₇².
  - A nontrivial ψ is trivial on exactly one line through 0, of direction c. There N_d acts by 7δ_cd and J by 0, so
    V acts by 7σ_c, and (7σ_c)ᵀ(7σ_c) = 49I is what 49(I + J) is there.
  - On span{e₀, 𝟏₁/7, 𝟏₂/7}, V acts by 7N₀′ and 49(I + J) by 49(I + uuᵀ).
  - So VᵀV = 49(I + J), and the congruence makes k_ij integral. The hub is t = (7w₀/10; (w₁/10)·𝟏; (w₂/10)·𝟏) with
    w = N₀′u.
- V₀ is N₀′ = [[0, 5, 5], [1, 4, 3], [1, 3, 4]], with σ_c = I on the four directions in the Paley graph A of V₀ and
  σ_c = [[0, −1], [−1, 0]] on the other four. Then w = (70, 50, 50) and t = (49; 5; 5).
- V₁ cycles the rows: N₀′ = [[1, 4, 3], [1, 3, 4], [0, 5, 5]], so w = (50, 50, 70) and t = (35; 5; 7). Its signs, for
  the directions (0, 1), (1, 0), (1, 1), …, (1, 6) in this order, are −I three times, diag(−1, 1),
  [[0, 1], [−1, 0]] three times, and [[0, 1], [1, 0]].

**Census** (checked, D10(c)).
- The 48 integer N₀′ with N₀′ᵀN₀′ = I + uuᵀ are the signed row permutations of V₀'s. So w is a signed permutation of
  (70, 50, 50), and the hub depends only on where 70 lands.
- All 48 are compatible with some choice of signs. 16 give the frozen hub (±49; ±5; ±5). 32 give (±35; ±5; ±7) or
  (±35; ±7; ±5), with no row ≡ 0 (mod 5), so no frozen row.
- With σ_c constant on the four directions of A and on the other four (blocks in span{I, J, A}), only the frozen
  hub occurs. The start of FREY_SEARCH.md lies in this subfamily.
- 144 random members, three from each block, are integer simplices with the predicted hub.

**Theorem 42.1** (proved; checked, D10(d)). Let V be a simplex with coordinates {0} ∪ B₁ ∪ B₂, |B₁| = |B₂| = 49. Let a
group G of order 49 act on the coordinates, fixing 0 and acting regularly on B₁ and on B₂, with P_g V P_gᵀ = V for
every g. Then:
- V₀₀ ∈ {0, ±7}. Row 0 and column 0 are constant on each block, and every block of V has row sums ≡ 0 (mod 7).
- The hub is constant on each block. Up to signs and the order of the blocks it is (49; 5·𝟏; 5·𝟏) or
  (35; 5·𝟏; 7·𝟏).

*Proof.*
- V and Vᵀ commute with G, so they preserve the fixed space F = span{e₀, 𝟏₁, 𝟏₂}.
  - In the basis e₀, 𝟏₁/7, 𝟏₂/7, V acts on F by X = [[a, 7b₁, 7b₂], [7d₁, s₁₁, s₁₂], [7d₂, s₂₁, s₂₂]].
  - Here a = V₀₀, the b_j and d_i are the values of row 0 and column 0 on the blocks, and the s_ij are the block row
    sums.
  - 𝟏 is u in this basis. So XᵀX = 49(I + uuᵀ), and Xu = 10(t₀, 7τ₁, 7τ₂).
- XᵀX ≡ 0 (mod 7). So a ≡ 0, and C = (s_ij) has CᵀC ≡ 0 over F₇. Since −1 is not a square mod 7, x² + y² ≡ 0 forces
  x ≡ y ≡ 0, so C ≡ 0.
- Write X = 7Y. Then YᵀY = I + uuᵀ, and Yu = 10(j, τ₁, τ₂) with t₀ = 7j. The first column (a/7, d₁, d₂) of Y has norm
  2: two entries ±1 and one 0. So a ∈ {0, ±7}.
- Yu ≡ (a/7, d₁, d₂) (mod 7), so a/7 ≡ 3j and d_i ≡ 3τ_i (mod 7).
- |t|² = 4851 gives j² + τ₁² + τ₂² = 99, with all three odd (Lemma 41.1).
  - The entry 0 of (a/7, d₁, d₂) forces its partner to be ≡ 0 (mod 7), so ±7.
  - The entries ±1 force their partners to be ≡ ±5 (mod 7), so ±5 or ±9.
  - Only 49 + 25 + 25 = 99 fits. ∎

The translations of F₇² satisfy the hypothesis for every member of the family. So does any odd group acting with
signs, after negating rows (§43).

## 43. Symmetry, and the form of a ±3 start

**Short answer.**
- A symmetry of a simplex fixes exactly 1 + tr D vertices, where D is its linear part (Lemma 43.1). For a start
  with every hub entry ≡ ±3 (mod 10), D has no signs. So every symmetry fixes one more vertex than coordinates, and no
  group acts regularly on the vertices.
- No group of order 99 acts regularly on the coordinates of any simplex (Proposition 43.2). Such a simplex would
  have hub ±7·𝟏, like a graph.
- A start with every hub entry ≡ ±3 (mod 10) is the same thing as a 100 × 100 integer matrix P with PᵀP = 4900 I,
  P ≡ 3J (mod 10) and a column −7·𝟏 (Proposition 43.3). A graph gives a symmetric P.

A *symmetry* is a map φ(x) = Dx + b, with D a signed permutation matrix and b ∈ Z⁹⁹, that permutes the 100 vertices.

**Lemma 43.1** (proved; checked, D10(f)).
- (a) φ fixes exactly 1 + tr D vertices.
- (b) If every t_j ≡ 7 (mod 10), then D has no signs, so φ fixes exactly one more vertex than coordinates. Negating
  rows brings any start with every t_j ≡ ±3 (mod 10) to this form.

*Proof.*
- (a) φ fixes the circumcenter c = t/10, so φ(p) − c = D(p − c).
  - The functions g_j(p) = (p − c)_j on the vertices sum to 0. Since the vertices form a regular simplex,
    Σ_p (p − c)(p − c)ᵀ = 49I. So the g_j are an orthogonal basis of the 99-dimensional space of functions with
    sum 0.
  - φ sends g_j to ε_j g_π(j), where D has the entry ε_j in position (j, π(j)). So φ acts on this space with trace
    tr D.
  - On all functions on the vertices, φ acts by a permutation, with trace the number of fixed vertices. The
    constants add 1.
- (b) b = φ(0) is a vertex, so b ∈ Z⁹⁹ and Dc ≡ c (mod Z⁹⁹). With c ≡ 0.7·𝟏, an entry ε_j = −1 would give
  −0.7 ≡ 0.7 (mod 1). ∎

So for a group of symmetries, the permutation character on the vertices is 1 plus the one on the coordinates. By
Burnside, the number of vertex orbits is one more than the number of coordinate orbits. A group of odd order can
always be made unsigned by negating rows, for any hub. D10(f) checks (a) for the 48 translations of F₇² at V₀ and at
V₁. Each fixes coordinate 0, and two vertices: the origin and the column of index 0.

**Proposition 43.2** (proved by an exhaustive search; checked, D10(e)). No simplex has a group of order 99 acting
regularly on its coordinates.

*Proof.*
- The groups of order 99 are Z/99 and Z/3 × Z/3 × Z/11. Both are abelian of odd order, so the action can be taken
  unsigned.
- Each g ≠ 1 has tr D_g = 0, so it fixes exactly one vertex (Lemma 43.1). By Burnside there are
  (100 + 98)/99 = 2 vertex orbits: one fixed vertex and one regular orbit.
- Re-base at the fixed vertex and label rows and columns by G. Then V_{x,y} = a(y − x) for an integer function a on
  G. VᵀV = 49(I + J) says χ₀(a) = Σa = ±70 and |χ(a)|² = 49 for every χ ≠ χ₀. So t = ±7·𝟏.
- Take Σa = 70. For χ of order 11, 7 is inert in Q(ζ₁₁), so χ(a) = ±7ζ^m. After a translation χ(a) = ±7, and
  χ(a) ≡ Σa (mod 1 − ζ₁₁) gives χ(a) = −7.
- For χ of order 3, 9, 33 or 99, 7 = ππ̄ splits in Q(ω) and each factor stays prime in Q(ζ_d). So χ(a) is a root of
  unity times π², π̄² or 7, with π = 3 + 2ω (π² = 5 + 8ω).
- The search takes these values on one character from each Galois orbit, inverts the Fourier transform, and asks
  for integer a.
  - On Z/99 it meets in the middle: 972 × 117 612 combinations.
  - On Z/3 × Z/3 × Z/11, each of the four lines of F₃² carries an orbit of order 3 and one of order 33. A test mod 11
    leaves 330 tables per line.
  - Neither group has a solution. ∎

*Controls* (D10(e)). The inverse transform reproduces 99a exactly. With the data of 7I (Σa = 7, every |χ(a)| = 7), the
same search finds 7I. It also finds 81 (Z/99) and 729 (Z/3 × Z/3 × Z/11) integer group matrices W with WᵀW = 49I,
each verified exactly.

**Proposition 43.3** (proved). For a simplex V the following are equivalent.
- (a) Every t_j ≡ ±3 (mod 10).
- (b) After negating rows and an integer translation, the 100 vertices are the rows of a 100 × 99 integer matrix R
  with RᵀR = 49(I + J) and every column sum 70. Then the circumcenter is 0.7·𝟏, and each vertex has 5|p|² = 7 Σp.
- (c) There is a 100 × 100 integer matrix P with PᵀP = 4900 I, P ≡ 3J (mod 10) and a column −7·𝟏.

Conversely, every such P gives a simplex: drop the column −7·𝟏, and with the rows q_i put p_i = (q_i − q₀)/10.

*Proof.*
- (a) ⇒ (b). Negate rows so that t ≡ 7·𝟏, and translate by s = (t − 7·𝟏)/10 ∈ Z⁹⁹. The rows of R are the p − s.
  Since Σ_p (p − c) = 0, Σ_p (p − c)(p − c)ᵀ = 49I and c − s = 0.7·𝟏, RᵀR = 49I + 49J, and the column sums are 70.
- (b) ⇒ (c). P = (10R − 7J | −7·𝟏). Its first 99 columns satisfy (10R − 7J)ᵀ(10R − 7J) = 4900(I + J) − 9800J + 4900J
  = 4900I. They are orthogonal to 𝟏, since the column sums of 10R − 7J are 700 − 700.
- (c) ⇒ (a). PPᵀ = 4900I as well. Without the column −7·𝟏, the rows satisfy |q_i|² = 4851, q_i·q_k = −49 and
  Σ q_i = 0. Since q_i ≡ 3·𝟏 (mod 10), the p_i are integral with |p_i − p_k|² = (9702 + 98)/100 = 98. The hub is
  Σ p_i/10 = −q₀ ≡ 7 (mod 10). ∎

For a graph, S′ = J − I − 2A has S′𝟏 = 70·𝟏, its circumcenter is already 0.7·𝟏, and P = 10(0 ⊕ S′) − 7J is symmetric
with P² = 4900I. Conversely, a symmetric P with a column −7·𝟏 is a symmetric V with t = 7·𝟏. When a row of P is also
−7·𝟏ᵀ (take it as vertex 0), the simplex has excess 0, so is a graph, exactly when all other entries are 3, −7 or −17.

Every entry of P is nonzero, so P is not a direct sum. A Kronecker product P₁ ⊗ P₂ would need each factor constant
mod 10. Then a factor of order m has orthogonal columns only if 10 | m, which leaves 10 × 10. There the column norms
are ≡ 2 (mod 8) with product 4900, so {10, 490}, which needs a Hadamard matrix of order 10, or {50, 98}, which no
column constant mod 10 has. So P is not a Kronecker product either.

## 44. Experiments (observed)

- **D10** (`descent_unfrozen.py`, results/descent/unfrozen.txt).
  - *Moves.* The quick moves (reflection vectors among the LLL basis of the reflection lattice and its sums and
    differences, §8) number 815 at V₀ and 145 at V₁. All have norm 14 and t·r = 0, as Theorem 41.2 allows.
  - *Step finder.* For 7-neighbour steps that are not reflections, Lee–Brickell information set decoding searches
    C_V^⊥ (mod 7) for words of weight at most 10, and each word is tested as a step (§14).
    - At V₀ (dim C_V^⊥ = 83) it finds 184 610 words, among them 35 184 steps of type (2, 2, 2) and 98 of type
      (4, 6, 0). All keep row 0 and the hub mod 10. This is the control. With p = 2 instead of p = 3 in the decoder it
      misses both types.
    - At V₁ (dim C_V^⊥ = 67) it finds 276 words, all of weight 8, and none of them is a step.
- **Walks from V₁** (`descent_unfrozen.py walk 1 40`, results/descent/unfrozen_walk.txt). This walk always takes
  the quick move of least excess, or one of the ten best with probability 0.3.
  - In 40 steps the excess falls from 2982 to 2258, and the 7-rank rises from 32 to 46.
  - The hub classes stay (0, 49, 50), as Corollary 41.3 says. Row 0 stays (7, 4·𝟏, 3·𝟏), although nothing here
    forces that.
  - The decrease slows to a few units per step after step 25. An earlier run of the same kind ended at 2242. Along
    it, the step finder saw no non-reflection step of weight at most 10.

## 45. What it means for the descent

- **The frozen row was a symptom.** The obstruction is the hub mod 10, and it holds at every simplex: an integral
  reflection moves the circumcenter t/10 only by integer vectors, up to signed permutations. A start reaches a graph
  by reflections only if every hub entry is ≡ ±3 (mod 10). V₀ fails at all 99 entries, V₁ at 50. This settles the
  question of §8: no integral reflection moves the hub from (49, 5, …, 5) toward (±7, …, ±7).
- **Where such a start cannot come from.** It cannot have the 1 + 49 + 49 net shape with a group of order 49 acting
  regularly on the blocks (Theorem 42.1), nor a group of order 99 acting regularly on the coordinates (Proposition
  43.2). Its symmetries all fix a vertex (Lemma 43.1).
- **What it is.** It is a matrix P = 70·O with O orthogonal, P ≡ 3J (mod 10) and a column −7·𝟏 (Proposition 43.3).
  A graph is the symmetric case.
- **The second route.** Steps that are not reflections can change the hub classes, since every two simplices differ
  by an orthogonal matrix over Z[1/7] (§41). At V₀ none changes row 0 (Parts 4 to 8). At V₁ the finder sees none of
  weight at most 10, and none along a 40-step walk. So the next search is for P directly, with a symmetry group
  that Lemma 43.1 and Theorem 42.1 allow, such as a cyclic group of order 11 with nine orbits of coordinates. There
  the block of row sums can be 7(I + J), which gives hub 7·𝟏 exactly. Part 10 carries this out.

## 46. What is new in Part 9

- Lemma 41.1 and Theorem 41.2: the hub is odd, and every integral reflection of every simplex has norm 1, 2, 14 or
  98 and keeps the hub mod 10 up to sign and order (Corollary 41.3). No simplex has a move of norm 7.
- The net family of §42: V₀ is one of 48 kinds of member, and 32 kinds have no frozen row, among them V₁. Theorem
  42.1: every 1 + 49 + 49 start with a regular group of order 49 has at least 50 hub entries ≡ 5 (mod 10).
- Lemma 43.1 (a symmetry fixes 1 + tr D vertices, with D unsigned in the ±3 class), Proposition 43.2 (no regular
  group of order 99) and Proposition 43.3 (the ±3 class as 100 × 100 matrices P ≡ 3J (mod 10) with PᵀP = 4900 I).
- Standard ingredients: Fourier analysis on abelian groups, the splitting of 7 in cyclotomic fields, Burnside's
  lemma, the discriminant group of D_n, and Lee–Brickell decoding.

# Part 10. A start with the hub of a graph

Part 9 showed that a walk of reflections reaches a graph only from a start with every hub entry ≡ ±3 (mod 10)
(Corollary 41.3), and §45 proposed a cyclic group of order 11 with nine orbits of coordinates. This part carries
that out.
- **A start with hub 7·𝟏 exists.** It is a symmetric 99 × 99 integer matrix V with VᵀV = 49(I + J) and
  V𝟏 = −70·𝟏, so −V has hub exactly 7·𝟏 and the hub classes are (0, 99, 0), as for a graph. It is built from one
  vector in Z⁹ and two columns over Z[ζ₁₁]. Its excess is 2596 (§49).
- **The ansatz.** A simplex with a symmetry of order 11 and nine orbits of coordinates is a pair (D, X): an integer
  9 × 9 matrix D = −E(I + J) with EEᵀ = 49I, and a 9 × 9 matrix X over Z[ζ₁₁] with X*X = 49I and X ≡ D (mod 1 − ζ).
  The hub is −E𝟏 on each orbit, so E with row sums 7 gives hub −7·𝟏 (§47).
- **Hermitian lifts.** When X is 7 times a product of commuting reflections, up to monomial factors, it can be
  taken Hermitian. Then the residues of the reflection vectors are an orthogonal basis of an eigenspace of E(I + J)
  mod 11, and the trace form bounds them, which makes the search finite (§48). One reflection is never enough
  (Proposition 48.4); two suffice for E = 7I − vvᵀ (§49).
- **Descent.** Reflections keep the hub classes (0, 99, 0), so Corollary 41.3 no longer blocks a walk. The first
  walks lower the excess to 2420 and, from another lift, to 2228, and then the quick moves of §44 run out (§50).
  The moves themselves had not run out (§53).

## 47. The cyclic ansatz

**Short answer.** A simplex with an unsigned symmetry of order 11 that fixes no coordinate is a 9 × 9 matrix over
the group ring Z[C₁₁]. The two characters of C₁₁ turn it into a pair (D, X), with D integral and X over Z[ζ₁₁], and
the hub is read off from D.

*Setting.* Let φ be a symmetry of order 11 whose linear part moves every coordinate. Since 11 is odd, negating rows
makes the linear part unsigned (§43), and then φ fixes exactly 1 + 0 = 1 vertex (Lemma 43.1). Re-base the simplex
there, which keeps the hub classes (Theorem 41.2). Then φ is a permutation matrix with nine 11-cycles on the
coordinates, and it permutes the 99 columns in nine 11-cycles.
- Index coordinates and columns by (a, x), with a ∈ {0, …, 8} and x ∈ Z/11, so that φ adds 1 to x. Then
  V[(a, x), (b, y)] depends only on a, b and y − x.
- So V = (V_ab) with V_ab = Σ_s V[(a, 0), (b, s)] gˢ in Z[C₁₁] = Z[g]/(g¹¹ − 1). Transposition is V_ab ↦ V̄_ba,
  where ḡ = g⁻¹.
- Put D = V(1), the integer matrix of block row sums, and X = V(ζ) over Z[ζ], with ζ = ζ₁₁.

**Lemma 47.1** (proved; checked, D11(c), (d)).
- (a) The map Z[C₁₁] → Z × Z[ζ], f ↦ (f(1), f(ζ)), is injective. Its image is the set of pairs (d, x) with
  d ≡ x (mod 1 − ζ), where Z[ζ]/(1 − ζ) = F₁₁.
- (b) VᵀV = 49(I + J) exactly when DᵀD = 49(I + 11J) and X*X = 49I. V is symmetric exactly when D is symmetric
  and X is Hermitian.
- (c) The hub is constant on orbits: t_(a, x) = τ_a, with D𝟏 = 10τ and |τ|² = 441.

*Proof.*
- (a) g¹¹ − 1 = (g − 1)Φ₁₁(g), and Z[g]/(g − 1, Φ₁₁(g)) = Z/Φ₁₁(1) = F₁₁. Conversely, given d and
  x = Σ_t c_t ζᵗ with Σ_t c_t ≡ d (mod 11), the element f = Σ_t c_t gᵗ + m Σ_s gˢ with m = (d − Σ_t c_t)/11 has
  f(1) = d and f(ζ) = x.
- (b) The all-ones 99 × 99 matrix is J₉ ⊗ N with N = Σ_s gˢ, and N(1) = 11, N(ζ) = 0. Apply (a) entrywise.
- (c) Row (a, x) of V sums to Σ_b V_ab(1) = (D𝟏)_a. Then 11|τ|² = |t|² = 4851. ∎

**Lemma 47.2** (proved; checked, D11(a)). Let D be an integer 9 × 9 matrix with DᵀD = 49(I + 11J) and D𝟏 = 10τ,
τ ∈ Z⁹. Then E = −D(I − J/10) = τ𝟏ᵀ − D is integral, EᵀE = EEᵀ = 49I, D = −E(I + J) and τ = −E𝟏. Conversely, every
integer E with EEᵀ = 49I gives such a D.

*Proof.* For 9 × 9 matrices, (I + J)⁻¹ = I − J/10 and (I − J/10)(I + 11J)(I − J/10) = I. So EᵀE = 49I, and E/7 is
orthogonal. Finally E𝟏 = −D𝟏/10. The converse is the same computation backwards. ∎

So the hub is −E𝟏 on each orbit. A matrix E with EEᵀ = 49I and E𝟏 = 7·𝟏 gives t = −7·𝟏. Such E exist, for example
E = 7I − vvᵀ with |v|² = 14 and v·𝟏 = 0, which is 7 times the reflection in v. The search for a start with hub
−7·𝟏 becomes: find such an E, and X with X*X = 49I and X ≡ −E(I + J) (mod 1 − ζ).

## 48. Hermitian lifts

**Short answer.** If X is Hermitian, then E(I + J) is symmetric mod 11 and splits F₁₁⁹ into its eigenspaces U₊ and
U₋ for ±7. Pairwise orthogonal vectors over Z[ζ] of norm 14 or 7 whose residues form a basis of U₊ or U₋ give X.
The trace form bounds the residues, which makes the search for them finite.

Put S = E(I + J) mod 11, so that D ≡ −S. Note that (I + J)² = I + 11J ≡ I (mod 11).

**Theorem 48.1** (proved; checked for the start, D11(b), (c)).
- (a) If some Hermitian X satisfies X ≡ D (mod 1 − ζ), then S is symmetric. If S is symmetric, then S² = 49I, and
  F₁₁⁹ = U₊ ⊕ U₋ with U± = im(S ± 7I) the eigenspaces of S for ±7. They are orthogonal, and the orthogonal
  projections onto them are (S + 7I)/3 and (7I − S)/3.
- (b) Let w₁, …, w_k ∈ Z[ζ]⁹ be pairwise orthogonal with |w_i|² = 14/c_i, c_i ∈ {1, 2}, and let u_i ∈ F₁₁⁹ be their
  residues. If the u_i form a basis of U₊, then X = 7I − Σ c_i w_i w_i* works. If they form a basis of U₋, then
  X = Σ c_i w_i w_i* − 7I works. In both cases X is Hermitian, X² = 49I and X ≡ D.
- (c) For every Hermitian X with X² = 49I and X ≡ D, the eigenvalue 7 of X has multiplicity dim U₋.

*Proof.*
- (a) The residue of X* is the transpose of the residue of X, since ζ̄ = ζ⁻¹ ≡ 1. If S = Sᵀ = (I + J)Eᵀ, then
  S² = E(I + J)²Eᵀ ≡ EEᵀ = 49I. Since 7 ≢ −7, S is diagonalizable with eigenvalues ±7, and im(S ± 7I) = ker(S ∓ 7I).
  Eigenspaces of a symmetric matrix for different eigenvalues are orthogonal. Finally 14 ≡ 3.
- (b) Y = 7I − Σ c_i w_i w_i* is Hermitian, and Y² = 49I − 14 Σ c_i w_i w_i* + Σ c_i² |w_i|² w_i w_i* = 49I. Its
  residue is 7I − Σ c_i u_i u_iᵀ. The u_i are pairwise orthogonal with u_i·u_i ≡ 14/c_i, so
  Σ c_i u_i u_iᵀ = 3 Σ u_i u_iᵀ/(u_i·u_i) is 3 times the orthogonal projection onto span(u_i). For U₊ this is
  S + 7I, so Y ≡ −S ≡ D. For U₋ it is 7I − S, so −Y ≡ D.
- (c) In the local ring of Z[ζ] at 1 − ζ, 14 is a unit, so (X + 7I)/14 is an idempotent matrix there. Its rank is
  the multiplicity of 7. Its residue is (7I − S)/3, the projection onto U₋, and an idempotent and its residue have
  the same rank. ∎

**Lemma 48.2** (proved). Let x ∈ Z[ζ] have residue r, and let r̃ ∈ {−5, …, 5} represent r. Then
Tr(|x|²) ≥ |r̃|(11 − |r̃|), where Tr is the trace from Q(ζ) to Q. Equality holds exactly when x is the sum of |r̃|
distinct powers of ζ, with the sign of r̃. The difference is a multiple of 22.

*Proof.* Write x = Σ_t a_t ζᵗ. Since Tr(ζᵐ) is 10 for m ≡ 0 and −1 otherwise, Tr(|x|²) = 11 Σ_t a_t² − (Σ_t a_t)².
This is unchanged by a ↦ a + m𝟏, which changes Σ_t a_t by 11m, so take Σ_t a_t = r̃. Then Σ_t a_t² ≥ |r̃|, with
equality exactly when |r̃| entries equal the sign of r̃ and the rest are 0. Finally Σ_t a_t² − |r̃| is even. ∎

So a vector w with |w|² = 14/c, residue u and *cost* Σ_j |ũ_j|(11 − |ũ_j|) has cost at most Tr(|w|²) = 140/c. Call
u *light* if u·u ≡ 3 and its cost is at most 140, or u·u ≡ 7 and its cost is at most 70. In Theorem 48.1(b)
c_i(u_i·u_i) ≡ 3, so every u_i is light. A light u of cost exactly 140/c is *tight*, and then every entry of w is a
signed sum of distinct powers of ζ, one for each unit of |ũ_j|. There are 15 779 649 light vectors up to sign.

**Lemma 48.3** (proved; the Hermitian frame). Let X = LYR, where L and R are monomial matrices over Z[ζ] (one entry
±ζᵃ in each row and column) and Y is Hermitian. Let Δ be the diagonal matrix of signs for which R⁻¹Δ has no signs.
Then ΔL⁻¹ V R⁻¹Δ, with L and R lifted to Z[C₁₁] by ζᵃ ↦ gᵃ, is the same simplex after an isometry of Z⁹⁹ that
commutes with φ and a relabelling of the vertices. Its X is ΔYΔ, which is Hermitian. If Y = ±(7I − Σ c_i w_i w_i*)
as in Theorem 48.1(b), the residues of the Δw_i are an orthogonal basis of U₊ for the sign + and of U₋ for the sign −,
with S taken for the new E.

*Proof.* The lift of a monomial matrix acts on the 99 coordinates as a signed permutation that commutes with φ. For
R⁻¹Δ it permutes the 99 columns without signs, which keeps VᵀV = 49(I + J). The new X is ΔL⁻¹ X R⁻¹Δ = ΔYΔ. The
residue of ±(7I − Σ c_i (Δw_i)(Δw_i)*) is ±(7I − 3P), with P the orthogonal projection onto the span of the
residues, as in (b). It equals −S, so the span is im(S + 7I) = U₊ for + and im(S − 7I) = U₋ for −. ∎

In this frame, then, k is dim U₊ or dim U₋, and a start is an E together with an orthogonal basis of light vectors
of U₊ or U₋ that lifts to pairwise orthogonal w_i.

**Proposition 48.4** (proved by an exhaustive search; checked, D11(h)). In the Hermitian frame k ≥ 2. So X is never
7 times a single reflection, up to monomial factors.

*Proof.*
- k = 0: E ≡ ±7(I + J) (mod 11). A row has the entry ≡ ±3 once and ±7 eight times, so its sum of squares is at
  least 9 + 8·16 > 49.
- k = 1: U = span(u) with u light, and S = ±(7I − c uuᵀ) with c(u·u) ≡ 3. So E ≡ ±(7I − c uuᵀ)(I + J), whose row i
  is ±(7e_i + 7·𝟏 − c u_i(u + σ𝟏)) with σ = Σ_j u_j. If u_i = 0, this row costs 9 + 8·16 again. So u has no zero
  entry. Its cost is then at least 90 > 70, so u·u ≡ 3 and c = 1.
- The search runs over the 769 536 vectors u of this kind with cost at most 140, up to sign. None has all nine rows
  of E with a lift whose sum of squares is at most 49. ∎

## 49. The start

**Short answer.** E = 7I − vvᵀ with v = (0, −1, 0, 1, 1, −3, 1, 1, 0) and two columns over Z[ζ₁₁] give a symmetric
simplex V with hub −7·𝟏 (checked, D11).

*The data.*
- E = 7I − vvᵀ is 7 times the reflection in v. Since |v|² = 14 and v·𝟏 = 0, E𝟏 = 7·𝟏, and the hub will be −7·𝟏.
- S = E(I + J) = 7I + 7J − vvᵀ is symmetric, U₋ = im(7J − vvᵀ) = span(𝟏, v) mod 11 has dimension 2, and U₊ = U₋^⊥
  has dimension 7.
- U₋ has the orthogonal basis u₁ = 5(𝟏 + v) = (5, 0, 5, −1, −1, 1, −1, −1, 5) and u₂ = 𝟏 − 3v =
  (1, 4, 1, −2, −2, −1, −2, −2, 1) mod 11. Both have u·u ≡ 3 and cost exactly 140, so both are tight (Lemma 48.2).
- The lifts, with each entry a signed sum of distinct powers of ζ (written as its set of exponents):

  | | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
  |---|---|---|---|---|---|---|---|---|---|
  | w₁ | {0,1,2,8,9} | 0 | {0,2,5,6,10} | −{0} | −{0} | {0} | −{0} | −{0} | {0,1,3,5,9} |
  | w₂ | {0} | {0,3,4,10} | {3} | −{6,8} | −{7,10} | −{7} | −{1,6} | −{5,7} | {5} |

  |w₁|² = 14 says that the three 5-sets form an (11, 5, 6) difference family: every nonzero difference occurs 6
  times. |w₂|² = 14 says the same, with every difference twice, for the sets of sizes 4, 2, 2, 2, 2. And w₁*w₂ = 0.
- X = w₁w₁* + w₂w₂* − 7I, by Theorem 48.1(b) for U₋, and V glues D and X by Lemma 47.1(a).

*Properties* (checked, D11(d)–(f)).
- VᵀV = 49(I + J), V = Vᵀ and V𝟏 = −70·𝟏. So t = −7·𝟏: every hub entry is ≡ 3 (mod 10), the hub classes are
  (0, 99, 0), and −V has hub 7·𝟏 exactly.
- The entries are −5 (66 times), −4 (33), −2 (440), −1 (5676), 0 (3498) and 1 (88). The diagonal consists of the
  99 entries −5 and −4. The excess is 2596, against 3724 for V₀ and 2982 for V₁, and the 7-rank is 21.
- In the form of Proposition 43.3, P = 10(0 ⊕ (−V)) − 7J is symmetric with P² = 4900I and P ≡ 3J (mod 10), and its
  first row and column are −7·𝟏. Its other entries are −17, −7, 3, 13, 33 and 43, so it is not a graph.
- φ is an unsigned symmetry that fixes no coordinate and one vertex, as Lemma 43.1 says.
- −V has eigenvalues 70 (once), 7 (77 times) and −7 (21 times). In general, for a symmetric V of the ansatz, D
  contributes the eigenvalue −70 on 𝟏 and ±7 on 𝟏^⊥, and each eigenvalue of X contributes ten conjugates
  (Theorem 48.1(c)). Here D is −7 on 𝟏^⊥ ∩ v^⊥ and 7 on v, and X has eigenvalue 7 twice. A graph's matrix J − I − 2A
  has 7 with multiplicity 44 and −7 with multiplicity 54.

*How it was found.*
- D11(b) runs over all 26 712 vectors v with |v|² = 14 and v·𝟏 = 0. For each, U₋ = span(𝟏, v) mod 11. Exactly 5040
  of them have an orthogonal pair of light vectors in U₋: the vectors of shape (−3, −1, 1, 1, 1, 1, 0, 0, 0), up to
  order and sign, each with one pair. Permuting coordinates permutes orbits, so these E are all equivalent.
- CP-SAT finds a lift of the pair in under a second (D11(g)). The unknowns are the exponent sets, which Lemma 48.2
  fixes in size since both residues are tight. The constraints are the autocorrelations (|w_i|² = 14) and the
  cross-correlation (w₁*w₂ = 0).

## 50. Experiments (observed)

- **More lifts of the same pair** (`descent_start11.py lifts 400 600`). CP-SAT with one worker enumerates lifts
  (w₁, w₂) of (u₁, u₂), with exponent 0 in the first nonzero entry of each row to remove the phases ζᵃ of the rows.
  Each lift is rebuilt into a start and verified (results/descent/start11_lifts.txt).
  - In about 80 seconds it finds 400 lifts. They give 400 distinct symmetric starts with hub −7·𝟏, all of 7-rank 21.
  - Their excess runs from 2420 to 2772: 2420 (2), 2464 (5), 2508 (21), 2552 (86), 2596 (93), 2640 (100),
    2684 (74), 2728 (18) and 2772 (1). Twenty of them have an entry 2.
  - Excess does not change under signed permutations of the coordinates and permutations of the columns. So one E
    gives at least nine starts that are inequivalent under these, and the start of §49 is a typical one. The search
    stopped at 400 and is not exhaustive.
- **Walks** (`descent_start11.py walk 1 40 [PATH]`, results/descent/start11_walk.txt and start11_walk2420.txt). The
  walk of §44 keeps the hub classes (0, 99, 0) and stops when it finds no quick move.
  - From V: excess 2596 → 2540 → 2484 → 2420, 7-rank 21 → 24, then no quick move.
  - From a lift of excess 2420 (results/descent/start11_V2420.txt, written by `lifts 400 600 --write`): excess
    2420 → 2368 → 2320 → 2264 → 2228, 7-rank 21 → 25, then no quick move. The walks from V₁ in §44 ended at 2242
    and 2258 after 40 steps.
- **Why moves get scarce.** The reflection vectors at V are the vectors of norm 14 in the lattice
  L_V = {r : Vᵀr ≡ 0 (mod 7)}, of index 7^ρ in Z⁹⁹ at 7-rank ρ. By the Gaussian heuristic a lattice of that volume
  in dimension 99 has about 1 vector of norm at most 14 when ρ = 21 and about 0.003 when ρ = 24. So the moves that
  exist come from structure, and the quick moves of §44 (from an LLL basis) see only part of them.
  - *Correction (Part 11).* The ball volume undercounts the integer points of small norm, and the moves had not
    become scarce: the simplex of 7-rank 24 where the first walk stopped has 2 203 365 of them (§53).

## 51. What it means for the descent

- **The hub obstruction is gone for this start.** Corollary 41.3 rules out V₀, V₁ and every start with a hub entry
  ≡ ±1 or 5 (mod 10). The new start has the hub classes of a graph, and reflections keep them. No invariant found so
  far separates it from a graph.
- **The ansatz gives starts, not graphs.** Every automorphism of prime order of a 99-graph has order 2 or 3
  (Behbahani–Lam 2011, CODE99.md §6), so no graph is a simplex of this ansatz, and a walk from V has to break the
  symmetry. Its spectrum differs from a graph's; that matters only for maps that keep V symmetric, and reflections
  do not.
- **The walk is now the bottleneck.** A graph has 7-rank between 26 and 44 (§8), and the start has 21. The quick
  moves give out after three or four steps, at 7-rank 24 or 25. The next step is a complete finder for reflections
  of norm 14 at a simplex, and walks from many starts: one E already gives hundreds of lifts, with different excess.
  Part 11 does this.

## 52. What is new in Part 10

- Lemmas 47.1 and 47.2: a simplex with a symmetry of order 11 and nine orbits of coordinates is a pair (D, X) glued
  over F₁₁, with D = −E(I + J), EEᵀ = 49I and hub −E𝟏 on each orbit.
- Theorem 48.1, Lemmas 48.2 and 48.3, and Proposition 48.4: Hermitian lifts from orthogonal bases of the
  eigenspaces of E(I + J) mod 11, the trace bound, the Hermitian frame, and the fact that one reflection never
  suffices.
- §49: the first start with every hub entry ≡ ±3 (mod 10). It is symmetric with V𝟏 = −70·𝟏 and excess 2596.
- Standard ingredients: the fibre product Z[C_p] = Z ×_{F_p} Z[ζ_p], the trace form of Q(ζ₁₁), difference families,
  and constraint programming (CP-SAT).

# Part 11. The cone above the start

The walks of Part 10 stopped after three or four steps, when the quick moves of §44 ran out. This part looks at all
the moves.
- **The moves had not run out.** At the simplex of 7-rank 24 where the first walk stopped, a complete enumeration
  finds 2 203 365 moves, and the best of them lowers the excess by 72. The heuristic of §50, which predicted almost
  none, was wrong (§53).
- **The start lies below.** On every walk tried, the start of §49 lies below every simplex, as the start of Parts 6
  to 8 did. Along up-steps, every earlier step comes back as a down-move (Lemma 54.1). While the start lies below,
  every move at a simplex is a move at the start, and in the start's frame the simplex is described by one code
  (Lemma 54.2, Proposition 54.3). So the walk lives in a cone above the start. Each up-step keeps about a quarter of
  the moves (§54).
- **The walks.** With the complete list of down-moves and a finder for up-moves (§55), walks lower the excess by
  400 to 470 and stop at 7-rank 30 to 32: from 2596 to 2128, from 2420 to 2016, and from 2288, the least excess
  among the lifts found (§56), to 1832. An exact beam search over up-walks reaches excess 1952 at 7-rank 34, where
  no up-move is left; one step further up, no simplex of the beam has one.
- **What a graph would need.** If the start lies below a 99-graph, the graph's code mod 7 contains the start's code,
  of dimension 21 (Corollary 54.5). A start that is not built from a graph is very unlikely to meet this condition
  in any labelling (§57). So the walk is no longer the bottleneck; the start's code is.

## 53. All the moves at the stalled simplex

**Short answer.** At V₃, the simplex of excess 2420 and 7-rank 24 where the walk from V stopped (§50), a complete
enumeration finds 2 203 365 moves up to sign. Three of them go down. The best up-moves lower the excess by 72.

*The count* (computed; D12(f), with `--full`).
- The moves at V₃ are the vectors of norm 14 in L_V. Schnorr–Euchner enumeration (fpylll) finds all of them after
  BKZ reduction with block size 20, in about 17 minutes.
- The excess changes of the up-moves begin with −72 (3 moves), −68 (15), −64 (77), −60 (331), −56 (1484),
  −52 (4775) and −48 (14 155). The three down-moves raise the excess by 56, 56 and 64. They are the three steps of
  the walk, carried along (Lemma 54.1).
- The quick moves of §44 come from an LLL basis of L_V and its sums and differences, and they found none of these.

*The heuristic of §50 was wrong.* It used the volume of a ball, which undercounts the integer points of small norm:
Z⁹⁹ has 6.3·10²⁰ vectors of norm 14, against a ball volume of 5·10¹⁷. The right model is the one of §8, a random
code of the same dimension, in which a vector of norm 14 lies in L_V with probability 7^−r. It allows 560 moves up
to sign at 7-rank 21 and 1.6 at 7-rank 24. The true count at V₃ is over a million times larger. So the moves come
from structure, as §7 found in the 50-world.

## 54. The start lies below

**Short answer.**
- Along up-steps, every step taken so far, carried along by the later reflections, is a down-move at the current
  simplex. Going back along it keeps the start below (Lemma 54.1).
- While the start lies below V, the change of frame carries every move at V to a move at the start (Lemma 54.2). In
  the start's frame V is described by the code A = C_{V₀} ⊕ I: the moves at V are the vectors of norm 14 orthogonal
  to A mod 7, the down-moves are those in A, and the down-moves that keep the start below are those in I
  (Proposition 54.3).
- On every walk tried, the start lies below every simplex (Conjecture 54.4). Then a 99-graph reachable from the
  start has the start's code inside its own (Corollary 54.5).

*Setting.* As in §24 and §36, over Z localized at 7: Λ is fixed, the frame L moves, M = Λ/7 is unimodular, and
L_V = L ∩ M. A step along a vector v of L_V of norm 14 has the new frame L′ = s_v L, with
K = L ∩ L′ = {x ∈ L : x·v ≡ 0 (mod 7)} and K* = L + L′. A vector with coordinates c in L has coordinates s_r c in
L′, where r is the coordinate vector of v; so V′ = s_r V, as in §1. The start V₀ has 7-rank 21, frame L₀ and
N₀ = L₀ ∩ M, and B = V̄·ker V̄₀ (§31). Theorem 37.1, Corollary 37.2(a), (b) and Proposition 37.4(a)–(c) hold for
this start with 21 in place of 16.

**Lemma 54.1** (proved; checked, D12(d)). Let V₀ → V₁ → ⋯ → V_k be up-steps with coordinate vectors r_1, …, r_k.
For each j, the vector t_j = s_{r_k} ⋯ s_{r_{j+1}}(r_j) is integral, it is a down-move at V_k, its word lies in B,
and the step along it keeps the start below. The words of t_1, …, t_k are independent, so they span B.

*Proof.* Let v_j be the vector of step j, with coordinates r_j in L_{j−1}, and N_i = L_i ∩ M. In L_k it has the
coordinates −t_j.
- *Each up-step has a witness.* Some x_j ∈ N_{j−1} has x_j·v_j ≢ 0 (mod 7). Otherwise v_j/7 lies in the dual of
  N_{j−1}, which is L_{j−1} + M, so v_j ∈ 7L_{j−1} + Λ and v̄_j ∈ C_{V_{j−1}}: a down-step. Since x_j ∉ K_j,
  L_{j−1} = K_j + Zx_j ⊆ L_j + N_{j−1}.
- *The step vector.* v_j/7 pairs integrally with K_j, so v_j/7 ∈ K_j* = L_{j−1} + L_j = L_j + Zx_j ⊆ L_j + N_{j−1}.
- *Carried forward.* N_i ⊆ N₀ for every i (Corollary 24.2). By the first bullet at steps j + 1, …, k,
  L_j + N₀ ⊆ L_{j+1} + N₀ ⊆ ⋯ ⊆ L_k + N₀. So v_j/7 = ℓ + n with ℓ ∈ L_k and n ∈ N₀.
- *A down-move.* v_j = 7ℓ + 7n lies in L_k, since 7N₀ ⊆ Λ ⊆ L_k, and in M. It has norm 14, so it is a move at V_k,
  and v_j ∈ Λ + 7L_k means v̄_j ∈ C_{V_k}: it goes down (Lemma 6.1).
- *The start stays below.* n ∈ M has coordinates V_k y/7 in L_k and V₀y/7 in L₀ for some y, and n ∈ L₀ says
  V̄₀y = 0. So v̄_j ≡ V̄_k y lies in B, and Lemma 31.1 applies.
- *Independence,* by induction on k. At V_{k−1} the vectors t_j′ = s_{r_{k−1}} ⋯ s_{r_{j+1}}(r_j), j < k, are
  down-moves, so their words lie in C_{V_{k−1}}, and t_j = t_j′ − (t_j′·r_k/7) r_k. A relation Σ a_j t̄_j = 0, with
  t_k = r_k, makes Σ_{j<k} a_j t̄_j′ a multiple of r̄_k. The left side lies in C_{V_{k−1}} and r̄_k does not (an
  up-step), so both vanish, and then a_k = 0. Finally dim B = r(V_k) − 21 = k (§31). ∎

At V₃ the t_j are the three down-moves of §53. If two of them have t_i·t_j = ∓7, then t_i ± t_j has norm 14 and is
one more down-move with its word in B. On the walks of §55 there are no others: the down-moves number exactly
r − 21.

**Lemma 54.2** (pull-back; proved; checked, D12(c), (e)). Let the start lie below V. Put t = V𝟏/10 and
S = VV₀ᵀ + 7t𝟏ᵀ, which is the matrix of Corollary 37.2(a), since V₀𝟏 = −70·𝟏.
- (a) Q = S/49 is the orthogonal matrix with V = QV₀, and S ≡ 0 (mod 7).
- (b) For every move ρ at V, Qᵀρ is a move at the start.
- (c) A move x at the start gives the move Qx at V exactly when (S/7)x ≡ 0 (mod 7). The rows of S/7 span the code I
  of Proposition 37.4, of dimension r − 21.

Lemma 11.3 pulls moves back along up-steps. (b) does it along any walk that keeps the start below.

*Proof.*
- (a) is Corollary 37.2(a), and Q is orthogonal because VᵀV = V₀ᵀV₀.
- (b) The start lies below V exactly when L ∩ M ⊆ L₀ (§36). A move at V is a vector of norm 14 in L ∩ M, so it lies
  in L₀ ∩ M = L_{V₀}. Its coordinates in L₀ are Qᵀρ.
- (c) The frame vectors of L have the rows of Q as coordinates in L₀. So 7L is spanned by the vectors with the rows
  of S/7 as coordinates, and its image in L₀/7L₀ is I, of dimension r − 21 (Proposition 37.4(a)). A vector x of L₀
  lies in L exactly when it pairs integrally with L, that is, when (S/7)x ≡ 0 (mod 7). ∎

**Proposition 54.3** (the cone in the start's frame; proved; checked, D12(e)). Suppose the start lies below every
simplex of a walk from V₀ to V. Let I be as in Lemma 54.2, and put A = C_{V₀} ⊕ I in L₀/7L₀ = F₇⁹⁹. By Proposition
37.4(a), A is totally isotropic of dimension r.
- (a) The moves at V are the vectors Qx, for x of norm 14 in A^⊥ + 7Z⁹⁹.
- (b) Such a move goes down exactly when x ∈ A + 7Z⁹⁹. It goes down and keeps the start below exactly when
  x ∈ I + 7Z⁹⁹.
- (c) So every down-move at V keeps the start below exactly when A + 7Z⁹⁹ has no vector of norm 14 outside
  I + 7Z⁹⁹. For reflections this sharpens the sufficient condition of Proposition 37.4(d) and §39 to an
  equivalence.

*Proof.* By Theorem 37.1, V has (★): L₀ = N₀ + (L₀ ∩ L). So 7L₀ ⊆ 7N₀ + 7L ⊆ Λ + 7L, since 7N₀ ⊆ 7M = Λ. Also
7L ⊆ L₀ (Corollary 37.2(a)).
- (a) A vector x of L₀ lies in M exactly when x·Λ ⊆ 7Z, since M* = M; that is, when x̄ ⊥ C_{V₀}. It lies in L
  exactly when x̄ ⊥ I (Lemma 54.2(c)). So the x of L₀ in L ∩ M are those with x̄ ∈ A^⊥, and L ∩ M ⊆ L₀ because the
  start lies below V.
- (b) A move goes down exactly when it lies in Λ + 7L (Lemma 6.1). This lattice contains 7L₀, and its image in
  L₀/7L₀ is A. A down-move keeps the start below exactly when its word lies in B (Lemma 31.1), that is, when it lies
  in 7L₀ + 7L (Corollary 37.2(b)), whose image is I. ∎

So in the start's frame a walk that keeps the start below is a sequence of codes I: an up-step adds the word of its
vector to I, and a down-step cuts I to a hyperplane (Proposition 37.4(c)).
- In the start's frame step j has the coordinates q_j = Q_{j−1}ᵀ r_j, and s_{r_j} = Q_{j−1} s_{q_j} Q_{j−1}ᵀ. So
  Q_k = s_{q_1} s_{q_2} ⋯ s_{q_k}, and the walk ends at V_k = s_{q_1} ⋯ s_{q_k} V₀, a product of reflections in moves
  of the start.
- Along up-steps q_i·q_j = t_i·t_j, the same pair of vectors in two frames. Both lie in Λ + 7L_k and t_i ≠ ±t_j, so
  this is 0 or ±7, and ±7 would make t_i ∓ t_j one more down-move. So where the down-moves number exactly r − 21,
  the q_j of an up-walk are pairwise orthogonal, the reflections commute, and V_k = V₀ − Σ_j q_j (V₀ᵀq_j/7)ᵀ
  (D12(e) checks this on the up-steps with which each walk begins).

An up-step along r keeps the moves ρ with ρ·r ≡ 0 (mod 7) (Lemma 11.3). Both have norm 14, so ρ·r is a small
integer, and nearly always 0. At V₃ the best up-step keeps 24% of the moves, and 99.8% of those have ρ·r = 0. A
word in general position would keep one move in seven.

*Experiments* (observed; D12(c)–(e), results/descent/cone11.txt). Six walks from the three starts (§55), 81 simplices, 62 up-steps and 13
down-steps.
- At every simplex the start lies below and the frame distance is d(V, V₀) = r − 21.
- There are exactly r − 21 down-moves. Their words lie in B, so every down-step keeps the start below, and in the
  start's frame they are exactly the vectors of norm 14 in I + 7Z⁹⁹.
- At all 105 simplices of the beam search of §55 there are exactly r − 21 down-moves.

**Conjecture 54.4.** The start of §49, and each of the lifts of §50 and §56, lies below every simplex reachable
from it by reflections.

*Part 13: false.* Two reflections at the start of §49 lose it (Proposition 63.1, checks D14).

**Corollary 54.5** (proved, under Conjecture 54.4). Let a walk of reflections from the start reach the simplex
D S_Γ P of a 99-graph Γ with Seidel matrix S_Γ (§1), of 7-rank g.
- (a) The code C_Γ of S_Γ mod 7, with the vertices placed on the coordinates by P, contains C_{V₀}. So
  C_{V₀} ⊆ C_Γ ⊆ C_Γ^⊥ ⊆ C_{V₀}^⊥.
- (b) g ≥ 26 (§8), the frame of D S_Γ P is at distance g − 21 from the start's, and the walk has at least g − 21
  up-steps.
- (c) Every door of Γ (Theorem 2.1), read in the start's frame, is a move at the start. If the walk has only
  up-steps, then at least g − 21 ≥ 5 doors of Γ go down, with independent words (Lemma 54.1).

*Proof.* The start lies below D S_Γ P, so ker V̄₀ contains the kernel of D S_Γ P mod 7, that is,
row(V̄₀) ⊆ row(D S_Γ P mod 7) (§32). Here row(V̄₀) = C_{V₀}, since V₀ is symmetric, and the row space of D S_Γ P is
that of S_Γ P, the code of Γ with its vertices placed by P. S_Γ² = 49(I + J) makes C_Γ totally isotropic. (b) is
Theorem 37.1 and §8, and (c) is Lemma 54.2(b) and Lemma 54.1. ∎

## 55. Walks with all the moves

**Short answer.** With the complete list of down-moves and a finder for up-moves, walks from the three starts lower
the excess by 400 to 470, to 2128 from 2596, 2016 from 2420 and 1832 from 2288, and stop at 7-rank 30 to 32. An exact
beam search over up-walks shows that the up-moves really do give out, 13 or 14 up-steps above the start: at
7-rank 34 its best simplex, of excess 1952, has only its r − 21 down-moves, and at 7-rank 35 every simplex of the
beam is like that.

*The finder* (`descent_cone11.py walk`).
- Up-moves: up to 4000 vectors of L_V of norm at most 8 (or 10), by enumeration; their sums and differences of norm
  14 (up to 10⁵ of them); the pair moves of §44; then a hill-climb on the excess change, from r to r + s with s
  short and |r + s|² = 14.
- Down-moves: the complete list of vectors of norm 14 in C_V + 7Z⁹⁹ (Lemma 6.1), by enumeration.
- The walk takes the move of least excess change, with tabu on its last 30 steps and on simplices already visited.
  With probability p it takes a random down-move instead.
- The finder sees little. At V₃ it finds 213 up-moves, the best lowering the excess by 64, against 2.2 million moves
  and a best of −72 in the complete list.

*Results* (results/descent/cone11_walks.txt, replayed and checked by D12).

| walk | from | steps (up, down) | least excess (7-rank) | last 7-rank |
|---|---|---|---|---|
| sec50, the walk of §50 | V (2596) | 3 (3, 0) | 2420 (24) | 24 |
| sec50b, the walk of §50 | V2420 (2420) | 4 (4, 0) | 2228 (25) | 25 |
| V_s3, p = 0.3 | V (2596) | 13 (11, 2) | 2128 (30) | 30 |
| V2420_s2, p = 0.3 | V2420 (2420) | 31 (20, 11) | 2016 (28) | 30 |
| V2288_s1, greedy | V2288 (2288) | 11 (11, 0) | 1832 (32) | 32 |
| beam, the beam search below | V (2596) | 13 (13, 0) | 1952 (34) | 34 |

The finder walks stop when every move they find is tabu or leads back. The excess falls by 56 to 76 per step at
first and by 8 to 12 at the end.

*The cone, exactly* (`descent_cone11.py cone sec50 3 10 10`, results/descent/cone11_beam.txt). Lemma 11.3 carries the complete list of moves through
up-steps without a new enumeration: the moves after the up-step r are s_r ρ for the moves ρ with ρ·r ≡ 0 (mod 7).
From V₃ a beam search keeps the 10 up-walks of least excess and extends each by its 10 best up-moves. At its best
simplex of each 7-rank:

| 7-rank | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 | 32 | 33 | 34 | 35 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| excess | 2420 | 2348 | 2284 | 2224 | 2168 | 2112 | 2072 | 2032 | 1996 | 1968 | 1952 | 1952 |
| moves | 2 203 365 | 528 178 | 124 659 | 30 857 | 8 636 | 1 785 | 439 | 112 | 39 | 20 | 13 | 14 |
| best up-move | −72 | −64 | −60 | −52 | −52 | −40 | −40 | −28 | −28 | −4 | none | none |

The lists shrink by a factor of about 4 per up-step until only the r − 21 down-moves are left. The best walk is the
walk `beam` of the table above.

## 56. A lift of least excess

**Short answer.** CP-SAT, minimizing the excess over the lifts of (u₁, u₂), finds a start of excess 2288, below the
2420 of the 400 lifts of §50. No lift of this pair has excess below 1716.

- The model (`descent_cone11.py lift 1500 1`, results/descent/cone11_lift.txt) is the one of §50 with the excess as objective. Each entry of each
  circulant block of V is a linear expression in the exponent indicators, and its contribution |x|(|x| − 1) comes
  from an element constraint. With one worker it reaches 2288 after 11 minutes. After 25 minutes it has not proved
  optimality, and its lower bound is 1716.
- The best lift, in the notation of §49 (D12(a)):

  | | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
  |---|---|---|---|---|---|---|---|---|---|
  | w₁ | {0,2,5,9,10} | 0 | {0,1,2,4,7} | −{0} | −{0} | {0} | −{0} | −{0} | {0,2,5,9,10} |
  | w₂ | {10} | {0,2,4,8} | {9} | −{2,3} | −{1,6} | −{3} | −{3,4} | −{3,6} | {9} |

  Its start is symmetric with V𝟏 = −70·𝟏, excess 2288 and 7-rank 21. The entries are −5 (66 times), −4 (33),
  −2 (220), −1 (6270), 0 (3036), 1 (110) and 2 (66).

## 57. What it means for the descent

- **The moves were there; the finder was blind.** The stop of §50 came from the quick moves, not from the simplex.
- **The walk lives in a cone.** On every walk tried the start stays below. Then every move anywhere is a move at the
  start, and each up-step keeps about a quarter of them. In the beam search the up-moves give out 13 or 14 up-steps
  above the start; from there a walk can only go back down.
- **The budget of a walk.** Before the up-moves give out, the excess drops by about 650 from 2596 in the beam search
  (to 1952) and by about 460 from 2288 in the walk of the finder (to 1832). No lift of this pair has excess below
  1716 (§56). So an excess-guided walk from these starts ends far from 0.
- **The start's code is a commitment.** Under Conjecture 54.4, a graph reachable from the start has the 21
  dimensions of C_{V₀} inside its own code, whose dimension g lies between 26 and 44 (Corollary 54.5).
  - Count isotropic subspaces of F₇⁹⁹: a fixed totally isotropic code of dimension 21 lies inside a random totally
    isotropic code of dimension g with probability about 7^−(1848 − 21g), which is below 7^−900 for every g ≤ 44.
    The 99! < 7^185 placements of the vertices do not make up for it.
  - So, heuristically, the cone of a start that is not built from a graph contains no graph. This is the lesson of
    §6 again: the walk commits to a code and cannot take it back. In the 50-world the start 7I has 7-rank 0 and
    commits to nothing; here the start has already committed to 21 dimensions.
- **How low can the 7-rank of a start be?** For a start of 7-rank u the same count gives about
  7^(u(g + (u + 1)/2 − 99)). Against the 99! placements this tolerates u = 2 for every g, and u = 3 only when
  g ≥ 36. Proposition 57.1 shows that the 7-rank of a simplex is at least 2, and Part 12 shows that it is at least 4
  (Theorems 60.1 and 60.2), so no start passes the count. The starts found so far have 7-rank 16 (§8), 32 (§42) and
  21 (§49).

**Proposition 57.1** (proved). Every simplex has 7-rank at least 2.

*Proof.* Let V be a simplex with frame L = Z⁹⁹ and 7-rank r.
- M = Λ/7 has Gram matrix I + J, so it is the root lattice A₉₉, and A₉₉ has exactly one unimodular overlattice M⁺,
  of index 10, glued by the class [10] of A₉₉*/A₉₉ ≅ Z/100 (MOD7_CODE.md Remark 3.7). The other cosets of A₉₉ in M⁺
  have minimum norm k(10 − k) ≥ 9, for k = 1, …, 9. So M⁺ has no vector of norm 1, and its vectors of norm 2 are
  the 9900 roots of A₉₉.
- Away from 7, M = Λ ⊆ L. So the lattice that agrees with L away from 7 and with M at 7 is unimodular and contains
  M, and it is M⁺. Hence [L : L ∩ M⁺] = [L : L ∩ M] = 7^r (§24).
- If r = 0, then M⁺ = L = Z⁹⁹, which has vectors of norm 1.
- If r = 1, then M⁺ is a 7-neighbour of L: M⁺ = {x ∈ L : x·v ≡ 0 (mod 7)} + Zv/7 for some v ∈ L with
  v·v ≡ 0 (mod 49).
  - No v_i is ≡ 0 (mod 7), since otherwise e_i ∈ M⁺ has norm 1.
  - So every vector of M⁺ outside L has 99 coordinates in (1/7)Z \ Z, and norm at least 99/49 > 2. The vectors of
    norm 2 in M⁺ are therefore the ±e_i ± e_j with ±v_i ± v_j ≡ 0 (mod 7).
  - For i ≠ j, e_i + e_j and e_i − e_j cannot both qualify, since that would give 2v_i ≡ 0. So M⁺ has at most
    99 · 98 = 9702 < 9900 vectors of norm 2. ∎

Conversely, 99 orthogonal vectors f_i of norm 49 in M⁺ give the frame with basis f_i/7. It contains Λ = 7M, since
M·f_i ⊆ Z, so it is the frame of a simplex, and its 7-rank is the dimension of the span of the f_i mod 7M⁺.

- **Next.** Look for 99 orthogonal vectors of norm 49 in M⁺ whose residues mod 7 span a plane or a 3-space, and then
  for the hub classes (0, 99, 0) of §41 among them. Or find steps that break the ratchet, such as the steps of
  index 49 of §20. (Part 12: no such vectors exist.)

## 58. What is new in Part 11

- §53: the complete list of moves at the stalled simplex of Part 10, and the correction of the heuristic of §50.
- Lemma 54.1: along up-steps, every earlier step comes back as a down-move that keeps the start below, and their
  words span B.
- Lemma 54.2 and Proposition 54.3: while the start lies below, every move is a move at the start, and the simplex is
  the code C_{V₀} ⊕ I in the start's frame, with the moves orthogonal to it, the down-moves in it and the down-moves
  that keep the start below in I.
- Conjecture 54.4 with the experiments of §54, and Corollary 54.5: under it, a reachable graph's code contains the
  start's.
- §55: walks with the complete list of down-moves, and an exact beam search over up-walks; §56: the lift of least
  excess.
- §57: the commitment count, and Proposition 57.1: every simplex has 7-rank at least 2.
- Standard ingredients: Schnorr–Euchner enumeration after BKZ reduction (fpylll), Kneser neighbours, glue codes of
  A_n, CP-SAT.

# Part 12. No start of 7-rank 2 or 3

Part 11 found that a start commits the walk to its code mod 7. A count of isotropic codes tolerates a start of 7-rank
2 for every g, one of 7-rank 3 only when the graph's code has dimension g ≥ 36, and none of higher 7-rank (§57).
Proposition 57.1 showed that the 7-rank is at least 2. This part shows that it is at least 4.
- **Rows and vertices come in matched classes.** The rows of a simplex that agree mod 7 up to sign form classes,
  and so do the vertices of its simplex. A class of size at least 2 on one side is matched with a class of the same
  size on the other. Inside a class the rows differ only by ±7 in two columns, and each class obeys two exact
  equations (Lemma 59.1).
- **Classes are small, and every row is lopsided.** The equations have 208 solutions in all, and a class has at most
  6 rows (Lemma 59.2). Every row of every simplex puts at least 80 of the 100 vertices on two residues mod 7, by an
  exact linear program (Lemma 59.3).
- **No simplex has 7-rank 2 or 3** (Theorems 60.1 and 60.2).
  - In rank 2 the residue sets are lines of a plane over F₇. Two classes would force a class of at least 24
    vertices, and a single class leaves no room for 99 rows.
  - In rank 3 three rows with independent points put at least 40 vertices on 8 points, which can carry only 28.
- **So every start commits to at least 4 dimensions**, and the count of §57 tolerates none of them: under Conjecture
  54.4, a reflection walk from a start not built from a graph reaches a graph with heuristic probability below
  7^−25 (§61).

## 59. Row classes and vertex classes

**Short answer.** Fix a simplex V with frame L = Z⁹⁹. The roots of K = L ∩ A₉₉^[10] are counted twice, once from the
rows of V and once from its vertices. This matches the classes of size at least 2 on the two sides, makes V constant
on blocks, and gives two equations per class (Lemma 59.1). The equations have few solutions (Lemma 59.2).

*Setting.*
- As in Proposition 57.1: M = Λ/7 is A₉₉, with vertex vectors Y₀, …, Y₉₉ (Y_a·Y_b = δ_ab − 1/100), roots Y_a − Y_b
  and star basis Y₀ − Y_j. M⁺ = A₉₉^[10] is its unimodular overlattice, and K = L ∩ M⁺ has index 7^r in L and in M⁺.
- Since L and M⁺ are unimodular, K* = L + M⁺, and L/K and M⁺/K are dual F₇-spaces of dimension r under the pairing
  ⟨m, l⟩ = 7(m·l) mod 7.
- The columns of V are 7(Y₀ − Y_j) in the frame. So with the frame vectors e_i and f_i = 7e_i ∈ M⁺, the entry V_ij
  is f_i·(Y₀ − Y_j). In the coordinates of A₉₉^[10] ⊆ (1/10)Z¹⁰⁰, 10f_i has the coordinates
  x_i0 = t_i and x_ij = t_i − 10V_ij, where t = V𝟏/10 is the hub.
- So Σ_a x_ia² = 4900 and Σ_a x_ia = 0. All x_ia have one residue k_i mod 10, the *type* of row i. It is odd,
  because 49 is odd.
- *Classes.* Rows i, i′ are in one *row class* when e_i ∓ e_i′ ∈ K, that is, when row i′ of V is ± row i mod 7.
  Vertices a, b are in one *vertex class* when Y_a − Y_b ∈ K, that is, when columns a and b of V agree mod 7; vertex
  0 stands for the zero column.
- *Points.* Row i has the point ξ_i = e_i + K ∈ L/K, nonzero because M⁺ has no vector of norm 1. Vertex a has the
  point p_a = (Y_a − Y₀) + K ∈ M⁺/K. Since f_ia − f_i0 = 7(Y_a − Y₀)·e_i, x_ia ≡ x_i0 + 3⟨p_a, ξ_i⟩ (mod 7).
  For each row the residue mod 7 is thus an affine function of the vertex point, with nonzero linear part.

**Lemma 59.1** (proved; checked, D13(a)).
- (a) The row classes of size at least 2 are matched with the vertex classes of size at least 2, by bijections
  σ: R → C and signs s with e_i − e_i′ = s(Y_σ(i) − Y_σ(i′)), once the rows of each class are signed alike. There
  is one more vertex class of size 1 than row classes of size 1.
- (b) Two rows of a class R differ only at their matched vertices: x_ia − x_i′a = 70s(δ_a,σ(i) − δ_a,σ(i′)). In V,
  rows i and i′ differ in the two columns σ(i) and σ(i′), by −7s and 7s, unless vertex 0 lies in the matched class.
  Likewise two vertices of a class differ only in their matched rows.
- (c) So on each vertex class C, the rows of R take one value X_R(C). The one exception is that row i has
  X_R(C_m) + 70s at σ(i), where C_m is the class matched with R.
- (d) *The row equations.* For a row class R of size at least 2, put x_m = X_R(C_m). Then s = −sign(x_m), and
  Σ_C |C| X_R(C)² = 140|x_m| and Σ_C |C| X_R(C) = 70 sign(x_m).

*Proof.*
- (a) The vectors of norm 2 in K are read off in two ways.
  - In L they are the ±e_i ± e_i′ with ξ_i = ∓ξ_i′, which form a root system A_{|R|−1} for each row class R.
  - In M⁺ the vectors of norm 2 are the 9900 roots of A₉₉ (proof of Proposition 57.1). Those in K are the
    Y_a − Y_b with p_a = p_b, which form A_{|C|−1} for each vertex class C.
  - Both decompositions are into irreducible components, so the components correspond.
  - An isometry between root systems of type A maps the vertex vectors of one to the vertex vectors of the other, up
    to one sign. The rows number 99 and the vertices 100, which gives the count of classes of size 1.
- (b) f_i − f_i′ = 7(e_i − e_i′) = 7s(Y_σ(i) − Y_σ(i′)), whose coordinate at a is 7s(δ_a,σ(i) − δ_a,σ(i′)). Read
  the other way, Y_a − Y_a′ = s(e_τ(a) − e_τ(a′)) with τ = σ⁻¹. So f_ia − f_ia′ = 7s(δ_i,τ(a) − δ_i,τ(a′)).
- (c) By (b), each row is constant on a vertex class except at the vertex matched with it, and the rows of R agree
  except at their matched vertices. On C_m the value is the same at every vertex. For |R| ≥ 3, take a third row of
  R. For |R| = 2, the two relations of (b) give it.
- (d) Σ_a x_ia² = Σ_C |C| X_R(C)² + 140s x_m + 4900 = 4900, and Σ_a x_ia = Σ_C |C| X_R(C) + 70s = 0. The first shows
  s x_m < 0. ∎

*Example.* The start V₀ of FREY_SEARCH.md Theorem 4.3 (Parts 3 to 8) has 7-rank 16.
- Rows j and j + 49 differ by 7 and −7 in columns j and j + 49, since the blocks xI + A and A − yI differ by 7I.
  So they form 49 row classes of size 2.
  These are matched with the 49 vertex pairs {j, j + 49}.
- The classes have type 5. Each row takes the value 5 on 49 vertices and −5 on 49, and x_m = ±35.

**Lemma 59.2** (computed exactly; D13(b)). The row equations of a class R of size at least 2 were solved over
the distributions of the values X_R(C) on the 100 vertices. The values are ≡ k (mod 10), with k = 1, 3 or 5; the types
7 and 9 are 3 and 1 after negating the rows.
- There are 192, 14 and 2 solutions for k = 1, 3, 5.
- In all of them the matched vertex class has at most 6 vertices, and exactly 2 for k = 3 and 5. So a row class has
  at most 6 rows.
- *Residues mod 7.*
  - Type 1: at least 73 vertices have x ≡ 1 (x = 1).
  - Type 3: at least 65 have x ≡ 3 (x = 3), and at least 25 have x ≡ 0 (x = −7).
  - Type 5: exactly 49 have x ≡ 5 and 49 have x ≡ 2 (x = ±5); the two others have x = ±35.

*The search.* Since |C_m| x_m² ≤ 140|x_m|, |x_m| ≤ 70, and every value has |x| ≤ 98. D13(b) runs through all
distributions with these bounds.

**Lemma 59.3** (proved by an exact linear program; checked, D13(f)). Every row of every simplex, of type 1, 3 or 5,
puts at least 80 vertices on the residues 1 and 5 mod 7 (type 1), at least 86 on 0 and 3 (type 3), and at least 88 on
2 and 5 (type 5).
- The values x of a row are ≡ k (mod 10) and satisfy Σ_a x² = 4900 and Σ_a x = 0, so |x| ≤ 70.
- The least number of vertices on the given residues is at least the minimum of the linear program in the counts n_x
  ≥ 0 with these three equations. That minimum is attained at a vertex with at most three nonzero n_x.
- D13(f) runs through all of them in rational arithmetic. The minima are exactly 80, 86 and 88, and the bounds hold
  on all 8415 rows of the 85 simplices of Parts 3 and 10 to 11. Type 3 attains 86 there.

## 60. No simplex of 7-rank 2 or 3

**Theorem 60.1** (proved; checked, D13(c), (d)). No simplex has 7-rank 2. With Proposition 57.1, every simplex has
7-rank at least 3.

*Proof.* Let r = 2, so that L/K and M⁺/K are planes over F₇. By §59, the vertices on which a row has a given residue
mod 7 are those whose points lie on one line of M⁺/K, in a direction fixed by the row's point.
- *Two classes in independent directions.* Let R and R′ be row classes of size at least 2 whose points are
  independent. Lemma 59.2 gives each of their rows one or two parallel lines carrying many vertices.
  - Lines of the two directions meet in one point each, so these lines meet in 1, 2 or 4 points.
  - One of these points carries at least 46, 38 or 30 vertices when the types are 1 and 1, 1 and 3, or 3 and 3. It
    carries at least 36, 32 or 24 when they are 1 and 5, 3 and 5, or 5 and 5 (D13(c)). So some vertex class has at
    least 24 vertices.
  - By Lemma 59.1(a) it is matched with a row class of at least 24 rows, against Lemma 59.2.
- *One direction.* So all row classes of size at least 2 have points on one line through 0, ±ξ, ±2ξ or ±3ξ. There
  are at most 3 of them, with at most 18 rows. There are at most 24 row classes in all, one for each point of
  L/K \ 0 up to sign.
- So V has at most 18 + 21 = 39 rows, not 99. ∎

- The class structure turns VᵀV = 49(I + J) into equations on k × k matrices, for k classes. D13(e) uses CP-SAT on
  them as an independent check: with 4 classes and off-diagonal values in [−3, 3], rank 2 has no solution.

**Theorem 60.2** (proved; checked, D13(g)). No simplex has 7-rank 3. So every simplex has 7-rank at least 4.

*Proof.* Let r = 3. Now L/K and M⁺/K are 3-spaces over F₇, and the residue sets of a row are unions of parallel
planes.
- *Few large vertex classes.* A vertex class of at least 3 vertices is matched with a row class of at least 3 rows
  (Lemma 59.1(a)), which has type 1 by Lemma 59.2.
  - Two such row classes with independent points have residue-1 planes with at least 73 vertices each. The planes
    meet in a line of 7 points carrying at least 46 vertices, so some vertex class has ⌈46/7⌉ = 7 > 6 vertices.
  - So their points lie on one line through 0: there are at most 3 of them. Hence at most 3 vertex classes have 3
    or more vertices, each at most 6, and every other vertex class has at most 2.
- *Three independent rows.* The frame vectors span L, so some three rows have independent points.
  - By Lemma 59.3 each of them has two parallel planes carrying at least 80 vertices.
  - The three pairs of planes meet in 2 · 2 · 2 = 8 points, carrying at least 80 + 80 + 80 − 200 = 40 vertices; at
    least 46 to 64 when some row has type 3 or 5 (D13(g)).
  - But 8 points carry at most 3 · 6 + 5 · 2 = 28 vertices. ∎

The argument stops at rank 4. There, two residue-1 planes of type-1 classes meet in 49 points. Four independent rows
put only 4 · 80 − 300 = 20 vertices on 16 points.

## 61. What it means for the descent

- **The frozen row, in its last form.** Parts 3 to 9 found starts whose first row cannot move. Part 10 found a start
  with the hub of a graph, and Part 11 found that its code cannot be taken back. Theorems 60.1 and 60.2 show that
  every start fixes at least 4 dimensions of the code. In the 99-world no start leaves the code free; in the 50-world
  the start 7I has 7-rank 0.
- **The count tolerates no start.** For a start of 7-rank u ≥ 4, the count of §57 expects about 7^(4g − 201)
  labelled graphs in its cone when u = 4. That is at most 7^−25 for every g ≤ 44, and larger u gives less. So under
  Conjecture 54.4, a walk of reflections from a start that is not built from a graph reaches a 99-graph only with
  heuristic probability below 7^−25. *(Part 13: the conjecture is false. The count binds only walks that keep the
  start below, and rotations (§63) do not.)*
- **The ratchet is the obstruction.** Conjecture 54.4 holds on every walk tried. By Proposition 54.3(c), it fails
  exactly at a simplex where A + 7Z⁹⁹ has a vector of norm 14 outside I + 7Z⁹⁹. That is a down-move whose word, read
  in the start's frame, has a part in C_{V₀}, so that the walk gives back part of the start's code.
- **Next.**
  - Look for simplices, reachable from a start, with such a down-move, or prove that there are none.
  - Steps of index 49 (§20) leave the frame picture of Parts 7 and 8 altogether.
  - Does some simplex have 7-rank 4?

## 62. What is new in Part 12

- Lemma 59.1: row classes and vertex classes of a simplex, matched through the roots of A₉₉. Rows in a class differ
  by ±7 in two columns, and each class obeys the row equations.
- Lemma 59.2: the 208 solutions of the row equations; a class has at most 6 rows.
- Lemma 59.3: every row of every simplex puts at least 80 of the 100 vertices on two residues mod 7, by an exact
  linear program.
- Theorems 60.1 and 60.2: no simplex has 7-rank 2 or 3, so every simplex has 7-rank at least 4.
- §61: the count of §57 then tolerates no start. Under Conjecture 54.4, the reflection descent from a start not built
  from a graph is heuristically blocked, so a descent has to break the ratchet itself. (Part 13 breaks it.)
- Standard ingredients: root systems of type A and their isometries, the glue of A₉₉, Kneser neighbours, linear
  programming.

# Part 13. The ratchet breaks, and what stops the walks

Conjecture 54.4 is false: two reflections at the start of Part 10 lose the start (§63). This frees the code, and
with it the count of §57. The walks still stall far from a graph. Experiments in the 99-world and in two small
worlds locate the stall. At the simplices the walks reach, nearly all of the excess is forced by the residues of the
simplex mod 7 (§64). The 50-world stalls the same way, with its plateau entirely forced by residues, and the 26-world
stalls too (§65).

Provenance: the results of this part came from parallel exploratory runs in this session (subagents). The rotation,
the residue bound and the count of short code words are re-checked by D14 (`scripts/descent_rotation.py`); the rest is
reported as observed.

## 63. Rotations

**Proposition 63.1** (proved; the two-step break). Let V₀ be a start with code C = C_{V₀}. Let q and x be moves of
V₀ (norm 14, V₀ᵀq ≡ V₀ᵀx ≡ 0 mod 7) with q·x ≡ 0 (mod 7). Suppose q mod 7 ∉ C, and x + aq ∈ (C + 7Z⁹⁹) ∖ 7Z⁹⁹ for
some a ∈ F₇. Then the up-step along q, followed by the move s_q x, loses the start.

*Proof.* After the up-step along q, the simplex is A₁ = C ⊕ ⟨q̄⟩ in the start's frame, with I = ⟨q̄⟩
(Proposition 54.3). s_q x ≡ x ≡ c − aq̄ (mod 7), with c ∈ C ∖ {0}. So s_q x lies in A₁ + 7Z⁹⁹, which makes it a
down-move. It does not lie in I + 7Z⁹⁹, because c ∉ ⟨q̄⟩. By Proposition 54.3(c), taking it loses the start. ∎

So a break is a linear relation among moves of the start modulo its code. It is a property of the code, not of
reachability.

*The example* (D14(a)–(c)). At the start V of §49 (excess 2596):
- two orthogonal moves q, x on disjoint sets of 14 coordinates have q + x of norm 28 in C + 7Z⁹⁹;
- V₁ = s_q V is a simplex of 7-rank 22 and excess 2594;
- V₂ = s_x V₁ is a symmetric simplex with V₂𝟏 = −70·𝟏, 7-rank 21 and excess 2592;
- rank([V₂; V] mod 7) = 22, so the start no longer lies below, and dim(C_V + C_{V₂}) = 22.

*Supply.*
- C_V + 7Z⁹⁹ has exactly 110 vectors of norm 28 up to sign (±1 on 28 coordinates), and no shorter nonzero vectors
  (D14(e)).
- The same 110 appear at all 265 lifts of §50 that were scored. They are explained by the order-11 structure: the
  multiples ζ^i(1 − ζ^k)·w_j of the two Hermitian columns of §48, of weight 2·14 because their autocorrelation is
  flat.
- Their splits into two orthogonal moves number 11 at V, 407 at the lift of excess 2288, and at most 121 at the other
  scored lifts.
- The start V₀ of FREY_SEARCH.md has no code vector of norm between 1 and 48, so there a break needs a relation among at
  least 5 moves.

*Chains.*
- Rotations repeat. Along a chain the code drifts away from the start's: dim(C_k ∩ C_V) falls by about one per
  rotation (21 to 13 after 11 rotations from one lift, and to 16 after 9 from the lift of excess 2288).
- The excess stays within about ±60. The best chain lowered it from 2596 to 2536.
- So rotations move the code freely at constant 7-rank but do not by themselves lower the excess. Corollary 54.5 and
  the count of §57 and §61 do not constrain walks that rotate.

## 64. The excess forced by the residues

**Proposition 64.1** (proved). For every simplex V, E(V) ≥ F(V) := 2·#{entries ≡ ±2 (mod 7)} + 6·#{entries ≡ ±3
(mod 7)}.

*Proof.* An entry v ≡ ±2 has |v| ≥ 2, so |v|(|v| − 1) ≥ 2. An entry v ≡ ±3 has |v| ≥ 3, so |v|(|v| − 1) ≥ 6. ∎

So a simplex near a graph is almost ternary mod 7. A graph's simplex has F = 0.

*Observations.*
- **Share of F.** F is 39–47% of the excess at the starts (D14(d)), and about 90% at the best simplices reached, at
  7-rank 31–34 (1818 of 1968 at one of them).
- **Along walks.** On all six recorded walks F rises at every up-step, by about 55 per unit of 7-rank: from 902–1210
  at 7-rank 21 to 1592–1808 at 7-rank 32–34.
- **At V₃** (7-rank 24, F = 1466; the complete move list of §53):
  - none of the 2 203 362 up-moves lowers F (minimum +12, mean +93);
  - the 3 down-moves lower it by 76 to 92.
- **Not a theorem.** In the 26- and 50-worlds, F-lowering up-moves exist at most ranks. What holds in the 99-world is
  an effect of the density of bad residues, about 7% of the entries.
- **Best excess reached:** 1812 at 7-rank 31 and 1832 (§55). With all 7-neighbour step types and rotations, 1868.
  With up-walks and rotations at dead ends, 2120. Steering by F instead of E trades one against the other and does
  not bring both down.

## 65. Calibration in the small worlds

- **The 26-world** (VᵀV = 25I, p = 5).
  - Moves have norm 5 or 10, and each changes the 5-rank by one. C_V is totally isotropic, so the 5-rank is at most 13.
  - Excess-guided walks from 5I climb to 5-rank 13 and stop at excess 102–104. At the stall a complete enumeration
    finds 6 moves, all down-moves, all raising the excess.
  - The target, the Paley conference matrix of order 26, has 5-rank 9. It has exactly 1560 moves, all up-moves, each
    raising the excess by 40.
- **The 50-world.**
  - From 7I the best excess is 550, at 7-rank 22, and there E = F exactly. The plateau is entirely residue-forced.
  - Commuting-set search, exact depth-2 look-ahead and kicks oscillate between 550 and 564.
  - The same tools return to the Paley matrix from a kick of 4 moves away from it.
  - **The basin of the target is wide in moves but narrow in code.**
    - Kicks of up to 45 random moves from the Paley matrix still descend back to it in most trials: all of 152 trials
      up to depth 20, and 11 of 16 at depths 30 and 45. Those kicked states reach excess 650 and frame distance 20.
    - What decides success is the overlap of the code with the target's: about 13 of its 16 dimensions or more. The
      excess does not decide it.
    - The plateau at excess 550 has code overlap 0 with the target, at frame distance 38. A relabelled copy of the
      target is closer, at 32.
- So the stall has the same form in all three worlds. The walk climbs in rank until the residues of the simplex mod p
  force the remaining excess. A walk lands only from a state that already carries most of the target's code.

## 66. What it means for the descent

- **The ratchet was real but not a law.** It held on greedy walks because a break needs a deliberate split of a short
  code word. Rotations free the code (§63).
- **The obstruction is the code.** At a stall, the remaining excess is the part forced by the residues of the
  simplex mod p: almost all of it in the 99-world, all of it in the 50-world (§64, §65).
- **What a graph needs.** A graph's simplex is ternary mod 7 (F = 0). From the known starts, walks climb in 7-rank
  and in F together. At the simplices reached, up-moves do not lower F. Reaching a graph needs a start with small F,
  or steps that lower F. Up-moves are not such steps at the simplices we reach.
- **Where a start must be.** In the 50-world the basin is decided by code overlap (§65). Read for the 99-world, a
  start would have to carry most of a graph's mod-7 code, of dimension 34 to 42 (CODE99.md Corollary 10.3). So the
  start is essentially the code of a graph. The search has to be for the code, and the descent is only its last step.
- **The code side.** CODE99.md §10 shows 34 ≤ g ≤ 42 for the code of a 99-graph. It also treats relations among the
  residuals of stars, which are the local form of the same code constraint.

## 67. What is new in Part 13

- Proposition 63.1 and the rotation of D14: Conjecture 54.4 is false. The supply of short code words, and chains of
  rotations.
- Proposition 64.1, the residue-forced part of the excess, and the observations of §64.
- §65: the calibration of the stall in the 26- and 50-worlds.
- Standard ingredients: Kneser neighbours, short vectors of code lattices (fpylll), meet-in-the-middle splitting.

## Reproduce

    python3 -I scripts/descent.py                # D1(a)-(e), about 30 s; prints the report
    python3 -I scripts/descent_calibration.py    # D2(a)-(g), about 7 minutes (--fast: float enumeration in D2(d))
    python3 -I scripts/descent_walks.py walk 1 200 20 0.5     # one run of §7; the header lists all of them
    python3 -I scripts/descent_hub.py            # D3(a)-(g), about 2 minutes (--fast: about 20 s); prints the report
    python3 -I scripts/descent_steps.py          # D4(a)-(e), about 5 minutes (--fast: (a)-(c), a few seconds)
    python3 -I scripts/descent_second.py         # D5(a)-(f), about 5 minutes on 4 cores (--fast: about 10 s)
    python3 -I scripts/descent_depth2.py         # D6(a)-(d), about 3 minutes (--fast: about 40 seconds; --full adds (e), about 6 minutes)
    python3 -I scripts/descent_long.py           # D7(a)-(f), about 5 minutes (--fast: about 20 seconds; --full adds (b'), the exact minimum distance, about 1 minute)
    python3 -I scripts/descent_long.py walk 21 250    # one long walk of §27 (seeds 21-24), about 5 minutes
    python3 -I scripts/descent_shadow.py         # D8(a)-(e), about 4 minutes (--fast: about 10 seconds)
    python3 -I scripts/descent_shadow.py walk 6 200   # one long walk of §33 (seeds 6-8), about 2 minutes
    python3 -I scripts/descent_shadow.py break 1 120  # one aimed walk of §33 (seeds 1-3); stops when no step is found
    python3 -I scripts/descent_distance.py       # D9(a)-(f), about 5 minutes (--fast: about 25 seconds)
    python3 -I scripts/descent_distance.py walk 6 200 # one long walk of §38 (seeds 6-8), about 4 minutes
    python3 -I scripts/descent_unfrozen.py       # D10(a)-(g), about 2.5 minutes (--fast: about 1 minute)
    python3 -I scripts/descent_unfrozen.py walk 1 40  # the reflection walk from V₁ of §44, about 3 minutes
    python3 -I scripts/descent_start11.py        # D11(a)-(f), (h), about 15 s (--search adds (g), needs ortools; --write PATH saves V)
    python3 -I scripts/descent_start11.py lifts 400 600   # the lifts of §50, about 90 s (needs ortools; --write PATH saves one of least excess)
    python3 -I scripts/descent_start11.py walk 1 40       # the reflection walk from the start of §49 (§50)
    python3 -I scripts/descent_cone11.py         # D12(a)-(e), about 1.5 minutes (--full adds (f), about 40 minutes)
    python3 -I scripts/descent_cone11.py walk V2288 1 40 0    # one walk of §55 (the others: walk V 3 40 0.3, walk V2420 2 40 0.3)
    python3 -I scripts/descent_cone11.py cone sec50 3 10 10   # the beam search of §55, about 20 minutes and 5 GB
    python3 -I scripts/descent_cone11.py lift 1500 1          # the lift of §56, 25 minutes (needs ortools)
    python3 -I scripts/descent_rank.py           # D13(a)-(d), (f), (g), about 30 s (--search adds (e), about a minute, needs ortools)
    python3 -I scripts/descent_rotation.py       # D14(a)-(d), a few seconds (--full adds (e), needs fpylll)
