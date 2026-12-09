# Why the constructions come out symmetric

Theorem 4.3 of FREY_SEARCH.md builds a regular 99-simplex in Z⁹⁹ with squared edge 98. Proposition 4.6 there shows
that it has at least 2⁴⁹·4704 ≈ 2.6·10¹⁸ symmetries, while a 99-graph has none (the owner's theorem). This note
explains why every construction lands at the symmetric extreme, and what that means for a 99-graph.

Checks: `scripts/why_symmetric.py` (W1 to W4, about 8 s). Output: `results/why_symmetric/why_symmetric.txt`.

Status labels as in FOUR_VERTEX.md: **proved**, **observed** (computation), **heuristic**.

---

## 0. Short answer

1. **A construction is a short description, and a group is what makes it short.** Imposing Aut(Paley(49))
   identifies unknowns and equations along orbits. The 9801 unknowns become 17 and the 4950 equations become 12
   (W1). The solution set drops from dimension 4851 to dimension 5, and a problem that small can be solved by hand.
2. **The small problem gives back more symmetry than was put in.** Its integer solutions are a few special points.
   All 32 of them carry the 49 twin swaps: 2⁴⁹ symmetries that nobody imposed (W2).
   - The cause is arithmetic. On each nontrivial character the problem is a 2 × 2 integer matrix X with
     XᵀX = 49I. Since 49 is a sum of two squares only as 49 + 0, X is 7 times a signed permutation.
   - At p = 41, the identity 41² = 9² + 40² opens a second option. Integrality turns it into blocks in span{I, J},
     which are symmetric under all of S₁₆₈₁, and those fail.
   - So every way out of the symmetry leads to more symmetry.
3. **The typical solution has no symmetry at all.** Integral reflections move the construction to a simplex that is
   certified asymmetric after 9 steps. Of 10 random walks, 7 get there within 19 steps, and the other 3 end with a
   single explicit involution (W3). Symmetric solutions are a thin set. We meet them first because they are the
   ones we can find.
4. **A 99-graph is out of reach of both mechanisms.**
   - The owner's theorem leaves no group to impose.
   - An integral reflection never takes a graph simplex to a graph simplex (Proposition 5.1, from the rigidity of
     CODE99.md Corollary 2.2).
   - So a 99-graph is out of reach of the two mechanisms that produced every object in this repository. It would
     have to be met directly in the asymmetric bulk.
   - This is the picture behind Conjecture S, not a proof of it.

| | symmetries | where |
|---|---|---|
| imposed by the ansatz | 2352 = \|Aut(Paley(49))\| | FREY_SEARCH.md §4 |
| present in every solution of the ansatz | at least 2⁴⁹ · 2352 (at least 2⁴⁹ · 4704 for Theorem 4.3) | §3, Proposition 4.6 |
| after 9 integral reflections | 1 (certified) | §4 |
| a 99-graph | 1 | owner's theorem |

## 1. Setting

V is an integer 99 × 99 matrix with VᵀV = 49(I + J). Its simplex Σ_V is the origin together with the 99 columns. A
symmetry is a map x ↦ Dx + c, with D a signed permutation matrix and c ∈ Z⁹⁹, that maps Σ_V onto itself
(FREY_SEARCH.md Proposition 4.6). By Theorem 4.4 there, the solutions with entries in {0, ±1} are exactly the
99-graphs, up to permuting columns and negating rows. The hub of V is t = V**1**/10. It is integral, and |t|² = 4851. Theorem 4.3 has hub t = (49, 5, …, 5),
and a graph has t = (±7, …, ±7).

## 2. Collapse: symmetry is what makes the equations solvable

**Observation 2.1** (exact count, W1). Let G = Aut(Paley(49)), of order 2352, act on the coordinates
{0} ∪ F₄₉ × {1, 2}. It fixes 0 and acts on both halves at once. A G-invariant V has 17 free entries instead of 9801,
and VᵀV = 49(I + J) becomes 12 equations instead of 4950.

- The coordinate space splits under G as 3·1 ⊕ 2·ψ₁ ⊕ 2·ψ₂. Here ψ₁ and ψ₂ are the two 24-dimensional eigenspaces
  of Paley(49), with eigenvalues 3 and −4. A G-invariant V acts on each piece separately.
  - On the trivial piece it is a 3 × 3 matrix R.
  - On each ψ it is I₂₄ ⊗ X(ψ), where X(ψ) is the 2 × 2 integer matrix of eigenvalues of the four blocks.
- The equations become RᵀGR = 49T₃ (with G = diag(1, 49, 49)) and X(ψ)ᵀX(ψ) = 49I₂ for ψ = ψ₁, ψ₂.
- Over R the solution set therefore has dimension 3 + 1 + 1 = 5. Without symmetry it is a copy of O(99), of
  dimension 4851.

**Reading (heuristic).**
- This is the equivariant dimension law of THEORY.md §2 in a second setting. A σ-invariant object has o(σ) free
  coordinates instead of C(n, 2), and its locus is correspondingly thin.
- A construction is a description short enough to write down. "Take Paley(49) and the blocks 4I + A and A − 3I" is
  a few symbols for a 99 × 99 matrix, and the group supplies the rest.
- Short descriptions of combinatorial objects almost always come from a group in this way. So the objects we can
  write down are symmetric ones.

## 3. Symmetry begets symmetry

**Proposition 3.1** (proved by exhaustive enumeration, W2). Let p ∈ {7, 41}, q = p² and n = 2q + 1. Consider
V = [[α, β**1**ᵀ, γ**1**ᵀ], [δ**1**, X₁₁, X₁₂], [ε**1**, X₂₁, X₂₂]], with integer blocks X_ij in the Bose–Mesner
algebra of Paley(q). Then VᵀV = q(I + J) has exactly 32 solutions. In each of them:

- both nontrivial characters X(ψ₁) and X(ψ₂) are p times a signed permutation matrix;
- the q *signed twin swaps* are symmetries. Each one exchanges the coordinates (1, v) and (2, v), with one sign on
  both, together with the vertices (1, v) and (2, v).

So every solution has at least 2^q · |Aut(Paley(q))| symmetries.
- The twin swaps act trivially on F_q and are permuted by Aut(Paley(q)), which acts faithfully. So they generate
  (Z/2)^q, and it meets the imposed group trivially.
- At p = 7 the 32 solutions are exactly those of the exhaustive algebra search F6 of `frey_objects.py`, a second,
  independent enumeration.

*Proof.* The enumeration runs over three things:
- the character coordinates, that is, all 2 × 2 integer X with XᵀX = qI (8 of them at p = 7, 24 at p = 41);
- all integer solutions of the averaged equations (48 at both primes);
- the integrality conditions that recover blocks x₀I + x₁A + x₂B from their three eigenvalues c, e₁, e₂. These
  are q | 2c − e₁ − e₂ and p | e₁ − e₂, together with a parity condition.

Each solution is verified by exact multiplication in the algebra. The twin swaps are verified on the coefficients,
and at p = 7 also on the full 99 × 99 matrices. ∎

**Why the twins are forced.**
- *p = 7.* The columns of X(ψ) are orthogonal integer vectors of norm 49. Since 7 ≡ 3 (mod 4), 49 = a² + b² only
  as 7² + 0². So the columns are (±7, 0) or (0, ±7), and X(ψ) is 7 times a signed permutation.
  - That leaves 8 × 8 choices for the pair of characters. The averaged equations and integrality keep exactly the
    32 twin solutions.
  - In Theorem 4.3 the 98 × 98 part is [[4I + A, A − 3I], [A − 3I, 4I + A]] = 7I + J₂ ⊗ (A − 3I). The matrix J₂
    is unchanged by the swap on either side, and the border is constant on each fibre {(1, v), (2, v)}. So each of
    the 49 fibres can be swapped on its own.
- *p = 41.* Here 41 ≡ 1 (mod 4), and 41² = 9² + 40² gives 16 non-monomial X. But e₁ − e₂ = p(x₁ − x₂) for every
  block, so X(ψ₁) ≡ X(ψ₂) (mod 41) entrywise.
  - For a non-monomial X this forces X(ψ₁) = X(ψ₂). Then x₁ = x₂ in every block, so every block lies in
    span{I, J} and V is invariant under all of S₁₆₈₁.
  - None of these meets the averaged equations. The solutions are again the 32 twin ones.
- *p = 3, 5, 11* (no integer β with p² + 1 = 2β²). The averaged equations have no solution, so the ansatz is empty.

The pattern is the one SYMMETRY99.md found for T(q), where Segre's theorem forces the symmetry. A small, rigid
problem has only special solutions, and special solutions are symmetric.

## 4. The bulk is asymmetric

**Lemma 4.1** (integral reflections; proved). Let VᵀV = 49(I + J), and let r ∈ Z⁹⁹ with |r|² ∈ {7, 14} and
Vᵀr ≡ 0 (mod 7). Then

    s_r V = V − (14/|r|²) · r (Vᵀr/7)ᵀ

is an integer matrix with (s_r V)ᵀ(s_r V) = 49(I + J). Its hub is s_r(t).

*Proof.* The reflection s_r = I − 2rrᵀ/|r|² is orthogonal, and the displayed formula is integral. ∎

**Lemma 4.2** (two families of moves for Theorem 4.3; proved, W3).
- (a) Let r = (0, u, −u) with |u|² = 7. Then Vᵀr = 7r, so s_r V = V − rrᵀ.
  - *Proof.* The difference of the blocks is (4I + A) − (A − 3I) = 7I.
- (b) Let r = (0, s, 0) or (0, 0, s), where s is +1 on an affine line of AG(2, 7) = F₄₉ and −1 on a line parallel
  to it.
  - *Proof.* Write the elements of F₄₉ = F₇[i] as z = a + bi. Then z ≠ 0 is a square if and only if
    z²⁴ = (zz̄)³ = (a² + b²)³ = 1. So 2A ≡ P + J − I (mod 7), where P_xy = N(y − x)³ and N(z) = a² + b².
  - Hence 2(4I + A) ≡ 2(A − 3I) ≡ P + J. So modulo 7 every column of V, restricted to a block, is a polynomial
    in (a, b) of degree at most 6.
  - With the lines {L = c₁} and {L = c₂} for an F₇-linear form L, Wilson's theorem gives
    s ≡ −(c₁ − c₂) ∏_{c ≠ c₁, c₂} (L − c) (mod 7). This has degree 5.
  - A polynomial of degree at most 11 sums to 0 over F₇², because Σ_a a^k ≡ 0 (mod 7) unless k is a positive
    multiple of 6. So Vᵀr ≡ 0 (mod 7).
  - Control (W3): a single line has degree 6 and is not orthogonal to every column.
- Both families have r · t = 0, so they keep the hub (49, 5, …, 5).

**Observation 4.3** (proved by exact computation, W3). Nine line-pair reflections (seed 1) take Theorem 4.3 to an
integer simplex V₉ with no symmetry except the identity.
- Colour refinement on |V₉| separates all 99 rows and all 99 columns. A symmetry fixing the origin permutes rows
  and columns of |V₉| together, so it is a sign matrix E with EV₉ = V₉, and then E = I.
- For each vertex v_k, the star {v_j − v_k} ∪ {−v_k} differs from V₉ in its row norms or in its refinement
  history. So no symmetry moves the origin.
- Control: at the start, refinement leaves 2 row and 2 column classes. The base point v₀ is open, because the map
  of Proposition 4.6(b) exchanges it with the origin.
- V₉ keeps the largest entry 5 and the hub (49, 5, …, 5).
  - Its excess Σ|v_ij|(|v_ij| − 1) is 3428, against 3724 at the start. The excess is 0 exactly for a graph.
  - Its mod-7 rank is 25, against 16 at the start.

**Observation 4.4** (W3). Ten seeded random walks of at most 30 moves, using both families:
- 7 end certified asymmetric, after 9, 10, 12, 12, 14, 18 and 19 moves.
- 2 stall after 8 and 10 moves, made mostly of antisymmetric moves; the swap of the two halves is still a symmetry.
- 1 still has a transposition of two coordinates (a twin swap) after 30 moves.
- Every walk ends either certified or with its symmetry exhibited.
- Why the three keep an involution:
  - A symmetry x ↦ Dx of V with Dr = ±r is also a symmetry of s_r V. (Write DVP = V. Then (VP)ᵀ = VᵀD, so
    D(s_r V)P = s_r V.)
  - The swap of the halves sends every antisymmetric r to −r.
  - Walk 9 used only antisymmetric moves. In walks 5 and 7 the only moves that do not respect the involution are
    a single reflection applied twice, and the involution is back after the second application.
  - So moves that respect a symmetry keep it, and generic moves respect none.

## 5. Graphs: no step from graph to graph

**Proposition 5.1** (proved). Let S be the Seidel matrix of a 99-graph Γ, and let r ∈ Z⁹⁹ with |r|² ∈ {7, 14} and
Sr ≡ 0 (mod 7). Then s_r S does not have all its entries in {0, ±1}. So no integral reflection takes the simplex
of a 99-graph to the simplex of a 99-graph.

*Proof.*
- Put u = Sr/7 and c = 14/|r|², so s_r S = S − c r uᵀ. Every row of s_r S is a row of S minus a multiple of uᵀ.
  So modulo 7 the row space of s_r S lies in C + ⟨u⟩, where C = C_Γ is the row space of S (CODE99.md §1).
- u ⊥ C modulo 7: for x = Sy, x · u = yᵀS²r/7 = 7yᵀ(I + J)r.
- Suppose s_r S has entries in {0, ±1}. By Theorem 4.4, s_r S = DS′P, with D a signed permutation, P a permutation
  matrix and S′ the Seidel matrix of a 99-graph. Then the row space of s_r S is the code C″ of the 99-graph Γ″ with
  Seidel matrix PᵀS′P.
- C″ is self-orthogonal and lies in C + ⟨u⟩. Either way, C + C″ is self-orthogonal:
  - if u · u ≢ 0, a word c + tu of C″ has norm t²(u · u) ≡ 0, so t = 0 and C″ ⊆ C;
  - if u · u ≡ 0, then C + ⟨u⟩ is itself self-orthogonal.
- By CODE99.md Corollary 2.2, Γ″ = Γ, that is, PᵀS′P = S. Then s_r S = DPS. Since S is invertible, s_r = DP is a
  signed permutation matrix.
- The diagonal entries of s_r are 1 − 2r_i²/|r|². They lie in {0, ±1} only if r_i² ∈ {0, |r|²/2, |r|²}. For
  |r|² ∈ {7, 14} that means r_i = 0. So r = 0, a contradiction. ∎

W4 checks the ingredients on Theorem 4.3 and V₉: the row-space inclusion, the hub rule t ↦ s_r(t), and the
diagonal entries (exact fractions).

**What it says and what it leaves open.**
- Under one step the graphs are isolated. They form no family connected by integral reflections, unlike the
  asymmetric simplices of §4.
- A longer path could leave the graphs and come back. Whether a walk through non-graph simplices can end at a graph
  is open in general. From Theorem 4.3, and so from V₉ and every simplex of §4, it cannot: row 0 never changes
  (DESCENT.md Theorem 10.1 and Corollary 10.2).
- Along such a walk the excess must fall to 0, and the hub must spread from (49, 5, …, 5) to (±7, …, ±7). Both
  families of §4 keep the hub, so a walk aimed at a graph needs moves with r · t ≠ 0.
- DESCENT.md Theorem 2.1 lists all integral reflection neighbours of a graph simplex. They come from two induced
  14-vertex configurations, keep the hub, and have excess exactly 84. A graph with neither configuration has no
  neighbour at all.

## 6. The picture

- *Abundant problems.* An abundant, flexible problem is dominated by asymmetric solutions.
  - Integer simplices are such a problem: the heuristic count of FREY_SEARCH.md F7 is about 10⁵⁰⁹ copies of Z⁹⁹.
  - THEORY.md's dimension law says the same for large srg families.
  - The symmetric members are found first because a group makes them computable (§2), and they come out more
    symmetric than designed (§3).
- *Rigid problems.* Rigid problems behave differently.
  - The 99-graphs are rigid at 7 (FOUR_VERTEX.md Theorem 9.12, CODE99.md Corollary 2.2): two of them with
    compatible codes coincide, and Proposition 5.1 gives no reflection step from one to another. Such a family has
    no bulk to wander in.
  - Conjecture S (FOUR_VERTEX.md §9.11) says that a 4-vertex-condition graph that is rigid at every prime has a
    non-trivial automorphism. Read this way, it says that a rigid family has no generic members, so each member is
    one of the special points of §3.
- *The 99-graph.* With the owner's theorem, a 99-graph would be an asymmetric member of a rigid family. It would be
  an isolated point, reached neither by collapse (§2, §3) nor by deformation (§4). This is exactly the
  configuration Conjecture S excludes, and it is why every construction so far has landed elsewhere.
- This section is a heuristic picture. The proved parts are Proposition 3.1, Lemmas 4.1 and 4.2, Observation 4.3
  and Proposition 5.1.

## 7. What is new here

- Proposition 3.1, the character classification of the 1 + q + q ansatz at p = 7 and 41, with the forced twin
  symmetry. At p = 7 it agrees with the earlier exhaustive search.
- Lemma 4.2 (two explicit families of integral reflections, with the polynomial proof for the line pairs) and the
  certified asymmetric integer simplex V₉.
- Proposition 5.1: a 99-graph's simplex has no graph neighbour under integral reflections.
- The cited ingredients are THEORY.md §2 (dimension law), CODE99.md Corollary 2.2, FOUR_VERTEX.md Theorem 9.12 and
  §9.11, and FREY_SEARCH.md Theorems 4.3 and 4.4 and Proposition 4.6.

## Reproduce

    python3 -I scripts/why_symmetric.py      # W1-W4, about 8 s; prints the report
