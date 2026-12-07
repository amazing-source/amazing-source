# The diamond-free srg(196,39,2,9): the object itself

Equivalently a partial quadrangle PQ(3,12,9). Status: open. Brouwer's table lists (196,39,2,9) as "?" with no
comment, and no paper on this parameter set was found (searches: srg(196,39,2,9), its automorphisms, PQ(3,12,9)).

This file is an inventory of what the parameters force, as a basis for choosing an attack. "Proved" items are
derived in the text or in `PQ_NONEXISTENCE.md` §8.1. Numbers were checked by computation.

## 1. Forced by the parameters

- **Spectrum.** 39¹, 3¹⁴⁷, (−10)⁴⁸. Laplacian spectrum 36¹⁴⁷, 49⁴⁸.
- **Feasibility invariants.**
  - Frame quotient nkl/(fg) = 169 = 13².
  - Krein parameters q¹₁₁ = 18914/169, q²₁₁ = 17640/169, q¹₁₂ = 5760/169, q²₁₂ = 7203/169, q¹₂₂ = 2352/169,
    q²₂₂ = 740/169. All are positive, so none vanishes.
  - Absolute bounds 11025 and 1224, neither tight.
- **Bounds.** Hoffman coclique bound α ≤ 40, equal to the Lovász theta. Clique bound ω ≤ 4, so the lines are the
  maximum cliques.
- **Small counts.** 637 lines; 2548 triangles, all inside lines; 275184 induced 4-cycles; 1513512 claws;
  275184 paws. With diamonds = 0 and K₄ = 637, every 4-vertex count is determined.
- **μ-graphs.** The 9 common neighbours of two non-adjacent vertices are pairwise non-adjacent, and lie on 9
  distinct lines through each of the two vertices.
- **Euclidean representations.** In E₋₁₀ the cosines are −10/39 (adjacent) and 3/52 (non-adjacent). In E₃ they
  are 1/13 and −1/39.
- **p-ranks.**
  - p = 3: rank(A − 3I) = 48 and rank(A + 10I) = 148 (Brouwer–van Eijl, since 3 ∤ 196 and 3 ∤ 13).
  - p = 2: rank(A + I) ∈ {48, 49} and rank(A + 10I) ∈ {147, 148}.
  - p = 13 = r − s is the special prime, where both eigenvalues coincide mod 13: rank₁₃(A − 3I) ∈ [40, 49], not
    determined.
  - p = 7 divides n.

## 2. Local structure at a vertex x

- **N(x).** It is 13K₃, from λ = 2 plus diamond-free. The lines through x are 13 triangles plus x.
- **Δ(x).** 156 vertices, 30-regular, with spectrum forced to be {30, 3¹⁰⁸, (−6)²⁶, (−9)¹², (−10)⁹}. Δ(x) is not
  strongly regular.
- **Incidence between Δ(x) and N(x).** Each u ∈ Δ(x) sees exactly one point on 9 of the 13 lines and misses 4.
  - As a structure this is a group divisible design GDD(13 × 3; block size 9; λ₁ = 0, λ₂ = 8) with 156 blocks.
    Each point lies in 36 blocks; two points on different lines lie in 8 common blocks; two points on the same
    line lie in none.
  - The missed 4-sets form a 2-(13,4,12) design, which has the parameters of twelve copies of PG(2,3).
- **Lines relative to x.** 13 through x, 468 outer (meeting N(x) once), 156 inner (inside Δ(x)).
  - Outer lines have pattern {2¹²} or {1, 2¹⁰, 3}.
  - Inner lines have pattern {0, 3¹²}, {1, 2, 3¹¹} or {2³, 3¹⁰}; the middle one is impossible by item 3.

## 3. Line geometry (proved)

- **Points off a line.** A point off a line L sees 0 or 1 of its points: 144 see one point (the set N(L)) and 48 see
  none (F(L)). {L, N(L), F(L)} is equitable with quotient [[3,36,0],[1,26,12],[0,36,3]].
- **U-sets.** U(L) = L ∪ F(L) has 52 points and χ_U(L) − 13/49 = 13·P₋₁₀χ_L, a (−10)-eigenvector.
  - |U ∩ U′| = 13 when the lines meet, and 52 − 13e when they are disjoint with e edges between them.
- **Disjoint lines.** They are joined by e ∈ {0, 2, 3, 4} edges, never 1. Per line, n₂ = 2n₄, n₃ = 576 − 8n₄/3 and
  n₀ = 12 − n₄/3.
- **Classes.** Lines with equal U-sets form classes of size 13 − n₄/3. Prisms (e = 4) are exactly the pairs of classes
  with disjoint U-sets. Hence the dichotomy: either a prism exists, or Γ is the block graph of a quasi-symmetric
  2-(49,13,13) design with intersections {1, 4}.

## 4. Lattices and codes (proved)

- **Residual lattice at x.** Rank 9, with Gram matrix M = 12I + 9J − 4A_Δ − C − L = 52E.
  - E is the projection onto the (−10)-eigenspace of Δ(x).
  - C_uw is the number of common neighbours in N(x).
  - L_uw is the number of lines through x met by both u and w.
  - Every nonzero invariant factor of M divides 52. The 13-part of the discriminant is global
    ((Z/13)^(49 − rank₁₃(A − 3I))). The 2-part is local: M ≡ J − C − L (mod 4).
- **The even lattice Λ_Γ.** Λ_Γ = (Z¹⁹⁶₀, 3I − A) has rank 48 and determinant 49·∏d_i/9 = 49·2^a·13^b.
- **Design branch.** There the ternary block code has rank 25 and det Λ_Γ = 49 (a = b = 0).

## 5. A local constraint that is not automatic

M has rank 9 over Q, so rank₂(M) ≤ 9, and M mod 2 depends only on the incidence between Δ(x) and N(x). Write D_uw
for the number of lines through x on which u and w see different points. Then:

    rank over F₂ of the 156 × 156 matrix [1 + D_uw]  ≤  9,

and over Z/4 the Smith form of J − C − L has at most 9 nonzero invariant factors.

- **Coordinates.** Identify the 3 points of each line with F₄*, so u ↦ t_u ∈ F₄¹³ of weight 9. Then D_uw ≡ Tr h(t_u, t_w)
  (mod 2), where h is the standard Hermitian form. Write [1 + D] = J + S with S alternating over F₂. If 1 = Sy,
  then J + S = S(I + yyᵀS), and det(I + yyᵀS) = 1 + yᵀSy = 1. So rank(J + S) ∈ {rank S, rank S + 1}.
  Since rank S is even, the condition says exactly that the F₂-span of the t_u has symplectic rank at most 8, out
  of 26, and dimension at most 17.
- **Quantum-code form.** Write the points of each line as X, Y, Z. Then t_u is a weight-9 Pauli operator on 13
  qubits, and D_uw is odd exactly when two of them anticommute. So the 156 Paulis generate a group with at most 4
  gauge qubits.
- **Strength (computed).** Three exact local structures with Z₁₃ × Z₃ symmetry were found by integer
  programming. All three have rank₂[1 + D] = 27, so the condition excludes them.
- **What is automatic and what is not.** The incidence counts (36, 8, 108, 72, all ≡ 0 mod 4) force [1 + D]² ≡ 0 (mod 2)
  and (J − C − L)² ≡ 0 (mod 4). They do not force the rank bound.
- **Test.** The F₄ quadratic-residue code [13,7] satisfies the condition: rank 3 over all 5070 weight-9 words.
  But exhaustive search finds no set of 156 of its weight-9 words that is invariant under shift × scalars and has
  the GDD counts.

## 6. What a hypothetical graph is still free to choose

- the GDD at each vertex, subject to §5;
- the adjacency inside Δ(x) (9 hidden dimensions);
- n₄ per line (prisms);
- the triple counts of independent triples;
- the 2-rank and 13-rank of A − 3I.

## 7. The problem in the object's own terms

Fix x. An srg(196,39,2,9) in which N(x) = 13K₃ is exactly a GDD T (as in §2) together with a 30-regular graph Δ
on its 156 blocks satisfying the two conditions below. Diamond-freeness at the other vertices (N(y) = 13K₃ for every
y) is an additional condition.

- for a block u and a point v of N(x): |N_Δ(u) ∩ T(v)| = 2 if u ∋ v, and 9 − [u contains another point of v's
  line] otherwise. Here T(v) is the set of 36 blocks through v.
- for blocks u, w: c_uw + |N_Δ(u) ∩ N_Δ(w)| = 2 if u ~ w, and 9 if not. Here c_uw = |u ∩ w|.

Everything in §§3–5 is a consequence of this system. §5 is the strongest constraint found so far that involves T
alone.

## 7a. Automorphisms (proved) and reductions that are ready to compute

- **Automorphisms (proved, PQ_NONEXISTENCE.md §8.1 item 9).** Every automorphism of prime order has order 2, 3
  or 7, and those of order 7 fix no vertex. So |Aut Γ| = 2^a 3^b 7^c.
  - *The tool is the residual Gram at a fixed vertex x.* M_uw = 9 − 4[u ~ w] − C_uw − L_uw with M_uu = 3. It is
    positive semidefinite of rank 9 (checked exactly) and invariant under the stabiliser of x.
  - *Order 13.* A 9-dimensional rational representation of Z₁₃ is trivial, so the residual vectors are constant
    on orbits. That forces C + L = 6 along each orbit, which contradicts pigeonhole on the 3 point labels.
  - *Order 11.* No vertex of Δ(x) can be fixed, but 11 ∤ 156.
  - *Orders 5 and 7 with a fixed vertex.* The orbit sums χ_Oᵀ M χ_O ≥ 0 fail for every moved vertex (exhaustive
    check), and Δ(x) cannot be fixed pointwise. For order 5, the other line pattern fails because 5 ∤ 156.
  - *Fixed-point-free order 7* is not excluded. The character and local conditions force 21 heptagon orbits
    (7 for each of D = {±1}, {±2}, {±3}) and 7 coclique orbits. The orbit matrix has spectrum 39¹ 3²¹ (−10)⁶.
  - *No Frobenius group of order 21* (proved, `scripts/srg196_f21.py`). No element of order 3 acts on an element
    g of order 7 as g ↦ g². What survives for order 7 is g alone, D₇ or Z₂₁.
  - Earlier remark: the rank condition of §5 alone reduces order 13 to 5 cyclic codes. An integer program over
    them is feasible, but its solution repeats a block. The lattice argument above settles the case outright.
- **The design branch as a distance-regular graph.** Without prisms, the line graph is an antipodal
  distance-regular 13-cover of K₄₉ with intersection array {48,36,1;1,3,48}. Its classes are the antipodal
  fibres. Conversely, a distance-regular line graph forces n₄ = 0.
- **Multipoint spherical bounds** (Liao–Yu arXiv:2609.37901; Liao–Wang–Yu–Cai arXiv:2610.20259).
  - In E₋₁₀, 196 is exactly the 2-point LP bound for the cosines {3/52, −10/39}. So any multipoint bound below
    196 excludes every srg(196,39,2,9).
  - The 3-point level is not below 196: checked in exact arithmetic for degrees up to 40.
  - The 4-point level is the first that can bite. For the diamond-free case it has no free parameters, since all
    4-vertex counts are fixed.

## 8. Already tried, all inconclusive

Spectral and Krein tests; the absolute bound; Calderbank's mod-3 theorem (design branch); the Krein conditions of
the design's coherent configuration; Delsarte LP bounds, including the exact per-class distance distribution; local
lattice and code tests on explicit arrays from generalized Hadamard matrices; abelian point-regular groups in the
design branch (none exist).
