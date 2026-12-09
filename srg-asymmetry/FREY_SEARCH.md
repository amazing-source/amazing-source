# The Frey search: arithmetic objects of a 99-graph

A 99-graph is an srg(99, 14, 1, 2). Its Seidel matrix S = J − I − 2A satisfies S² = 49(I + J) and S**1** = 70·**1**.

This note asks the question behind Fermat's Last Theorem, for the 99-graph. Is there an arithmetic object,
attached to a putative 99-graph, that a classification theorem would force into an empty space?

We listed the objects the graph produces, checked which classification results apply to each, and scanned
recent arXiv papers for new classification theorems. The user asked for this transfer to number theory. That
lifts the exclusion of genus and theta invariants recorded in MOD7_CODE.md §6, for this note only. The theta
linear programs from the owner's earlier work (not in this repository) are cited, not rerun.

## 0. Short answer

- **No Frey object was found.** Every arithmetic object of a 99-graph is of one of three kinds:
  - it is the same for every 99-graph, so it cannot tell existence from non-existence;
  - it lives in a space far too large for any known classification;
  - classifying it would need a Hecke or automorphic computation in rank 99, which is out of reach.
- **The literature scan found nothing.** We read 130,340 arXiv records from 1 Sep to 7 Dec 2026. No paper
  classifies any of these objects tightly enough (§5).
- **The one purely arithmetic condition holds, by an explicit construction** (§4, Theorem 4.3).
  - A 99-graph gives a regular simplex with 100 vertices in Z⁹⁹ and squared edge 98 = 2·7². Equivalently, Z⁹⁹
    contains a copy of 7A₉₉. A 2026 preprint on edge lengths of lattice simplices leaves exactly this integral
    question open.
  - It exists. With A the adjacency matrix of Paley(49), the matrix
    V = [[0, 5·**1**ᵀ, 5·**1**ᵀ], [**1**, 4I + A, A − 3I], [**1**, A − 3I, 4I + A]] satisfies VᵀV = 49(I + J). The same
    formula works in dimension 2p² + 1 whenever p² + 1 = 2β² (p = 7, 41, 239, …).
  - So this condition excludes nothing. Any non-existence proof must use more than VᵀV = 49(I + J): the symmetry
    of S, its zero diagonal, or its ±1 entries.
  - The construction has at least 2⁴⁹·4704 symmetries. For a 99-graph the symmetries of its simplex are exactly
    its automorphisms (Proposition 4.6), and the owner's theorem says there are none. Remark 4.7 places this next
    to Conjecture S.
  - *Correction.* The first version of this note said the 1 + 49 + 49 Paley ansatz has no solution. That search
    used only integer combinations of I, J and the Seidel matrix Q, which misses A = (J − I − Q)/2. The corrected,
    exhaustive search finds 32 solutions, and none of them is a Seidel matrix (F6).
- **Why the difficulty survives the transfer.** Fermat's proof worked because level lowering sent the Frey curve
  to weight 2 and level 2, where there are no cusp forms. Here the levels (7, 63, 77) and weights (22 to 32) are
  fixed by the parameters. The spaces have dimensions 17 to 172, and the theta-series linear programs in the
  owner's earlier work were all feasible. Nothing plays the role of level lowering.

## 1. What a Frey object has to do

In Fermat's case, a solution aⁿ + bⁿ = cⁿ gives an elliptic curve (Frey). Three steps finish the argument:

- the curve is modular (Wiles, Taylor–Wiles);
- its level drops to 2 (Ribet);
- S₂(Γ₀(2)) = 0.

An analogue for the 99-graph needs three things:

- (a) an object attached to every putative 99-graph;
- (b) a theorem that puts its invariant into a finite, explicit list;
- (c) a check that the list is empty, or does not contain the value the graph forces.

Most objects below satisfy (a). They fail at (b): the lists are not finite or not explicit, or they are known
and non-empty.

## 2. Inventory

Notation: g = rank₇ S. It is even, with 26 ≤ g ≤ 44 (CODE99.md Theorems 3.2 and 7.4). C is the mod-7 code
spanned by the rows of S, of dimension g.

| Object | Facts (source) | Depends on the graph? | Classification available? | Verdict |
|---|---|---|---|---|
| Mod-7 code C | self-orthogonal, dim g even, elliptic type (CODE99 Thms 3.1, 3.2) | yes | no: self-orthogonal [99, ≥ 26] codes over F₇ are far out of reach | constraints only; the mod-7 impostor (MOD7_CODE Prop. 3.5) passes every mod-7 test |
| Z/49 code D (rows of S mod 49) | self-dual, type 49^g 7^(99−2g); residue code C, torsion code C^⊥ (MOD7_CODE Rem. 3.7) | yes | no classification of self-dual Z/49 codes of length 99 | its Construction-A lattice is the same for every graph (next row) |
| Canonical lattice Λ_Γ = (1/7)(SZ⁹⁹ + 49Z⁹⁹) | odd unimodular, always ≅ A₉₉^[10] (MOD7_CODE Rem. 3.7; structure in §3) | **no** | trivially classified | sees nothing; the information is in how Z⁹⁹ sits next to it (§3) |
| Eigenlattices L_s, L_r and Λ_s = √63 L_s^*, Λ_r = √77 L_r^* | ranks 44, 54; disc L_s ≅ Z/9 ⊕ (Z/7)^g, disc L_r ≅ Z/11 ⊕ (Z/7)^g (CODE99 Thms 3.1, 3.2) | yes | genera with astronomically many classes | theta series live in large spaces (below); the earlier linear programs were feasible |
| Theta series | θ(Λ_s) ∈ M₂₂(Γ₀(63)), dim 172; level-7 gluings give M₂₆(Γ₀(7)) and M₃₂(Γ₀(7)), dims 17 and 21 | yes | spaces known; values not forced | the earlier work's level-7, cubic, harmonic and Jacobi-form tests were all feasible |
| Hecke data at 7 | Z⁹⁹ and A₉₉^[10] are neighbours at 7, of index 7^g each way, sharing 7A₉₉ (Prop. 3.2) | yes (the position) | no: genus of I₉₉ has mass ≈ 10¹³³⁴ (Siegel main term, F7) | exact reformulation, no classification |
| Regular simplex with edge 7√2 in Z⁹⁹ | necessary condition (Thm 4.1) | no: it exists (Thm 4.3) | settled here; open in the literature | holds, so it excludes nothing |

Two remarks on the first rows.

- **The weight-15 words.** The vectors 4e_v + a_v (row v of A + 4I) lie in C^⊥ (CODE99.md Theorem 4.2(d)). They also lie
  in C ⊕ ⟨**1**⟩, but not in C. Modulo 7, A + 4I ≡ 4(J − S), and C ⊆ **1**^⊥. Only their differences lie in C.
  This matters for any minimum-weight argument on C.
- **The mod-7 impostor.** It is srg(50, 28, 15, 16) beside Paley(49), with no edges between (TWO_PHENOMENA.md),
  and its S² is zero mod 7 but not mod 49. It shows that every object in the first row is blind to existence.
  The objects in rows 2 and 3 do see the difference, but only because they encode S² ≡ 0 (mod 49), which already
  decides existence at 99 (MOD7_CODE.md Theorem 3.1). See F2.

## 3. The canonical lattice and the 7-neighbour picture

**Theorem 3.1** (MOD7_CODE.md Remark 3.7, with the structure made explicit; proved, F1).

For every 99-graph, the lattice Λ_Γ = (1/7)(SZ⁹⁹ + 49Z⁹⁹) is the odd unimodular lattice A₉₉^[10]:

- R = S/7 maps Z⁹⁹ onto a lattice with Gram matrix I + J. That is A₉₉ in a star basis e₀ − e_i.
- A₉₉ has exactly one integral overlattice of index 10, because Z/100 has one subgroup of order 10.
- The glue classes k = 1, …, 9 have minimum norm k(10 − k), which is 9, 16, 21, 24, 25, …. So A₉₉^[10] has no
  vector of norm 1. Its 9900 roots are exactly those of A₉₉.

**Proposition 3.2** (new here; proved). Z⁹⁹ ∩ Λ_Γ = {x ∈ Z⁹⁹ : x mod 7 ∈ C^⊥}. This lattice has index 7^g in
both Z⁹⁹ and Λ_Γ, with quotient (Z/7)^g on each side. So Z⁹⁹ and A₉₉^[10] are Kneser neighbours at 7, and both
contain SZ⁹⁹ ≅ 7A₉₉ (Gram 49(I + J)).

*Proof.*

- Take x ∈ Z⁹⁹. Then x ∈ Λ_Γ exactly when 7x ∈ SZ⁹⁹ + 49Z⁹⁹, that is, when 7x mod 49 lies in D.
- That holds exactly when x mod 7 lies in the torsion code of D. For a self-dual code over Z/49 the torsion code
  is the orthogonal of the residue code, here C^⊥.
- The index in Z⁹⁹ is 7^(dim C) = 7^g. Both lattices are unimodular, so the index in Λ_Γ is the same. ∎

**Proposition 3.3** (reformulation; proved). Fix a star r₁, …, r₉₉ of roots of A₉₉^[10], that is, roots with
Gram matrix I + J. Then a 99-graph or its complement exists if and only if A₉₉^[10] contains 99 mutually
orthogonal vectors f₁, …, f₉₉ of norm 49 with:

- ⟨f_i, r_i⟩ = 0;
- ⟨f_i, r_j⟩ = ⟨f_j, r_i⟩ ∈ {±1} for i ≠ j.

*Proof.*

- Given a graph, take r_j = Re_j and f_i = 7e_i. Then ⟨f_i, r_j⟩ = S_ij.
- Conversely, f_i/7 is an orthonormal basis. Writing r_j = Σ_i S_ij f_i/49 gives S^T S = 49(I + J), with S
  symmetric, zero on the diagonal and ±1 off it.
- So J = S²/49 − I commutes with S, and S**1** = ±70·**1**. The graph A = (J − I − S)/2 is regular of valency 14
  or 84, and the eigenvalue equation makes it srg(99, 14, 1, 2) or its complement.
- All stars are equivalent under S₁₀₀ × {±1} ⊆ Aut A₉₉^[10]. ∎

In Hecke language, a 99-graph is a neighbour step at 7 (of index 7^g) from A₉₉^[10] to Z⁹⁹, of a very special shape. Classifying
such steps would need the classes of the genus of I₉₉. That genus has mass about 10¹³³⁴, while 1/|O(Z⁹⁹)| =
1/(2⁹⁹·99!) ≈ 10⁻¹⁸⁶. Automorphic tools of Chenevier–Lannes type work at small rank and level one. They do not
reach this.

## 4. The pseudo-graph condition: a regular simplex with edge 7√2

Drop the symmetry and the 0/±1 pattern from Proposition 3.3. What is left is a pure lattice question.

**Theorem 4.1** (new here as a package; proved). Let m be a positive integer. The following are equivalent:

- (a) there is an integer 99 × 99 matrix V with V^T V = m²(I + J);
- (b) Z⁹⁹ contains a sublattice isometric to mA₉₉;
- (c) there is a regular 99-simplex with vertices in Z⁹⁹ and squared edge 2m².

If gcd(m, 10) = 1, they are also equivalent to:

- (d) A₉₉^[10] contains 99 mutually orthogonal vectors of norm m²;
- (e) there is a self-dual code of length 99 over Z/m² whose Construction-A lattice (1/m)(D + m²Z⁹⁹) is
  A₉₉^[10].

A 99-graph gives (a) to (e) with m = 7: take V = S.

*Proof.*

- **(a) ⇔ (b) ⇔ (c).** The columns of V are the edges from one vertex.
- **Rational condition.** Only squared edges 2q² can occur: the determinant m^198·100 must be a square, and
  A₉₉ ≅ I₉₉ over Q because 100 is a square.
- **(a) ⇒ (d).** By Lemma 4.2 below, t = V**1**/10 is integral. From V^T V = m²(I + J) one gets
  V V^T = m²I + t t^T.
  - So the rows (v_i, t_i) are mutually orthogonal vectors of norm m² in the Lorentzian lattice I₉₉,₁.
  - They all lie in w^⊥, where w = (**1**, 10) has norm −1.
  - w^⊥ is positive definite and unimodular. Its roots are the 9702 vectors (e_i − e_j, 0) and the 198 vectors
    ±(**1** + e_i, 10), which form A₉₉ with the star r_i = (**1** + e_i, 10). So w^⊥ ≅ A₉₉^[10].
- **(d) ⇒ (a).** Put V_ij = ⟨f_i, r_j⟩, and compute as in Proposition 3.3.
- **(d) ⇔ (e).** This is the usual frame / Construction-A dictionary. ∎

**Lemma 4.2** (divisibility; proved, tested in F4). Suppose V is square of order n with V^T V = m²(I + J),
n + 1 = s², and gcd(m, s) = 1. Then V**1** ≡ 0 modulo every prime ℓ dividing s.

*Proof.*

- Modulo ℓ, I + J has rank n − 1 with kernel ⟨**1**⟩. So rank V ≥ n − 1.
- det V = ±mⁿs ≡ 0 (mod ℓ), so rank V = n − 1.
- The kernel of V is therefore one-dimensional and lies inside the kernel of V^T V, which is ⟨**1**⟩. ∎

For n = 99 this gives V**1** ≡ 0 (mod 10) whenever gcd(m, 10) = 1. So the condition V**1** ≡ 0 (mod 10), which
one might add, is automatic.

**Theorem 4.3** (new; proved, checked in F6 and F8). Let p be odd with p² + 1 = 2β² (p = 1, 7, 41, 239, …) and
put n = 2p² + 1. Let A be the adjacency matrix of any conference graph on p² vertices, that is, an
srg(p², (p² − 1)/2, (p² − 5)/4, (p² − 1)/4) such as Paley(p²). With x = (p + 1)/2 and y = (p − 1)/2, the integer
matrix

    V = [[0, β·1ᵀ, β·1ᵀ], [1, xI + A, A − yI], [1, A − yI, xI + A]]

satisfies VᵀV = p²(I + J). So Zⁿ contains pA_n: the origin and the n columns of V form a regular n-simplex with
squared edge 2p². For p = 7 (β = 5, x = 4, y = 3) this is a regular 99-simplex in Z⁹⁹ with squared edge 98.

*Proof.* Put κ = (p² − 1)/4. The conference graph satisfies A² = κI − A + κJ, and xy = κ, x − y = 1.

- 2(xI + A)(A − yI) = 2(A − κI + A²) = 2κJ.
- (xI + A)² + (A − yI)² = (x² + y²)I + 2A + 2A² = (1 + 4κ)I + 2κJ = p²I + 2κJ.
- So the Gram matrix of the last 2p² columns is β²J + p²I + 2κJ = p²(I + J), because β² + 2κ = p². The
  cross blocks give β²J + 2κJ = p²J in the same way.
- The first column has norm 2p² and meets every other column in x − y + (p² − 1) = p². ∎

By Theorem 4.1 this also gives, for p = 7, an explicit 7-frame in A₉₉^[10] and an explicit self-dual Z/49 code
whose Construction-A lattice is A₉₉^[10]. Here t = V**1**/10 = (49, 5, …, 5).

**Theorem 4.4** (new as far as we know; proved, elementary). Let V be a 99 × 99 matrix with entries in {0, ±1}
and VᵀV = 49(I + J). Then V has exactly one zero in each row and in each column. After permuting columns and
negating rows, V is the Seidel matrix of an srg(99, 14, 1, 2).

So symmetry need not be assumed. A 99-graph exists if and only if Z⁹⁹ contains a regular simplex with squared
edge 98 whose edge vectors from one vertex have all coordinates in {0, ±1}. Theorem 4.3 gives such simplices with
coordinates up to 5.

*Proof.*

- The columns have norm 98, so each column has exactly one zero.
- By Lemma 4.2, t = V**1**/10 is integral, and VVᵀ = 49I + ttᵀ. Row i has at most 99 nonzero entries, so
  49 + t_i² ≤ 99 and t_i² ≤ 49. But Σ t_i² = |V**1**|²/100 = 49·99, so every t_i² = 49. Each row therefore has
  exactly one zero, and row sum ±70.
- A column permutation keeps VᵀV = 49(I + J). Use one to move the zeros to the diagonal, then negate the rows
  with sum −70. Now V = J − I − 2N, where N is a 0/1 matrix with zero diagonal and row sums 14.
- Now VVᵀ = 49(I + J) = VᵀV, and Vᵀ(V**1**) = 4900·**1** gives column sums 70. So N also has column sums 14.
- Expanding VᵀV = 49(I + J) gives 2NᵀN + N + Nᵀ = 24I + 4J. Off the diagonal, N_ij + N_ji = 4 − 2(NᵀN)_ij is
  even, so N_ij = N_ji.
- So N is a 14-regular graph and V is its Seidel matrix. The argument of Proposition 3.3 makes the graph
  srg(99, 14, 1, 2). ∎

The same argument works in dimension 2p² + 1 for every p with p² + 1 = 2β². The exhaustive check at p = 1
(n = 3) is in F8.

What is left is the size of the entries. In the 1 + 49 + 49 ansatz every one of the 32 solutions has largest
entry 5 (F6).

**Remark 4.5** (why Theorem 4.3 is not a graph; checked in F6).

- *One special vertex.* The 49 translations of F₄₉ move every vertex except the first, so the first row is
  constant on each 49-point orbit. Its two constants must solve the averaged (trivial-character) equations. Up
  to order and sign, the only solutions are (5, 5) and (3, 4). A Seidel matrix would need (±1, ±1).
- *That vertex hoards.* Put t = V**1**/10. The total Σ t_i² = 4851 is the same for every solution, and row i
  has norm 49 + t_i².
  - A 99-graph spreads this evenly: t_i² = 49 and norm 98 in every row.
  - Theorem 4.3 has t = (49, 5, …, 5). The special row has norm 2450 and every other row has norm 74.
  - So each of the 98 ordinary rows gives up 24, and the special row collects 98·24 = 2352.
- *Everything else is already small.* Work in the group ring of Z/2 × (Z/7)².
  - For one block, take four lines of AG(2, 7) from four different parallel classes.
  - For the other, take the all-ones vector minus four lines from the other four classes.
  - With the lines in general position, every entry outside the special row lies in {−1, 0, 1, 2}, and the
    diagonal is zero. The many zeros in those rows are where the missing 24 went.
- *Why it cannot be tuned to ±1.* A 99-graph is asymmetric. This is the owner's theorem (the 2026 preprint
  cited after Corollary 1 of FOUR_VERTEX.md); the refereed bound of at most 3 automorphisms already excludes
  the 49 translations.
  - So a graph sits at the opposite extreme from this construction. The construction has at least
    2⁴⁹·4704 ≈ 2.6·10¹⁸ symmetries (Proposition 4.6), and a graph has none.
  - The symmetry is what collapses the equations to a few numbers. Reaching entries ±1 means giving it up
    completely, not adjusting it.
  - WHY_SYMMETRIC.md explains why the ansatz returns more symmetry than it imposes (Proposition 3.1 there). It
    also moves the construction to a certified asymmetric simplex by integral reflections, and shows that no such
    reflection joins two graph simplices (Proposition 5.1 there).

**Proposition 4.6** (symmetries of the simplex; new here; proved, checked in F6). Let V be an integer matrix with
VᵀV = 49(I + J), and let Σ_V ⊂ Z⁹⁹ be its simplex: the origin and the 99 columns of V. A *symmetry* of Σ_V is a
map x ↦ Dx + c, with D a signed permutation matrix and c ∈ Z⁹⁹, that maps Σ_V onto itself.

- (a) If V is the Seidel matrix S of a 99-graph Γ, the symmetries of Σ_S are exactly the permutation matrices of
  the automorphisms of Γ. So the owner's theorem says that Σ_S has no symmetry except the identity.
- (b) For Theorem 4.3 with A = Paley(49), the symmetries of Σ_V include a group (Z/2)⁴⁹ ⋊ AΓL(1, 49) of order
  2⁴⁹·4704 ≈ 2.6·10¹⁸. It is generated by:
  - *49 twin swaps.* For each v ∈ F₄₉, rows (1, v) and (2, v) of V differ only in columns (1, v) and (2, v), by
    ±7, and the same holds for the two columns. So exchanging the coordinates (1, v) and (2, v) is a symmetry,
    independently for each v.
  - *Aut(Paley(49))*, of order 2352, acting on both halves at once.
  - *One more map*, x ↦ Dx + v₀. Here v₀ = (0, 1, …, 1) is the first column, and D multiplies F₄₉ by a non-square
    and negates both halves. It exchanges the origin with the vertex v₀.

*Proof of (a).* Let f(x) = Dx + c be a symmetry. Then c = f(0) is a vertex.
- Suppose c = v_k ≠ 0. Then 98 columns v_j go to vertices v_i with i ≠ k, and Dv_j = v_i − v_k. The left side has
  entries in {0, ±1}. The right side is an edge vector of squared length 98, with entries ±1 in rows i and k and
  entries in {0, ±2} elsewhere, so it has 24 entries ±2. This is a contradiction, so c = 0.
- Now D permutes the columns: DS = SΠ for a permutation matrix Π. The zeros of DS and SΠ sit in the same places,
  so D = EΠ with E diagonal ±1, and EΠSΠᵀ = S. Row sums give 70E**1** = 70·**1**, so E = I and Π is an
  automorphism. Conversely every automorphism gives a symmetry with c = 0. ∎

*Proof of (b).* F6 checks each generator on the 100 vertices, the orders 2352 and 4704 of the groups they induce
on F₄₉, and two controls that are not symmetries. The twin swaps commute, have disjoint supports, act trivially on
F₄₉ and are permuted by the other generators, which gives the order. ∎

- Modulo 7 the rows (1, v) and (2, v) coincide, since x + y = 7. The mod-7 code of V has dimension 16, below the
  window 26 ≤ g ≤ 44 that the code of a 99-graph must satisfy (CODE99.md).
- *Correction.* Remark 4.5 first said the construction has 98 symmetries. That counted only the 49 translations
  and the swap of the two halves.

**Remark 4.7** (how this meets Conjecture S).
- The question that starts FOUR_VERTEX.md asks whether the 4-vertex condition forces a non-trivial automorphism.
  The answer is no. The bent-function graph of its §9 is asymmetric, and it hides from its binary code: PAut(C₂)
  is at least 162 times larger than Aut(Γ), so 2 is a gap prime.
- Conjecture S (FOUR_VERTEX.md §9.11) adds rigidity at every prime, which removes that hiding place.
- A 99-graph satisfies both hypotheses. λ = 1 gives the condition. Its only free prime is 7, where Theorem 9.12 of
  FOUR_VERTEX.md gives rigidity (L = 4 > μ = 2), and CODE99.md Corollary 2.3 gives Aut(Γ) = PAut(C) exactly. With
  the owner's theorem, a 99-graph would be a counterexample. So Conjecture S at (99, 14, 1, 2) is equivalent to
  the non-existence of the 99-graph (FOUR_VERTEX.md, "Is Conjecture S provable?").
- In the language of this section, by Theorem 4.4 and Proposition 4.6(a), a 99-graph is a simplex with coordinates
  0, ±1 whose symmetries are the graph's automorphisms. The owner's theorem says it has none, and Conjecture S
  says it has one.
- Theorem 4.3 is the opposite extreme: coordinates up to 5 and at least 2⁴⁹·4704 symmetries. Its symmetry creates
  the special vertex (Remark 4.5) and the twin pairs, and a graph has neither. Every row of a Seidel matrix has
  norm 98, and any two rows differ in 26 places.

**What is known for n = 99** (F1, F3, F5, F6, F7).

| m | squared edge | status |
|---|---|---|
| 1 | 2 | impossible: Z⁹⁹ would be the index-10 overlattice of A₉₉, which has no norm-1 vector (F1) |
| 3 | 18 | open; the heuristic count is 10⁻³⁷⁴ |
| 5 | 50 | exists: a Paley II Hadamard matrix of order 100 gives a symmetric 2-(99, 50, 25) design N with N^T N = 25(I + J) (F3) |
| 7 | 98 | exists (Theorem 4.3, from Paley(49)); also implied by a 99-graph; the heuristic count is 10⁵⁰⁹ |

- **Literature.** Schoenberg (1937) showed that Z^d contains regular d-simplices exactly in three cases:
  - d even and d + 1 a square;
  - d ≡ 3 (mod 4);
  - d ≡ 1 (mod 4) and d + 1 a sum of two squares.

  The 2026 preprints arXiv:2605.12268 and arXiv:2611.14845 determine the squared edges up to rational squares.
  For d = 99 the answer is the class 2(Q^×)², which contains both 50 and 98. The first says explicitly that the
  exact integral classification "requires additional arithmetic within each square class, which we do not
  pursue here". As far as we found, whether 98 is a squared edge in Z⁹⁹ was open. Theorem 4.3 settles it: it is.
- **The heuristic (F7).** It counts the expected number of copies of Z⁹⁹ among the unimodular overlattices of
  mA₉₉. Take the number of such overlattices (Lagrangians modulo m², exact). Divide by the Siegel main term of
  the mass of the genus of I₉₉ and by |O(Z⁹⁹)|. This is an order-of-magnitude estimate, not a theorem.
  - It gives 10⁻¹⁵²⁰ at m = 1, where the true answer is 0.
  - It gives 10⁻³⁷⁴ at m = 3 and 10⁵⁰⁹ at m = 7.
  - For a prime m ≠ 2, 5 the overlattice count is about m^2401 (the largest term, k = 49, has exponent k(98 − k) = 49²),
    so the estimate is about m^2401/10^1520 and crosses 1 near m ≈ 4.3.
  - m = 5 is outside the formula's range, because 5 divides 100. A copy does exist there (F3), on the side of
    the threshold the estimate predicts. At m = 7 a copy exists (Theorem 4.3), as predicted.
- **Exact searches (F5, F6).**
  - *Regular groups.* No V with V^T V = 49(I + J) is invariant under a regular action of a group of order 99.
    Both such groups are abelian, Z/99 and (Z/3)² × Z/11. The proof is a complete Fourier classification. The
    trivial character forces aug(V) = 7(H − 1) on the Z/11 quotient. Each nontrivial character value is an
    element X of a cyclotomic group ring with X X* = 49. There are 330 of these over Z[ω] and 990 over Z[ζ₉],
    classified by the primes over 7, which stay prime up the tower. Integrality at 3 then leaves no solution;
    meet-in-the-middle over 330⁴ choices for (Z/3)² × Z/11. The same code finds solutions of V V* = 49 (control).
  - *The 1 + 49 + 49 ansatz.* Split 99 = 1 + 49 + 49 and take the blocks in the Bose–Mesner algebra of
    Paley(49). Its integer matrices are exactly x₀I + x₁A + x₂B, with B the complement of A. Column norms force
    |x₁|, |x₂| ≤ 2 and |x₀| ≤ 9, so the search is exhaustive.
    - It finds 32 solutions of VᵀV = 49(I + J), Theorem 4.3 among them.
    - None of them is a Seidel matrix. This agrees with Behbahani–Lam: a 99-graph has no automorphism of order 7.
    - The control, target 49I, has 80 solutions.
  - *Correction.* The first version of this note reported no solution for this ansatz. That search allowed only
    integer combinations aI + bJ + cQ, with Q the Seidel matrix of Paley(49). This misses A = (J − I − Q)/2 and
    every block of Theorem 4.3; for instance 4I + A = (7/2)I + (1/2)J − (1/2)Q.
- **Why this is not a Frey object.** The condition holds (Theorem 4.3), so it excludes nothing. Every
  consequence (a) to (e) of Theorem 4.1 is satisfiable. A non-existence proof has to use the symmetry of S, its
  zero diagonal or its ±1 entries.

## 5. The literature scan (1 Sep to 7 Dec 2026)

**Method.** We scored all 130,340 arXiv records of the period by keyword and ran about 40 topic searches. About
1,100 titles were sorted by hand and about 155 abstracts read. We looked for (a) a classification that applies
and forces an empty space, (b) templates, and (c) near misses.

**Result.** Nothing qualifies as (a). The ranked candidates follow. The verdicts are based on abstracts.

- **arXiv:2609.08319** (Lean proof of the nonexistence of srg(266, 45, 0, 9)). Template (b).
  - Method: a rank-12 Gram lattice is glued into an even unimodular lattice of rank 24. Harmonic theta
    identities fix the root system, and moment arguments exclude every complement.
  - Why it does not transfer: for the 99-graph the informative eigenspaces have rank 30 or more, where no such
    classification exists. The small ones (ranks 6 and 7 in the second subconstituent) are fixed by the 7K₂
    neighbourhood.
- **arXiv:2611.17678** (no quasi-symmetric 2-(33, 15, 35) design, via the ternary code of its blocks). Template
  (b) for C. Classifying self-orthogonal [99, ≥ 26] codes over F₇ is out of reach.
- **arXiv:2610.22299** (an induced-subgraph paradigm for strongly regular graphs). It generalizes the known
  independence-number bound for srg(99, 14, 1, 2). Template (b), counting only.
- Near misses (c):
  - **arXiv:2609.36725** (tight 5-designs). It needs m even, and angle 1/7 is m = 3.
  - **arXiv:2611.34855** (equiangular lines in dimensions 18 to 20, and fixed-angle bounds). The 99 lines at angle
    1/7 in R⁴⁵ given by 7I + S lie outside every proven range.
  - **arXiv:2610.26697** (Eisenstein series and Kneser neighbours). Only the Eisenstein part, that is, neighbour
    counts.
  - **arXiv:2609.16750** (Hecke eigensystems mod 7² at level one). A theta series is not an eigenform, and our
    levels are 7, 63, 77.
  - **arXiv:2609.10328** (positivity in the automorphic Hermite–Minkowski theorem). Level one and small weight
    only.
  - **arXiv:2610.41545** (self-orthogonal designs). The closed-neighbourhood supports are not a 2-design:
    adjacent pairs lie in 3 of them, non-adjacent pairs in 2.
  - **arXiv:2611.34787** (isometries of discriminant forms). Trivial here, since R acts as ±1 on the
    eigenlattices.
  - **arXiv:2610.16266** (a spanning subgraph of the 99-graph). It follows from the parameters.
  - Also:
    - 2611.24153 (cyclic self-dual codes over Z/p² and their Construction-A lattices): a construction method,
      not a classification;
    - 2610.39908 (low-rank zero-diagonal matrices over F_p with three prescribed off-diagonal values): an
      existence result, with no bearing on g;
    - 2610.30809 (determinant congruences mod 8 for binary codes): binary only;
    - 2609.25086 and 2609.27550 (a unique extremal rank-26 lattice; definite Albert algebras): uniqueness
      results that need a genus with very few classes.
- A separate search found **arXiv:2605.12268** and **arXiv:2611.14845** on edge lengths of regular simplices
  (§4).

## 6. What would change the picture

- **Not the simplex.** Theorem 4.3 shows that 98 is a squared edge in Z⁹⁹, so this route is closed.
- **A classification of 7-frames in A₉₉^[10] with a symmetric 0/±1 pattern against a star** (Proposition 3.3).
  This is the problem itself in other clothes.
- **A new attached object with a small invariant space.** For example, a level-lowering phenomenon that moves
  a theta series of the eigenlattices into a space of tiny dimension. We know of no mechanism that would do
  this. The levels and weights are fixed by the parameters, and the spaces we can name are large (F7).

## 7. What is new here and what is cited

- **Cited.**
  - MOD7_CODE.md: Theorem 3.1, Proposition 3.5, Remarks 3.6 and 3.7. Remark 3.7 has the self-dual Z/49 code and
    Λ_Γ ≅ A₉₉^[10].
  - CODE99.md: Theorems 3.1, 3.2 and 7.4.
  - TWO_PHENOMENA.md: the impostor as srg(50, 28, 15, 16) beside Paley(49).
  - Classical: glue theory for A_n, Construction A and the mass formula (Conway–Sloane); Kneser neighbours; the
    Paley II Hadamard construction; Schoenberg's theorem on lattice simplices; Behbahani–Lam (2011) on
    automorphisms of a 99-graph.
  - The preprints listed in §4 and §5.
- **New here, as far as we know.**
  - Proposition 3.2: Z⁹⁹ and A₉₉^[10] as 7^g-neighbours through C^⊥.
  - Proposition 3.3: the frame reformulation.
  - Theorem 4.1 and Lemma 4.2: the pseudo-graph equivalences, the Lorentzian model w^⊥ ≅ A₉₉^[10], and
    automatic divisibility.
  - Theorem 4.3: an explicit regular simplex with squared edge 2p² in Z^(2p²+1) whenever p² + 1 = 2β², built
    from any conference graph on p² vertices. For p = 7 it settles the case the 2026 simplex papers leave open.
  - Theorem 4.4: a solution with entries in {0, ±1} is automatically a 99-graph. Symmetry and the position of
    the zeros are forced, so the problem is exactly the size of the entries.
  - Proposition 4.6: the symmetries of a 99-graph's simplex are its automorphisms, and Theorem 4.3 has at least
    2⁴⁹·4704 of them. Why the symmetry is there, and how to remove it, is in WHY_SYMMETRIC.md.
  - The exhaustive classification F5 (no solution with a regular group of order 99), and the exhaustive search F6
    (32 solutions, none of them a Seidel matrix).
  - The heuristic counts.
  - The class minima k(10 − k), which make "no norm-1 vector, exactly the A₉₉ roots" explicit.
  - The inventory and the scan.

## Reproduce

    python3 -I scripts/frey_objects.py     # F1-F8, about 6 s

The output is in `results/frey/frey_objects.txt`.

- All arithmetic is exact: Python integers and fractions, and numpy int64 with entries far below overflow.
- Every check prints PASS or FAIL, positive and negative controls included. The script exits with status 1 on
  any FAIL.
- Lines marked INFO are dimension counts and the heuristic estimate. They are not checks.

## Sources

J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, ch. 4 (A_n and its glue), ch. 7
(Construction A), ch. 16 (mass formula). I. J. Schoenberg, *Regular simplices and quadratic forms*, J. London
Math. Soc. 12 (1937). arXiv:2605.12268, *Squared edge lengths of regular simplices with rational vertices*.
arXiv:2611.14845, *Equilateral simplices over general fields*. M. Behbahani, C. Lam, *Strongly regular graphs
with non-trivial automorphisms*, Discrete Math. 311 (2011). The arXiv papers listed in §5. CODE99.md,
MOD7_CODE.md and TWO_PHENOMENA.md in this directory.
