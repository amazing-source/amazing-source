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
- **One purely arithmetic condition could, in principle, fail** (§4).
  - A 99-graph gives a regular simplex with 100 vertices in Z⁹⁹ and squared edge 98 = 2·7². Equivalently, Z⁹⁹
    contains a copy of 7A₉₉.
  - Whether such a simplex exists is open. A 2026 preprint on edge lengths of lattice simplices leaves exactly
    this integral question open.
  - We prove that no such simplex is invariant under a regular group of order 99. A heuristic count predicts
    about 10⁵⁰⁹ copies, so failure is very unlikely.
  - If it did fail, no 99-graph would exist. Proving failure would be a statement about one lattice class among
    roughly 10¹³³⁴ in its genus. That is the kind of statement no current method reaches.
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
| Regular simplex with edge 7√2 in Z⁹⁹ | necessary condition (Thm 4.1) | yes | integral question open in the literature | the only test that could fail outright; expected to hold |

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

**What is known for n = 99** (F1, F3, F5, F6, F7).

| m | squared edge | status |
|---|---|---|
| 1 | 2 | impossible: Z⁹⁹ would be the index-10 overlattice of A₉₉, which has no norm-1 vector (F1) |
| 3 | 18 | open; the heuristic count is 10⁻³⁷⁴ |
| 5 | 50 | exists: a Paley II Hadamard matrix of order 100 gives a symmetric 2-(99, 50, 25) design N with N^T N = 25(I + J) (F3) |
| 7 | 98 | open; implied by a 99-graph; the heuristic count is 10⁵⁰⁹ |

- **Literature.** Schoenberg (1937) showed that Z^d contains regular d-simplices exactly in three cases:
  - d even and d + 1 a square;
  - d ≡ 3 (mod 4);
  - d ≡ 1 (mod 4) and d + 1 a sum of two squares.

  The 2026 preprints arXiv:2605.12268 and arXiv:2611.14845 determine the squared edges up to rational squares.
  For d = 99 the answer is the class 2(Q^×)², which contains both 50 and 98. The first says explicitly that the
  exact integral classification "requires additional arithmetic within each square class, which we do not
  pursue here". So, as far as we found, whether 98 is a squared edge in Z⁹⁹ is open. A 99-graph would settle it.
- **The heuristic (F7).** It counts the expected number of copies of Z⁹⁹ among the unimodular overlattices of
  mA₉₉. Take the number of such overlattices (Lagrangians modulo m², exact). Divide by the Siegel main term of
  the mass of the genus of I₉₉ and by |O(Z⁹⁹)|. This is an order-of-magnitude estimate, not a theorem.
  - It gives 10⁻¹⁵²⁰ at m = 1, where the true answer is 0.
  - It gives 10⁻³⁷⁴ at m = 3 and 10⁵⁰⁹ at m = 7.
  - For a prime m ≠ 2, 5 the overlattice count is about m^2401 (the largest term, k = 49, has exponent k(98 − k) = 49²),
    so the estimate is about m^2401/10^1520 and crosses 1 near m ≈ 4.3.
  - m = 5 is outside the formula's range, because 5 divides 100. A copy does exist there (F3), on the side of
    the threshold the estimate predicts.
- **Exact negative searches (F5, F6).**
  - *Regular groups.* No V with V^T V = 49(I + J) is invariant under a regular action of a group of order 99.
    Both such groups are abelian, Z/99 and (Z/3)² × Z/11. The proof is a complete Fourier classification. The
    trivial character forces aug(V) = 7(H − 1) on the Z/11 quotient. Each nontrivial character value is an
    element X of a cyclotomic group ring with X X* = 49. There are 330 of these over Z[ω] and 990 over Z[ζ₉],
    classified by the primes over 7, which stay prime up the tower. Integrality at 3 then leaves no solution;
    meet-in-the-middle over 330⁴ choices for (Z/3)² × Z/11. The same code finds solutions of V V* = 49 (control).
  - *Paley ansatz.* Split 99 = 1 + 49 + 49 with blocks in the Paley algebra ⟨I, J, Q⟩ of F₄₉. This ansatz has
    48 admissible column blocks and no solution. The coefficient ranges are forced, so the search is exhaustive.
    The control, target 49I, has solutions.
- **Why this is not a Frey object.** The condition is necessary and is expected to hold, so it most likely
  excludes nothing. Even if it fails, proving that is a class-number statement about Z⁹⁹ inside the genus of
  I₉₉, the kind of statement no current method reaches.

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

- **A proof that 98 is not a squared edge of a regular simplex in Z⁹⁹.** That would exclude the 99-graph. The
  heuristic says it is false. A proof would also need tools for single classes in huge genera.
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
    Paley II Hadamard construction; Schoenberg's theorem on lattice simplices.
  - The preprints listed in §4 and §5.
- **New here, as far as we know.**
  - Proposition 3.2: Z⁹⁹ and A₉₉^[10] as 7^g-neighbours through C^⊥.
  - Proposition 3.3: the frame reformulation.
  - Theorem 4.1 and Lemma 4.2: the pseudo-graph equivalences, the Lorentzian model w^⊥ ≅ A₉₉^[10], and
    automatic divisibility.
  - The observation that a 99-graph would decide a case the 2026 simplex papers leave open.
  - The exhaustive negative results F5 and F6.
  - The heuristic counts.
  - The class minima k(10 − k), which make "no norm-1 vector, exactly the A₉₉ roots" explicit.
  - The inventory and the scan.

## Reproduce

    python3 -I scripts/frey_objects.py     # F1-F7, about 2 s

The output is in `results/frey/frey_objects.txt`.

- All arithmetic is exact: Python integers and fractions, and numpy int64 with entries far below overflow.
- Every check prints PASS or FAIL, positive and negative controls included. The script exits with status 1 on
  any FAIL.
- Lines marked INFO are dimension counts and the heuristic estimate. They are not checks.

## Sources

J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, ch. 4 (A_n and its glue), ch. 7
(Construction A), ch. 16 (mass formula). I. J. Schoenberg, *Regular simplices and quadratic forms*, J. London
Math. Soc. 12 (1937). arXiv:2605.12268, *Squared edge lengths of regular simplices with rational vertices*.
arXiv:2611.14845, *Equilateral simplices over general fields*. The arXiv papers listed in §5. CODE99.md,
MOD7_CODE.md and TWO_PHENOMENA.md in this directory.
