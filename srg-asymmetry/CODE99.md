# The GF(7) code of a putative Conway 99-graph

Working notes, 30 November 2026. They continue FOUR_VERTEX.md §9.10–9.13.

**The question** (found in discussion). Let C be a self-orthogonal linear code over GF(7) of length 99
and dimension at most 44. Its *distinguished codewords* have exactly one 0, fourteen entries 4 and
eighty-four entries 3. For each coordinate i, W_i is a family of distinguished codewords whose 0 is
at i. The *fractional reconstruction theorem* says: if probability distributions on the W_i can be
chosen so that every coordinate receives fourteen 4's in expectation, the distributions are point
masses and the chosen codewords come from an srg(99,14,1,2). Does such a code exist?

**Short answer.**

1. **Not resolved.** A code with a balanced choice exists if and only if an srg(99,14,1,2) exists
   (§1–§2). The investigation produced the following.
2. **The code is the Seidel code modulo 7** (§1). The distinguished codewords are 3 times the rows of
   the Seidel matrix S = J − I − 2A, and S² = 49(I + J).
3. **Uniqueness and symmetry from convexity** (§2). The balanced fractional choices in a fixed
   self-orthogonal code form a convex set all of whose points are integral. So there is at most one.
   Consequences:
   - a self-orthogonal code contains the codewords of at most one 99-graph;
   - every coordinate permutation preserving such a code is an automorphism of the graph;
   - a G-invariant code yields a G-invariant graph.
4. **Intrinsic description** (§3). Let L_r and L_s be the integral eigenlattices. Then:
   - C is the intersection of their reductions modulo 7;
   - dim C = g is the 7-adic valuation of det L_s and of det L_r;
   - disc L_s ≅ Z/9 ⊕ (Z/7)^g and disc L_r ≅ Z/11 ⊕ (Z/7)^g;
   - g is even (Milgram's formula), and the quadratic space carrying the code is elliptic.
5. **An equivalent finite-geometry problem** (§4): 99 isotropic points of an elliptic orthogonal
   space over GF(7), with pairwise products ±1 and vanishing frame operator. Every closed
   neighbourhood spans a non-degenerate 14-space, and every vertex at distance 2 projects onto it with
   norm 2.
6. **The dimension of the code** (§4, §7, §10): **34 ≤ g ≤ 42**. Exact searches first excluded g ≤ 20
   (Theorem 4.3). The structural argument of §7 supersedes them (Theorem 7.4):
   - the twelve residuals of every star need at least 11 dimensions;
   - parity then gives g ≥ 26;
   - if g = 26, every line-to-line transport in the graph is odd.

   Two stars on one line need at least 14 dimensions together, by an exhaustive search over all transport
   types. Every configuration of rank at most 16 would force so many relations across its two stars that some
   vertex of the μ-skeleton has no admissible neighbours. So g ≥ 32 (Theorem 10.2).

   The same holds for the configurations of rank at most 18, about 3·10⁶ of them. The few the filter leaves are
   excluded by rigidity: when a pair's rank equals the residual dimension, every other residual is fixed by its
   adjacencies, and their products are over-determined. So g ≥ 34 (Corollary 10.3, Theorem 10.8).

   g ≤ 44 is the opposite bound, and Milgram's formula excludes g = 44 (Theorem 10.1).
7. **Golay and Berlekamp–van Lint–Seidel** (§5). The λ = 1, μ = 2 family has n = 1 + 2N², with N the
   number of lines per point.
   - The two members that exist (N = 2 and N = 11) are coset graphs of perfect ternary codes, because
     their n is a power of 3.
   - For N = 7, 56 and 497 (the open members), n is not a power of 3, so no perfect code and no
     coset graph exists.
   - The 99-graph is the only member whose free prime equals N.
   - Its code would be of a new kind: not an ideal of any group algebra, and not duadic.
8. **Why the constructions failed** (§7). Each edge ux carries a *transport*: a correspondence between
   the lines at u and the lines at x, with a cycle type.
   - A star's residual rank is 11 − 2e, where e counts the even cycles of the transport.
   - In isolation a star fits in small dimension only as a minimum-rank star (line pairings, rank 5)
     whose residuals are equal in pairs. That needs exact linear relations among the residuals.
   - The μ = 2 structure around every star forbids those relations: none exist for any transport type
     except line pairings, and at most two there.
   - So low rank is debt, not economy: every even cycle costs an isotropic plane. One star needs 11
     dimensions, and the ladder m ≤ 8 never had a chance.
9. **A twisted Golay mechanism, and a near miss** (§8).
   - The Golay construction is "flat universal cover plus perfect code". A 99-graph cannot be flat.
   - The direct twisted generalisation is a uniform rule: one labelled 4-cycle pattern at every vertex,
     that is, a group W = ⟨g₀, …, g₆ | g_i³, 21 four-cycle relators⟩.
   - Every such rule with cyclic symmetry either stays flat or collapses (|W| = 1 or 3), with one
     exception: |W| = 147.
   - The exception is a twisted geometry G₁₄₇ = Cay(F₇² ⋊ C₃, parabola · s), found here. It has 147
     vertices, λ = 1 and μ = 2, and up to radius 2 it is indistinguishable from a 99-graph, but it
     closes at diameter 3.
   - So twisting shrinks the closed geometry (2187 → 147 → 99), and a 99-graph would need an
     inhomogeneous twist: its labelled local pattern must vary from vertex to vertex.
10. **Relations among the residuals of two stars** (§10). A linear relation among residuals is a
    dual codeword supported on the closed neighbourhood and the stars. For the two stars on a line its
    equations and the joint μ-skeleton are explicit, and they are checked on the real srg(243,22,1,2).
    If a line with no line-pairing star carries no relation across its two stars, then g ≥ 36. Three
    stars without relations would need g ≥ 45. So a 99-graph needs such relations; whether the local
    structure allows them is open.
11. **Levers tested for g ≥ 36** (§10, end). Sixteen exploratory searches; none reaches g ≥ 36.
    - A divisibility-against-size ("better integer") argument cannot work: g is invisible at the archimedean place.
    - Every eigenvector of an induced subgraph is an eigenvector of the graph. So a line plus one star must carry one
      extra exact eigenvector, and two lines must carry ten.
    - At g ≥ 38, deciding a single line already defeats exhaustive search.

Status labels as in FOUR_VERTEX.md: **proved**, **observed** (computation), **cited**.

---

## 1. The code is the Seidel code modulo 7

Let Γ be an srg(99,14,1,2) with adjacency A. Its eigenvalues are k = 14, r = 3 (multiplicity 54) and
s = −4 (multiplicity 44), and r − s = 7.

**Lemma 1.1** (proved). A − 3I + 3J ≡ 3S (mod 7), where S = J − I − 2A. Row v of 3S has 0 at v, 4 on the
neighbours of v and 3 elsewhere: exactly a distinguished codeword.

*Proof.* 3S = 3J − 3I − 6A ≡ 3J − 3I + A. ∎

**Lemma 1.2** (proved). S² = 49(I + J). Conversely, let S be symmetric with zero diagonal and entries ±1
off it. If S² = 49(I + J), then S is the Seidel matrix of an srg(99,14,1,2) or of its complement.

*Proof.* S has eigenvalues 70 (on j), −1 − 2r = −7 (multiplicity 54) and −1 − 2s = 7 (multiplicity 44).
Conversely, S commutes with S² and hence with J. So Sj = cj with c² = 4900, and c = 70 or −70 gives
k = 14 or 84; on j^⊥, S has eigenvalues ±7. ∎

So the code generated by the distinguished codewords of a 99-graph is C_Γ = rowspace(S) over GF(7). It
is self-orthogonal because S² ≡ 0 (mod 7). Also C_Γ ⊕ ⟨j⟩ = rowspace(A + 4I), because j ∈ C_Γ^⊥ and
j·j = 99 ≢ 0.

## 2. The fractional reconstruction theorem: audit, uniqueness, symmetry

**Theorem 2.1** (found in discussion; audited). Let C be self-orthogonal over GF(7) of length 99. For
each coordinate i, let π_i be a probability distribution on a set W_i of distinguished codewords with
0 at i, independent across i. For a codeword w, let B_w be the set of its 4-positions, and put
X_ij = Pr(j ∈ B_w). If every column of X sums to 14, then every π_i is a point mass and the sets B_w
are the neighbourhoods of an srg(99,14,1,2).

*Proof.*
- Write w = 3j + b + 4e_i with b the indicator of B_w. For w ∈ W_i and w′ ∈ W_l with i ≠ l, expanding
  w·w′ ≡ 0 gives

        |B_w ∩ B_w′| ≡ 2 + 3a (mod 7),    a = [l ∈ B_w] + [i ∈ B_w′] ∈ {0, 1, 2}.

  (The constant is 957 ≡ 5 and 9 ≡ 2.)
- So |B_w ∩ B_w′| ≥ L(a) with L(0) = 2, L(1) = 5 and L(2) = 1. Also L(a) ≥ 2 − a/2, with equality only
  for a ∈ {0, 2} and |B_w ∩ B_w′| = L(a).
- Average over π_i × π_l, using independence: (XXᵀ)_il ≥ 2 − (X_il + X_li)/2.
- Sum over l ≠ i. Since the columns sum to 14 and X_ii = 0, the left side is
  Σ_j X_ij(14 − X_ij) = 196 − Σ_j X_ij². The right side is 196 − 14 = 182.
- Hence Σ_j X_ij² ≤ 14 = Σ_j X_ij, which forces X_ij ∈ {0, 1}. Equality throughout gives a ∈ {0, 2}
  (the choice is symmetric) and |B ∩ B′| = 1 or 2 according to adjacency. ∎

Independence across coordinates is used. The theorem is then an integrality statement about the
convex set of row-wise mixtures with balanced columns.

**Corollary 2.2** (proved; uniqueness). For a fixed self-orthogonal code C, the balanced fractional
choices form a convex set whose points are all integral. So the set is empty or a single point.
Equivalently: if Γ and Γ′ are 99-graphs and C_Γ + C_Γ′ is self-orthogonal, then Γ = Γ′.

This strengthens FOUR_VERTEX.md Theorem 9.12 (graphs with the same code coincide) to graphs whose codes
lie in one self-orthogonal code.

**Corollary 2.3** (proved; symmetry). Suppose C is self-orthogonal and has a balanced choice, giving
Γ. Then every coordinate permutation preserving C preserves Γ: PAut(C) ≤ Aut(Γ). For C = C_Γ equality
holds. In particular:
- a G-invariant self-orthogonal code with a balanced choice gives a G-invariant 99-graph;
- the averaged choice is balanced and therefore the unique one;
- searching G-invariant codes is the same as searching G-invariant graphs;
- a 99-graph is asymmetric exactly when its code is.

*Proof.* A permutation preserving C maps balanced choices to balanced choices; apply Corollary 2.2.
Aut(Γ) preserves C_Γ. ∎

**Can coding identities force balance, or forbid it?**
- In the model of §4 the choice is symmetric (S is a Gram matrix), so balance is automatic. The
  theorem then needs only isotropy, products ±1, fourteen values −1 per point, and a vanishing frame
  operator.
- For a code with large families W_i, balance is a transportation (b-matching) condition. It
  concerns which coordinates carry the 4's, which weight enumerators do not record.
- Infeasibility has a Farkas certificate: some y ∈ R^99 with
  Σ_i min_{w∈W_i} Σ_{j∈B_w} y_j > 14·Σ_j y_j. But a balanced choice exists exactly when a 99-graph
  does, so a certificate valid for every code is a non-existence proof.
- The exact searches of Theorem 4.3 are finite certificates of this kind for small dimensions: each
  excluded dimension is a proof that no code of that dimension carries a balanced choice.

## 3. Intrinsic description: the 7-glue of the eigenlattices

Let L_r = ker(A − 3I) ∩ Z^99 (rank 54), L_s = ker(A + 4I) ∩ Z^99 (rank 44) and L_j = Zj. Write red(L)
for the image of L in GF(7)^99, and g = dim C_Γ.

**Theorem 3.1** (proved).

(a) disc L_s ≅ Z/9 ⊕ (Z/7)^g and disc L_r ≅ Z/11 ⊕ (Z/7)^g. So det L_s = 9·7^g, det L_r = 11·7^g, and
    g ≤ 44.

(b) C_Γ = red(L_r) ∩ red(L_s), and C_Γ^⊥ = red(L_r) + red(L_s) + ⟨j⟩. Moreover
    C_Γ^⊥/C_Γ ≅ (red L_r / C_Γ) ⊥ (red L_s / C_Γ) ⊥ ⟨j⟩.

*Proof.*
- (a) The projections are P_r = (44I + 11A − 2J)/77, P_s = (A − 3I)(A − 14I)/126 and P_j = J/99. Their
  denominators bound the exponents of the discriminant groups. Z^99 is unimodular, so the glue group
  Z^99/(L_r ⊕ L_s ⊕ L_j) is an isotropic subgroup of the sum of the discriminant groups, of order the
  square root of their product, surjecting onto each. Prime by prime:
  - at 2 only L_s could contribute, so there is nothing;
  - at 3 the glue identifies the 3-part of disc L_s with that of disc L_j = Z/99;
  - at 7 it identifies the 7-parts of disc L_r and disc L_s;
  - at 11 it identifies disc L_r with the 11-part of disc L_j.
- The 7-part has rank g because S ≡ 14P_s ≡ −14P_r (mod 7), using S = 14P_s − 7I + 77P_j. The image of
  14P_s modulo 7 is disc L_s ⊗ F_7.
- (b) The same congruences put C_Γ inside red L_s and inside red L_r. The full-rank sublattice
  L_r ⊕ L_s ⊕ L_j has index 7^g locally at 7. So red L_r + red L_s + ⟨j⟩ has dimension 99 − g,
  red L_r + red L_s has dimension 98 − g, and the intersection has dimension 54 + 44 − (98 − g) = g. ∎

*Check* (`scripts/code99_lattice_check.py`):
- Petersen graph at 3: g = 4, det L_s = 5·3⁴, det L_r = 2·3⁴, and the code is the intersection.
- The ten srg(26,10,3,4) at 5: g = 9, 11 or 12, with det L_s = 13·5^g, det L_r = 2·5^g and the code the
  intersection, in every case.

**Theorem 3.2** (proved; parity and type). g is even. Moreover g ≡ 2 (mod 4) if and only if δ = +1,
where δ is the Legendre symbol modulo 7 of the determinant of the 7-adic unimodular part of L_s. The
quadratic space carrying the code (§4) is elliptic for both residues of g mod 4.

*Proof.*
- Λ_s = √63·L_s^* is an even lattice with Gram matrix 27I − 9A + J on the 99 projected basis vectors.
  Its discriminant group is (Z/9)^43 ⊕ (Z/7)^{44−g}, by the Smith form of L_s^*/L_s.
- Each Z/9 factor has Gauss sum 1. The 7-part has Gauss sum δ·i^{44−g} (7 ≡ 3 mod 4, and (2/7) = 1).
- Milgram's formula for signature 44 gives δ·i^{44−g} = e^{2πi·44/8} = −1. So 44 − g is even, and
  g ≡ 2 (mod 4) ⟺ δ = 1.
- The lattice Λ_r = √77·L_r^* (Gram 44I + 11A − 2J, discriminant (Z/11)^53 ⊕ (Z/7)^{54−g}) gives the
  same conclusion. Its 11-part has Gauss sum −i, because (2/11) = −1.
- The space of §4 has determinant class δ. A 2m-dimensional quadratic space is hyperbolic if and only if
  (−1)^m·det is a square, and (−1)^{g/2}·δ = −1 is a non-square modulo 7 in both cases. ∎

The same Milgram computation predicts an even g for the Petersen graph at 3 (observed g = 4). For
srg(26,10,3,4) at 5 it predicts no parity, since 5 ≡ 1 mod 4 (observed g = 9, 11, 12).

## 4. The finite-geometry problem, local structure, and the dimension ladder

**Theorem 4.1** (proved). An srg(99,14,1,2) exists if and only if there are 99 vectors y_v in a
non-degenerate quadratic space over GF(7) with:
- y_v·y_v = 0;
- y_u·y_v ∈ {1, −1} for u ≠ v, with exactly fourteen values −1 for each v;
- Σ_v y_v y_vᵀ = 0.

The y_v can be taken to span a space of dimension g = dim C_Γ, which is then elliptic.

*Proof.*
- (⇐) The rows of 3S, where S = (y_u·y_v), are distinguished vectors. They are pairwise orthogonal,
  because S² = Yᵀ(Σ y yᵀ)Y = 0. S is symmetric, so its columns are balanced. Apply Theorem 2.1.
- (⇒) Take the space GF(7)^99 / ker S with the form induced by S. ∎

*Credit* (added 8 December). The direction (⇒), with the bound g ≤ 44, is the case p = 7 of Theorem 4.6 (parts (c)
and (d)) of Greaves–Iverson–Jasper–Mixon, *Frames over finite fields*, arXiv:2012.13642. MOD7_CODE.md places this
note's code in their framework and extends it to 6273 and 494019.

In this model:
- C_Γ is the evaluation code z ↦ (y_v·z)_v, and the weight of a codeword is 99 − |{v : y_v ⊥ z}|;
- the points y_v are pairwise non-orthogonal isotropic points: a partial ovoid of the elliptic quadric
  Q⁻(g − 1, 7);
- Aut(Γ) is the stabiliser of this point set in the orthogonal group.

**Theorem 4.2** (proved; local structure). Fix a vertex v. Label the vertices at distance 2 by pairs of
points on distinct lines through v (one common neighbour on each), as λ = 1 and μ = 2 force.

(a) The 15 vectors of N[v] span a non-degenerate 14-dimensional space W_v, with the single relation
    4·y_v + Σ_{x~v} y_x = 0. The Gram determinant of the 14 neighbours is 11·3⁶ ≡ 4, a square.

(b) Every vertex w at distance 2 has projection w₀ onto W_v with w₀·w₀ = 2. Its component z_w in
    W_v^⊥ therefore has norm 5 ≠ 0.

(c) The products w₀·w₀′ are forced: 5 or 3 when w and w′ share a neighbour of v (84 and 840 pairs), and
    1, 6 or 4 otherwise (42, 840 and 1680 pairs).

(d) Consequences for the code:
    - C_Γ punctured to N[v] has dimension 14;
    - C_Γ shortened at N[v] has dimension g − 14 and is the evaluation code of {z_w};
    - C_Γ^⊥ contains the 99 vectors 4e_v + a_v of weight 15, so d(C_Γ^⊥) ≤ 15;
    - differences of distinguished codewords have weight 26 (composition: twelve 1's, twelve 6's, one 3
      and one 4), so d(C_Γ) ≤ 26;
    - the generalized Hamming weight d_{g−14}(C_Γ) is at most 84.

*Proof.* (a)–(c) are exact computations from the forced labelling (`scripts/code99_local.py`). (d)
follows: a codeword y·z vanishes on N[v] exactly when z ∈ W_v^⊥. ∎

**Theorem 4.3** (g ≥ 14, g ≠ 14 and parity proved; the exclusion of 16, 18 and 20 is an exact
computation, observed). **g ≥ 22.** That is, the code of a 99-graph has dimension at least 22, and
rank₇(A + 4I) ≥ 23.

*Proof.*
- The 99 × 15 block S[:, N[v]] is forced and has rank 14 modulo 7, so g ≥ 14. If g = 14, then
  W_v is the whole space, so z_w = 0, contradicting Theorem 4.2(b).
- g is even by Theorem 3.2.
- For g = 14 + m, the 84 components z_w must satisfy:
  - they lie in a non-degenerate space of dimension m (its determinant class is forced to be δ);
  - z_w·z_w = 5;
  - z_w·z_w′ + w₀·w₀′ ∈ {1, −1}, with value −1 exactly when w ~ w′;
  - each w has twelve neighbours at distance 2 from v;
  - each w′ has exactly 1 (if w′ ~ x) or 2 − [x′ ~ w′] neighbours among the twelve distance-2
    neighbours of each neighbour x of v, where x′ is the third point of the line vx.
- Two distance-2 vertices also need exactly λ = 1 or μ = 2 common neighbours, counting shared
  neighbours of v and common distance-2 neighbours.
- An exact search finds no such configuration (`scripts/code99_residual.py`). At each branching step
  it keeps one candidate per orbit of the stabiliser of the vectors already placed. This is valid by
  Witt's extension theorem even when their span is degenerate:
  - candidates outside the span are classified by their products with the placed vectors;
  - candidates inside the span are kept individually.

  Results:
  - m = 2: both form types, 2 nodes each;
  - m = 4: 10 and 18 nodes;
  - m = 6: 1029 and 1117 nodes.

  (An earlier, weaker reduction gave the same answers with larger trees.)
- m = 8 (g = 22) is beyond what was completed here. (A later complete run excluded m = 8 in the non-square
  form type, 863874 nodes.)
- §7 explains these failures and supersedes the ladder: every star needs m ≥ 11, so g ≥ 26
  (Theorem 7.4).
- A leaf of this search satisfies every λ, μ condition, so it would be a 99-graph. The ladder is
  therefore a complete search for 99-graphs ordered by the dimension of their code.
- The solver (`scripts/witt_solver.py`, `scripts/code99_validate.py`) was validated on eight
  srg(26,10,3,4) at p = 5. It recovers the true residual configuration in the true dimension and form
  type, and finds none one dimension lower, in all 16 test cases. ∎

*A second local bound* (`scripts/code99_pair_rank.py`). Take adjacent vertices v and u. The Gram matrix
of N[v] ∪ N[u] (27 vertices) depends only on how the twelve distance-2 neighbours of u pair up into the
six lines through u.
- Over all 10395 matchings its rank modulo 7 is 19 (120 matchings), 21 (1620), 23 (5550) or 25 (3105).
- So this route gives only g ≥ 19. Rank 25, which would give g ≥ 26, needs the matching to be of the
  most common type.
- The exact searches above implicitly test every matching against the residual dimension.

The ladder continues: each g is a finite problem, but the candidate set grows like 7^{g−15}. A
non-existence proof along these lines needs g ≥ 46, which contradicts g ≤ 44. Exhaustive search will
not get there; each further step needs a structural argument.

## 5. Golay, Berlekamp–van Lint–Seidel, and what transfers

**How the Golay codes arose.** Golay (1949) noticed two sphere-packing identities that make perfect
codes numerically possible:

    1 + 23 + 253 + 1771 = 2¹¹,        1 + 2·11 + 4·55 = 3⁵.

He wrote down generator matrices realizing them. The same note records 1 + 90 + 4005 = 2¹², for which no
perfect code exists, so the arithmetic is necessary but not sufficient. The later structure follows
from perfectness:
- the weight distributions (e.g. A₅ = A₆ = 132, A₈ = 330, A₉ = 110, A₁₁ = 24 for [11,6,5]₃) are forced
  (Lloyd 1957, MacWilliams);
- the Steiner systems S(4,5,11) and S(5,6,12) appear on the minimum-weight supports (Assmus–Mattson
  1969);
- the Mathieu groups are the automorphism groups;
- uniqueness was proved by Pless and by Delsarte–Goethals;
- Tietäväinen and van Lint (1973) showed these are the only non-trivial perfect codes over prime-power
  alphabets apart from Hamming codes.

**Berlekamp–van Lint–Seidel (1973).** The cosets of the ternary Golay code form F₃⁵. Join two cosets
when they differ by a vector of weight 1. Perfectness (covering radius 2, minimum distance 5) makes this
an srg(243,22,1,2): λ = q − 2 = 1 and μ = 2.

**The λ = 1, μ = 2 family is a family of would-be perfect codes.** k = 2N with N lines per point, and
n = 1 + 2N + 4·C(N,2) = 1 + 2N², the size of a radius-2 ball in the ternary Hamming graph H(N,3).

| N | n | n a power of 3? | graph |
|---|---|---|---|
| 2 | 9 | 3² | Paley(9): coset graph of the zero code of length 2 |
| 7 | 99 | no | open |
| 11 | 243 | 3⁵ | Berlekamp–van Lint–Seidel: coset graph of the Golay code |
| 56 | 6273 | no | open |
| 497 | 494019 | no | open |

The existing members are exactly those where the sphere-packing identity holds. For the open members, n
does not divide 3^N, so no perfect code exists, linear or not, and there is no coset-graph
construction.

Locally, a 99-graph has the vertices of the radius-2 ball of H(7,3): the vertices at distance 2
correspond to pairs of points on distinct lines (4·C(7,2) = 84, as for weight-2 vectors). What is
missing is the global quotient. The graph would have to be a "perfect code without a group". The edges
among the distance-2 vertices need not be those of H(7,3); §7 measures the difference (transport), and
§8 shows that it must be there.

**What transfers, and what does not.**
- *Arithmetic first.* The arithmetic that made the Golay codes possible fails for 99. The 99-graph is
  also the only member with r − s = N (N² = 8N − 7 forces N ∈ {1, 7}), so its free prime equals the
  number of lines per point.
- *The code of the existing member is a group-algebra code.* For Berlekamp–van Lint–Seidel the free
  prime is 3, and its code lives in F₃[F₃⁵] (`scripts/bvls_code.py`: dimension 67, which is not a
  generalized Reed–Muller dimension, and the Seidel matrix is not nilpotent modulo 3 because 3 | 243).
  For the 99-graph the free prime 7 does not divide n. No group of order 99 acts, since |Aut| ≤ 3
  (cited below). No duadic code of length 99 over GF(7) exists, since 7 is a non-residue modulo 11.
  So a 99-graph code would be a new kind of self-orthogonal code.
- *Local coordinatization.* The forced labelling is what produced Theorem 4.2 and the dimension
  ladder.
- *Weight enumerators and designs.* Here they are hyperplane-intersection numbers of the partial ovoid
  of Theorem 4.1. They are not determined by the parameters (even g is not), so MacWilliams and
  Assmus–Mattson need input that only a construction or a sharper structure theorem can supply. The
  closed neighbourhoods (the weight-15 dual words) form a 1-(99,15,15) design with block intersections
  3 and 2, which is not a 2-design.

## 6. Asymmetry

- By Corollary 2.3, the code of a 99-graph has exactly the graph's group, and any self-orthogonal
  supercode has a subgroup of it.
- In the model of Theorem 4.1, Aut(Γ) is the stabiliser of a 99-point partial ovoid of Q⁻(g − 1, 7).
- Known: every automorphism of prime order has order 2 or 3 (Behbahani–Lam 2011). There is no group of
  order 6 or 9 (Crnković–Maksimović 2020). Combined with Cesarz–Woldar (2025), this leaves
  |Aut| ∈ {1, 2, 3}.
- "Every such code has a non-trivial automorphism" is therefore equivalent to "every 99-graph has an
  automorphism of order 2 or 3". Nothing in §1–§5 forces such a stabiliser.

## 7. Why the residual constructions fail: transport, and eleven dimensions per star

The solver of Theorem 4.3 places the 84 residuals z_w one at a time. It fails at every dimension tried,
and early. This section finds the reason. Understanding it proves more than the searches did.

**Transport.** Let ux be an edge on the line L = {u, x, x′}.
- Every other line M through u has two points y besides u. Each such y has exactly one common
  neighbour with x other than u, and that vertex lies on a line N through x.
- The *transport graph* B_ux is bipartite, between the six lines M ≠ L at u and the six lines N ≠ L at
  x. It has one edge for each edge of Γ between M ∖ {u} and N ∖ {x}.
- Both sides have degree 2, so B_ux is a disjoint union of even cycles. The numbers of u-lines in its
  cycles form a partition of 6: the *transport type* of ux. B_ux = B_xu.
- Equivalently, identify the x-lines with the u-lines through one of the two perfect matchings of
  B_ux. The type is then the cycle type of the other matching, a permutation of six lines.
- In H(7,3) and in the BvLS graph every transport has type 1⁶ ("flat"): for every line N through x,
  its two points other than x are adjacent to the two points of a single line M through u.
- In the notation of §4, B_vx lives on the star X_x (the twelve distance-2 vertices adjacent to x). It
  is the union of two perfect matchings: pairs with the same line through v, and pairs on a line
  through x.

**Proposition 7.1** (proved, TWIST99.md Theorem 1; flat transport cannot close). If every transport is flat,
then any two intersecting lines lie in a 3 × 3 grid. In a 99-graph every grid is a perfect dominating set
(9 + 9·10 = 99), and two grids through one point that meet only there contradict this. Hence every 99-graph
has non-flat transports.
- TWIST99.md Theorem 2 strengthens this: at least 909 of the 4158 transport slots are twisted.
- An earlier sketch here developed H(7,3) onto Γ along paths. That needs one more assumption: any three
  lines through a point close into a 3 × 3 × 3 cube. The sketch did not prove it.

**Lemma 7.2** (proved; star rank). The residual Gram matrix of a star is G_x = 5J − 2(B + M) modulo 7,
where B + M is the adjacency matrix of B_vx on the twelve star vertices. Its rank is 11 − 2e, where e is
the number of cycles of B_vx through an even number of lines at v.

*Proof.*
- G_x j = 56j ≡ 0.
- On vectors that are constant on each cycle and have zero sum, G_x acts as −4.
- A cycle through k lines is a 2k-cycle (a double edge if k = 1). Its adjacency eigenvalues are
  ζ + ζ⁻¹ with ζ^{2k} = 1, and these vanish only for ζ = ±i. So it is singular modulo 7 exactly when
  4 | 2k, with a 2-dimensional kernel. ∎

| transport type | rank of G_x |
|---|---|
| odd: 1⁶, 31³, 3², 51 | 11 |
| 21⁴, 321, 41², 6 | 9 |
| 2²1², 42 | 7 |
| 2³ (the line pairings) | 5 |

The rank-5 type is the minimum. In isolation it is the only way a star fits in fewer than 7
dimensions, so it is where searches in small dimension are pushed.

**The μ-skeleton of a star** (proved). Let x′ be the third point of the line vx, and let O be the 72
vertices at distance 2 from v that are not adjacent to x. μ = 2 forces the following.
- (a) Every u ∈ O has 2 − [u ~ x′] neighbours in X_x.
- (b) Two non-adjacent star vertices have exactly one common neighbour in O. Adjacent ones have none.
- (c) So u ↦ N(u) ∩ X_x is a bijection from the 60 vertices of O not adjacent to x′ onto the 60
  non-adjacent pairs of the star. The 12 vertices adjacent to x′ are matched one-to-one with X_x.
- (d) A star vertex with label {x, P} has exactly one neighbour among the vertices of O whose label
  contains P.
- (e) Let y ≠ x, x′ be a point of N(v), y′ its line-mate, and w_xy the star vertex labelled {x, y}.
  A star vertex s not adjacent to y has exactly 2 − [y′ ∈ label(s)] − [s ~ w_xy] neighbours among
  the vertices of O whose label contains y.

**Exact relations** (proved). Every linear relation among the twelve residuals of X_x is a combination
of Σ z_w = 0 and of relations Σ γ_w z_w = 0 with Σ γ_w = 0. Such a relation holds if and only if the
vector

    c = Σ_w γ_w (e_w + 3e_{P(w)} + e_{P(w)′})        (P(w) is the label point of w other than x)

lies in C_Γ^⊥. That happens if and only if γ lies in the kernel of G_x and, at every u ∈ O with label
{P, Q},

    γ(N(u) ∩ X_x) = −h(P) − h(Q),    h(P) = 3γ_{(x;P)} + γ_{(x;P′)},   h(x′) = 0.

Let q be the dimension of the largest space of such γ that a single μ-skeleton (a)–(e) supports.

**Theorem 7.3** (observed: exact computation, two independent encodings). q = 0 for every transport
type except 2³, and q ≤ 2 for 2³.
- For each even type other than 2³, every projective sum-zero kernel vector is infeasible. That is 8
  or 400 vectors per type, checked:
  - with CP-SAT on (a)–(e);
  - independently, with a SAT encoding (CaDiCaL) that recomputes c from the equations inside
    N[v] ∪ X_x instead of using the closed form.
- For 2³:
  - 192 single relations are locally possible. The two encodings agree: CP-SAT finds 192 among the
    1146 projective vectors passing the multiset test, and the SAT check, run on all 19608,
    finds the same 192;
  - no 3-dimensional space is: 32 candidate annihilators, all infeasible;
  - no 4-dimensional space is: no candidate at all.

**Theorem 7.4** (proved from Lemma 7.2 and Theorem 7.3). For every edge vx, the residual dimension
m = g − 14 satisfies

    m ≥ 11 + 2e − 2q.

So m ≥ 11 for odd transport types and m ≥ 13 for every even type. Hence **g ≥ 26**. If g = 26, then every
transport of Γ is odd (type 1⁶, 31³, 3² or 51).

*Proof.*
- The residuals of X_x span a subspace Z of dimension 11 − q. Its Gram matrix has rank 11 − 2e, so its
  radical has dimension 2e − q.
- A subspace with an r-dimensional radical, inside a non-degenerate m-space, has dimension at most
  m − r. So 11 − q ≤ m − (2e − q).
- So g = 14 + m ≥ 25, and g is even (Theorem 3.2). ∎

| type | e | rank of G_x | q | m ≥ |
|---|---|---|---|---|
| 1⁶, 31³, 3², 51 | 0 | 11 | 0 | 11 |
| 21⁴, 321, 41², 6 | 1 | 9 | 0 | 13 |
| 2²1², 42 | 2 | 7 | 0 | 15 |
| 2³ | 3 | 5 | ≤ 2 | 13 |

**What the searches were missing.**
- A star with nothing around it fits in five dimensions (non-square form). It does so as a *doubled*
  configuration of type 2³: z_w = z_w̃ for the six pairs of anti-partners (w, w̃ on paired lines and
  not adjacent).
- Those identifications are exactly the forbidden relations. Take z_w = z_w̃ with w = (x; P) and
  w̃ = (x; Q). Then γ = e_w − e_w̃ and h(P) = 3. At a vertex u ∈ O whose label contains P and avoids
  Q's line, the condition asks for γ(N(u) ∩ X_x) = 4, but that sum lies in {−1, 0, 1}.
- The missing ingredient was therefore the μ-skeleton. Every star is pinned by its 72 outside
  vertices, and they forbid every saving among its residuals.
- Low Gram rank is debt, not economy. Each even transport cycle lowers the rank by 2 but creates a
  2-dimensional isotropic radical, which costs 4 ambient dimensions. The cheapest stars are the odd
  ones: rank 11 and no radical.
- The ladder m = 2, 4, 6, 8 never had a chance: one star needs 11.

*Two stars* (observed, not exhaustive; `scripts/code99_two_star_rank.py`). Take the two stars on one
line, X_x ∪ X_x′: 24 residuals, joined by the matching of (c).
- Their joint Gram rank is 22 for most structures.
- The H(7,3) ball gives 17, and the lowest rank found by annealing is 16.

Pairs of stars therefore force more than single stars. That is the next rung of a ladder, and it is not
pursued here.

## 8. Twisted closure: a collective mechanism and a near miss

**Universal covers** (proved).
- Let K(Γ) be the 2-complex whose cells are the triangles (lines) and the 4-cycles of Γ. In a λ = 1,
  μ = 2 graph, every vertex link of K(Γ) is complete.
- Its universal cover Γ̃ is a simply connected *(1,2)-geometry*: every edge lies in one triangle, two
  vertices at distance 2 have exactly two common neighbours, and every point lies on seven lines.
- Γ = Γ̃/π₁(K(Γ)), with π₁ acting freely.
- For BvLS, Γ̃ = H(11,3) and π₁ is the ternary Golay code. The Golay construction is "flat universal
  cover plus perfect code".
- By Proposition 7.1, a 99-graph has no flat cover. The rule must be twisted.

**Uniform rules.** The most direct generalisation of the coset construction is a twisted group.
- Suppose the 231 lines of Γ fall into seven parallel classes of 33 (a resolution), each line is
  cyclically oriented, and every vertex sees the same labelled pattern of 4-cycles.
- Each of the 84 vertices at distance 2 from a vertex is reached by exactly two words g_i^a g_j^b. So
  the pattern is a pairing of the 168 words into the readings of 21 relators x₁x₂x₃x₄ = 1.
- Γ is then the Schreier graph of W_R = ⟨g₀, …, g₆ | g_i³, 21 relators⟩ on the cosets of a subgroup
  π. The 99-word ball is a transversal of every conjugate of π: a "non-abelian perfect code".
- The commutator rule gives W = F₃⁷: flat, which is the Golay mechanism.

**Theorem 8.1** (observed: exhaustive over the stated families; group orders by coset enumeration,
`scripts/code99_uniform_rules.py`).
- *Rules generated by one relator under the Frobenius group c ↦ 2^k c + t of the classes:* 47, of which
  11 are flat. Every twisted one has |W_R| ∈ {1, 3}, except two rules of type 3², for which
  |W_R| = 147.
- *Rules invariant under c ↦ c + 1:* 4139, of which 371 are flat. Among the twisted ones:
  - 3698 have |W_R| = 1;
  - 68 have |W_R| = 3;
  - the same two have |W_R| = 147.
- *400 random rules with no symmetry* (randomised exact-cover search): all have |W_R| = 1.
- The coset enumerator passes standard tests (`scripts/todd_coxeter.py`). sympy's coset enumeration
  agrees on a sample of 63 rules (58 of order 1, one of order 3, four of order 147). The order 147 is
  confirmed independently by the explicit group below.

**Corollary 8.2** (proved from the computation). No 99-graph carries a uniform labelled structure whose
rule is invariant under a cyclic relabelling of the classes. The seven class permutations would
generate a transitive group on 99 points, of order dividing |W_R| ∈ {1, 3, 147}, and 99 divides none of
these.

Homogeneous twisting either collapses or overshoots.

**The twisted geometry G₁₄₇** (proved by direct computation, `scripts/code99_twisted147.py`). Let s act
on F₇² as multiplication by 4, which has order 3, and let W = F₇² ⋊ ⟨s⟩. Put g_i = n_i s, where
n₀, …, n₆ are the seven affine points of the parabola

    6x² + 3xy + 3y² + 6y + 1 = 0   in AG(2,7)   (no three collinear).

Then:
- g_t g_{t+m} = g_{t+3m} g_{t+2m} for t ∈ Z/7 and m ∈ {1, 2, 4};
- |W| = 147;
- the Cayley graph G₁₄₇ has valency 14, λ = 1, μ = 2 for every pair at distance 2, and layers 1, 14,
  84, 48;
- every transport has type 3².

Up to radius 2, G₁₄₇ is indistinguishable from a 99-graph. It closes at diameter 3. Its 4-cycles are
exactly the relator squares, so K(G₁₄₇) is the Cayley complex of the presentation: G₁₄₇ is simply
connected, its own universal cover.
- *Same mechanism as Golay, twisted.* BvLS is Cay(F₃⁵, ±K) for an 11-cap K in PG(4,3). G₁₄₇ is
  Cay(F₇² ⋊ C₃, (Ps)^{±1}) for an oval P in AG(2,7): again a cap, now twisted by a scalar of order 3.
  That twist exists because 3 | 7 − 1, and 7 is the free prime of the 99-graph.
- *Twisting shrinks.* Flat: H(7,3), with 2187 vertices and diameter 7. Twisted: G₁₄₇, with 147 vertices
  and diameter 3. A 99-graph would be the extreme, with diameter 2. Neither 2187 nor 147 is a multiple
  of 99, so neither is the universal cover of a 99-graph.
- *Cheap twists.* The twists of G₁₄₇ are odd, the kind Theorem 7.4 marks as cheap. A 99-graph with
  transports of type 3² pays no isotropic penalty, so single stars impose only g ≥ 26 on it.

**Closing the ball** (observed, `scripts/code99_twisted147.py`). The radius-2 ball of G₁₄₇ has 99
vertices and exactly the local structure of a 99-graph at its centre. Can extra edges at distance 2
turn it into an srg(99,14,1,2)?
- Keeping all of its edges: no (CP-SAT, infeasible at presolve).
- Keeping only the centre's neighbourhood and the star edges, so that all 420 far edges are free:
  undecided. CP-SAT (4 workers) neither finds a completion nor proves infeasibility in 2000 s. With
  only one vertex's local data prescribed, this is essentially the full problem.

**What this says about a generating rule.**
- Uniform rules, the direct generalisation of the Golay/BvLS construction, do one of three things:
  - they stay flat, and cannot close at 99;
  - they collapse;
  - they produce G₁₄₇.
- So a 99-graph, if it exists, comes from an *inhomogeneous* twist: its labelled transport pattern
  varies from vertex to vertex.
- This is in the spirit of |Aut Γ| ≤ 3 (§6) but is a different statement: a uniform rule would not
  by itself force automorphisms, since π need not be normal.
- Theorem 7.4 says which inhomogeneity is affordable: odd transports cost nothing extra, and even ones
  cost isotropic dimensions.

## 9. What would resolve the problem along these lines

- *Non-existence:*
  - The 84 residuals need 98 − g ≥ 54 linear relations, and §7 shows that none of them can live on a
    single star (beyond the star sums, and at most two on a line-pairing star). Find the smallest
    configurations that can carry relations, and show there cannot be enough of them.
  - Alternatively, classify the simply connected (1,2)-geometries with seven lines per point whose
    order is divisible by 99 (§8).
- *Existence:*
  - Produce 99 points as in Theorem 4.1, in an elliptic space of even dimension between 26 and 44. If
    g = 26, every transport is odd.
  - The construction needs an inhomogeneous twist (§8). Closing balls of twisted geometries is one
    template. By Corollary 2.3, imposing a group of order 2 or 3 on the code loses nothing.
- *Symmetry:* show that the stabiliser of such a partial ovoid cannot be trivial. SYMMETRY99.md studies where
  the symmetry of (1,2)-geometries comes from:
  - G₁₄₇ belongs to an infinite family T(q), one for every odd prime power q. Its symmetry is forced:
    every third layer attached to its two-layer core gives T(q), by Segre's theorem on arcs, so a twist
    cannot vary from point to point;
  - every known (1,2)-geometry is vertex-transitive and centrally symmetric at every vertex;
  - a 99-graph can be neither, and it is not 3-colourable, so the forcing mechanism of T(q) is unavailable;
  - automorphisms of a 99-graph are exactly the permutations π with π(C) ⊆ C^⊥.

## 10. Pairs of stars: 34 ≤ g ≤ 42, and relations among residuals

Added 10 December. These results come from parallel exploratory searches in this session.
- Theorem 10.1 is a corollary of Theorem 3.2 noticed there.
- Theorem 10.2 rests on exhaustive computations:
  - the odd case was re-implemented independently;
  - the general searches were code-reviewed and re-run;
  - the final exclusion is re-checked by an independent script (`scripts/code99_pair_forced.py`).

**Theorem 10.1** (proved). g ≤ 42.

*Proof.* In the proof of Theorem 3.2, disc Λ_s ≅ (Z/9)^43 ⊕ (Z/7)^{44−g}. Each Z/9 factor has Gauss sum 1, and
Milgram's formula requires the total Gauss sum e^{2πi·44/8} = −1. At g = 44 the 7-part is trivial, so the total is
1 ≠ −1. With g ≤ 44 and g even, g ≤ 42. ∎

**Theorem 10.2** (computed). g ≥ 32.

*Setting.* Take a vertex v and a line {v, x, x′}.
- The 24 residuals of X_x ∪ X_x′ lie in W_v^⊥, a non-degenerate space of dimension m = g − 14. So their Gram matrix
  G = (1 − 2A − P0) mod 7 has rank at most m. Here the diagonal is 5 and P0 holds the products w₀·w₀′ of
  Theorem 4.2(c).
- A consists of three matchings: the star matching at x, the star matching at x′, and the perfect matching φ between
  the two stars given by μ-skeleton (c).
- If the residuals span a space of dimension d, then d ≥ rank G, and its radical of dimension d − rank G costs:
  m ≥ 2d − rank G (§7).
- So if rank G ≥ m − 1, then d = rank G, and every sum-zero vector of ker G (dimension 22 − rank G) is a relation. If
  rank G = m − 2, at least a hyperplane of them are.

*Proof.* It uses Lemmas 10.4 and 10.5 and Proposition 10.6 below.
- **The searches.**
  - `scripts/code99_two_star_dfs_all.c` covers every transport type:
    - the star matching at x runs over the 11 orbit representatives of S₆ ≀ Z₂, which fixes P0 and acts on both stars
      at once;
    - the star matching at x′ runs over the orbits of their stabilisers (3580 pair-orbits);
    - φ is found by depth-first search, pruned by the rank of a Schur complement on the star of larger Gram rank.

    Every configuration has rank ≥ 14. Rank 14 occurs only for one family: both transports of type 2³, equal star
    matchings, and the 8 bijections φ of one orbit (`results/code99/two_star_dfs_all_T14.txt`). The run without the
    star-swap reduction agrees.
  - `scripts/code99_two_star_dfs_leaves.c` lists every configuration of rank ≤ 16: 4583 leaves in 65 pair-orbits
    (`two_star_dfs_leaves_T16.txt`). The other pair-orbits have none (`two_star_dfs_all_T16_zero.txt`). Up to the
    stabiliser there are 416: 393 of rank 16, 22 of rank 15, and the rank-14 family.
- **g = 26** (m = 12): every line pair would need rank ≤ 12 < 14.
- **g = 28** (m = 14): every line pair would lie in the rank-14 family. Its rank equals m, so all 8 sum-zero kernel
  vectors would be relations. Proposition 10.6 excludes this: 54 of the 60 labels have no admissible option.
- **g = 30** (m = 16): every line pair has rank 14, 15 or 16.
  - For rank 15 or 16, all of the sum-zero kernel (dimension 7 or 6) consists of relations. For rank 14 it is all of
    it or a hyperplane.
  - `scripts/code99_pair_forced.py` checks every leaf (`results/code99/pair_forced.txt`):
    - each leaf of rank 15 or 16 either violates the signs of Lemma 10.5 (1465 leaves) or has a label with no
      admissible option (the other 3110);
    - the rank-14 leaves are excluded both for the whole kernel and for every hyperplane.
- g is even (Theorem 3.2), so g ≥ 32. ∎

*Remarks.*
- The odd case gives g ≠ 26 by a second route. At g = 26 every transport is odd (Theorem 7.4), and two odd stars on a
  line have rank ≥ 15 (`scripts/code99_two_star_dfs.c`, thresholds 12 and 14, re-implemented independently).
- Theorem 10.2 does not use Theorem 7.3. With it, the rank-14 family also dies at once: it puts three sum-zero
  relations on one star of type 2³, where Theorem 7.3 allows two.

**Corollary 10.3** (computed; the next rung). g ≥ 34.

*Proof.* Suppose g = 32, so m = 18. Then every line pair has rank ≤ 18.
- Ranks 17 and 18 force all of the sum-zero kernel: 5 or 4 relations.
- Ranks 15 and 16 force a hyperplane of it, and rank 14 a subspace of codimension at most 2.

**Enumeration.** `scripts/code99_two_star_dfs_leaves.c` with threshold 18 lists every configuration of rank ≤ 18
over the 2178 star-swap-reduced pair-orbits. There are 2 977 359:

| rank | 14 | 15 | 16 | 17 | 18 |
|---|---|---|---|---|---|
| configurations | 8 | 145 | 4430 | 195 418 | 2 777 358 |

The counts of rank ≤ 16 agree with the separate run behind Theorem 10.2.

**Filter.** `scripts/code99_rung32_filter.py` applies Proposition 10.6.
- 1 552 423 violate the signs of Lemma 10.5.
- 1 411 748 of rank 17 or 18 have a label with no admissible option.
- 3061 of rank ≤ 16 fail for the whole kernel and for every relation space of the allowed codimension: 8 of
  rank 14 at codimension 2, and 3053 of rank 15 or 16 at codimension 1.
- 10 070 of rank 17 or 18 pass (one of them is the Hamming configuration below), and 57 of rank 16 pass for some
  hyperplane.

  The last 133 434 leaves, from pair-orbit (7, 70) on, were filtered with a C++ port of the same test,
  `scripts/code99_rung32_codimcheck.cpp`. In Python the codimension-2 search on the rank-14 leaves does not finish.
  The port agrees with the Python verdicts on all 8307 leaves compared (2947 random ones and 5360 of that range).

**The leaves the filter leaves.**
- `scripts/code99_rung32_codim.py` excludes all 57 rank-16 survivors, hyperplane by hyperplane.
- Theorem 10.8 excludes all 10 070 others: 10 063 have a label with no option of norm 5, and 7 have no assignment.
- CP-SAT on the joint skeleton (`scripts/code99_rung32_survivors.py`, 120 seconds each) is not enough by itself here:
  it times out on the most symmetric survivors.

**Second exclusion.** Independently, Theorem 10.8 excludes every one of the 2 972 776 configurations of rank 17 or 18
(`results/code99/rung32/README.md`).

`scripts/code99_rung32_verify.py` checks that the filter log holds exactly one verdict per enumerated configuration,
and that every survivor is excluded. g is even (Theorem 3.2), so g ≥ 34. ∎

The Hamming stars (flat transports, φ the identity) have rank 17: this is the H(7,3) ball of §7.

*Remark.* An informal, unreviewed online research log (GitHub, YesterdaysLemon/conway-99-research, README
"Wave 66", 2026) states the same range, rank₇(2A − J + I) ∈ {28, 30, …, 42}, by way of the difference lattice of the
99 equiangular lines. We found no proof of either end there; the arguments above are independent.

### Relations among the residuals of two stars

A linear relation among the residuals z_w (w ∈ X) is a vector c ∈ ker S supported on N[v] ∪ X.
- By Theorem 4.1 the y_v span a non-degenerate space, so Σ c_w y_w = 0 exactly when Sc = 0.
- Since S = J − 2(A + 4I) mod 7, the condition reads (A + 4I)c = 4(Σc)𝟏.
- For X = X_x ∪ X_x′, write α_P and β_P for the coefficients of (x;P) and (x′;P), where P runs over the 12 points
  of N(v) off the line vx.
- Each star sum is a relation, so we may take Σα = Σβ = 0.

**Lemma 10.4** (proved; the equations of a pair relation). Let μ and ν be the star matchings at x and x′, as
involutions of the 12 points, and let φ be the cross matching: (x;P) ~ (x′;φ(P)).
- (a) Take c = Σ α_P(e_{(x;P)} + 3e_P + e_{P′}) + Σ β_P(e_{(x′;P)} + 3e_P + e_{P′}). It satisfies the equations at
  N[v], uniquely up to the word 4e_v + a_v. So c_P = 3α_P + α_{P′} + 3β_P + β_{P′} on the 12 points, and c vanishes
  on v, x and x′.
- (b) At the star vertices:
  - α_{μ(P)} + α_{P′} + β_{φ(P)} + 3β_P + β_{P′} = 0;
  - β_{ν(P)} + β_{P′} + α_{φ⁻¹(P)} + 3α_P + α_{P′} = 0.

  Together these cut out exactly ker G on sum-zero vectors.
- (c) At each of the 60 vertices u at distance 2 from v that are adjacent to neither x nor x′:
  α(π(u)) + β(π′(u)) + c_P + c_Q = 0. Here {P, Q} is the label of u, and π(u) ⊂ X_x, π′(u) ⊂ X_x′ are its two
  pairs of neighbours in the stars.

**Lemma 10.5** (proved; the joint μ-skeleton). λ = 1 and μ = 2 force the following.
- π and π′ are bijections onto the non-adjacent pairs of the two stars.
- N_x(y, S) := #{u : y ∈ label(u), S ∈ π(u)} is
  - 2 − [S = y′] − [μ(S) = y] − [φ(S) = y] for S ≠ y;
  - 1 − [φ(S) = S] for S = y.

  The same holds for π′, with ν and φ⁻¹.
- K(S, T) := #{u : S ∈ π(u), T ∈ π′(u)} is
  - 2 − [S = T] − [φμ(S) = T] − [φ(S) = ν(T)] in general;
  - 1 − [S = T] when φ(S) = T.
- If the labels of two such vertices share a point, their π-pairs and their π′-pairs do not both meet. Similar bounds
  hold between u and the star vertices.

*Proof.* Each count is the number of common neighbours of two vertices of N[v] ∪ X_x ∪ X_x′. All their other common
neighbours are listed in the formula. ∎

*Checks* (`scripts/code99_pair_relations.py`, `results/code99/pair_relations.txt`):
- Lemma 10.4(b) agrees with ker G on 1500 random configurations.
- All of Lemma 10.5 holds on the real srg(243,22,1,2), which has the same λ, μ and diameter: 24 248 checks.
- Everything was re-derived independently, and tested on a second construction of that graph.

**Proposition 10.6** (proved; the label filter). Let W be a space of sum-zero relations of a configuration. Then every
label {P, Q} has an option (e, e′) such that:
- e is a non-adjacent pair of X_x and e′ a non-adjacent pair of X_x′;
- N_x(y, S) > 0, N_x′(y, S′) > 0 and K(S, S′) > 0 for y ∈ {P, Q}, S ∈ e, S′ ∈ e′;
- α(e) + β(e′) + c_P + c_Q = 0 for every (α, β) ∈ W.

*Proof.* Take e = π(u) and e′ = π′(u), where u is the vertex with that label. Then u itself is counted in each of
N_x(y, S), N_x′(y, S′) and K(S, S′), and Lemma 10.4(c) gives the equation. ∎

*Strength.* Take W = K, the whole sum-zero kernel, of dimension k. On random configurations, about 2600·7^−k options
per label survive: 378 at k = 1 and 54 at k = 2. So the filter alone settles k ≥ 5, and the skeleton has to decide
small k.

*The ladder.* At residual dimension m, a line pair of rank r carries at least 22 − ⌊(m + r)/2⌋ sum-zero relations.
- With Proposition 10.6 this settles m = 12, 14 and 16 (Theorem 10.2).
- m = 18 is settled over the configurations of rank ≤ 18, with Theorem 10.8 for the few the filter leaves
  (Corollary 10.3).
- At m = 20, two or three forced relations leave tens of options per label, so the skeleton itself must decide.
  Theorem 10.8 below decides it, configuration by configuration.
- At m = 22 a pair of rank 22 needs no relation. So pairs of stars alone cannot exclude g ≥ 36. Beyond that one needs
  three or four stars, which must carry at least 3 and at least 11 relations at g = 42.

*Symmetry* (observed). Every configuration of rank 14 or 15 found has a nontrivial stabiliser in S₆ ≀ Z₂, of order 4
to 64. Random configurations have trivial stabilisers. Low joint rank seems to come with local symmetry.

### Where the exclusions come from, and rigidity

Added 10 December (second part).

**Proposition 10.7** (proved; closed form and blocks). Write the equations of Lemma 10.4(b) as a 24 × 24 matrix E
acting on (α, β), with rows E1(P) and then E2(P):

    E = [ M_μ + B        Φ + 3I + B ]
        [ Φᵀ + 3I + B    M_ν + B    ]

Here B is the line pairing P ↦ P′, M_μ and M_ν are the star matchings, and Φ_{P,Q} = [Q = φ(P)].
- E is symmetric, and G = −2(E + wwᵀ) with w = (𝟙, −𝟙).
  - On one star, G is −2J − 2(M + B) (Lemma 7.2).
  - Between the two stars, the products of Theorem 4.2(c) give 2J − 2(Φ + 3I + B).
- Ew = −3w and E(𝟙, 𝟙) = 0, so ker G = ⟨w⟩ ⊕ ker E. Summing the rows E1 shows Σα = Σβ on ker E.
- The equations at P involve only the orbit of P under ⟨μ, ν, φ, ′⟩. Call these orbits *blocks*. Then:
  - ker E is the direct sum of the kernels of the blocks;
  - each block B carries the vector (𝟙_B, 𝟙_B);
  - rank G = 23 − Σ_B dim ker E_B. ∎

*Checks.* `scripts/code99_rigidity_check.py` (a) and (b) run on 1500 random configurations.
`scripts/code99_pair_blocks.cpp` runs on 60 000 leaves of the g = 32 run.

*Where the exclusions at g = 32 come from* (observed; `results/code99/rigidity/`).
- Low rank there is structural. Of 60 000 random leaves of rank ≤ 18:
  - 84% split into a block of four lines and a block of two lines;
  - 9% are a single block;
  - 7% split into five lines and one line.
- Take 4000 random leaves that Proposition 10.6 excludes.
  - In 85% of them a single relation is enough: one vector of K empties a label by itself.
  - Three quarters have exactly 8 such killers. Two are single-star relations of support 4 on the 2-line block, the
    kind Theorem 7.3 forbids. The others combine these with block indicators.
  - The remaining leaves need a 2-dimensional (6%) or 3-dimensional (8.5%) subspace of K. 0.1% need all of K.

**Theorem 10.8** (proved; rigidity). Let u range over the 60 outer vertices, one per label. For the 24 vertices w of the
pair, put b_u(w) = z_u·z_w = 1 − 2[u ~ w] − w₀(u)·w₀(w).
- b_u depends only on the label of u and on π(u), π′(u).
- b_u ⊥ ker G is Lemma 10.4(c).

(a) If rank G = m, then z_u·z_{u′} = b_uᵀ G⁺ b_{u′} for every generalized inverse G⁺. Hence:
- b_uᵀ G⁺ b_u = 5 (Theorem 4.2(b));
- b_uᵀ G⁺ b_{u′} + w₀(u)·w₀(u′) ∈ {1, −1}, with −1 exactly when u ~ u′ (Theorem 4.1);
- u and u′ have at most one common neighbour in N(v) ∪ X_x ∪ X_x′ if they are adjacent, and at most two otherwise.

(b) Suppose rank G = m − 1. Then the residuals span a non-degenerate hyperplane V of W_v^⊥ (setting of Theorem 10.2).
Write z_u = v_u + t_u e, with e ⊥ V and e·e = ε, where disc V · ε = disc W_v^⊥.
- The norm condition becomes t_u² ε = 5 − b_uᵀ G⁺ b_u.
- Each product gains the term t_u t_{u′} ε.

*Proof.*
- In (a) the span has dimension at least rank G = m, so it is W_v^⊥ and is non-degenerate.
- Write z_u = Σ λ_w z_w. Then Gλ = b_u and z_u·z_{u′} = λᵀ b_{u′}. This does not depend on the choice of λ, because
  b_{u′} ⊥ ker G.
- (b) is the same computation inside V.
- The last bullet of (a) is λ = 1, μ = 2. ∎

*The engine.* Add the conditions of Lemma 10.5: π and π′ are bijections, and the zero filters hold. The result is a
constraint problem on the 60 labels, and every constraint involves at most two of them.
- `scripts/code99_rigidity.cpp` solves it by forward checking.
- `code99_rigidity_check.py` (c) recomputes every option list and every compatibility count of one instance with
  independent code:
  - it runs the relation test twice, once through b_u and once through Lemma 10.4(c), with 0 disagreements on
    113 646 options;
  - it computes the products by a generic linear solve.
- `code99_rigidity_check.py` (d) tests the product formulas themselves, apart from the 99-graph, on random quadratic
  spaces over GF(7). It covers both a rigid span and a span with a one-dimensional radical; 0 mismatches.

*Results.*
- **g = 32.** Theorem 10.8 alone excludes every configuration of rank 17 or 18 in the enumeration of Corollary 10.3,
  2 972 776 of them:
  - 1 550 958 violate the signs of Lemma 10.5;
  - the others have a label with no option satisfying the norm condition, except 7 that have no assignment.

  The rank-17 configurations are excluded for both discriminant classes of W_v^⊥. This includes the 10 070 that
  Proposition 10.6 does not exclude. CP-SAT times out on the most symmetric of these.
- **The Hamming configuration** (flat transports, φ the identity, rank 17) is the hardest case.
  - Every option satisfies all of its relations, so Proposition 10.6 lets it through.
  - CP-SAT does not decide it in 120 seconds.
  - Theorem 10.8 excludes it after 1057 search nodes.
- **m = 20.** Random sampling found 46 configurations of rank 20 that CP-SAT could not decide in 300 seconds each.
  Theorem 10.8 excludes all 46 in under a second in total:
  - 4 by the norm condition;
  - 42 with no assignment, most of them at the first branching.

*How rare low rank is* (observed; `scripts/code99_pair_rankdist.cpp`, 3·10⁶ uniform configurations).

| corank of G | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| observed frequency | 0.854 | 0.143 | 0.0032 | 1.9·10⁻⁵ |
| random symmetric matrix over GF(7) | 0.854 | 0.142 | 0.0030 | 0.9·10⁻⁵ |

- Coranks 1 and 2 behave like those of a random matrix, so there is no structure to classify.
- Corank 4, the g = 32 rung, is structural: blocks, and the symmetry noted above.

*The next rung.* At g = 34 every line pair has rank ≤ 20.
- In the enumeration of Theorem 10.2 (2178 pair-orbits, all φ), that is about 3·10⁹ configurations, against
  3·10⁶ for g = 32 (Corollary 10.3).
- Theorem 10.8 decides each in about 2 ms with the present code. 1714 random sign-valid configurations of rank 20 were
  all excluded in 2.4 seconds; 1512 of them failed at the first branching. So g = 34 is a computation of order 10³
  CPU-hours.
- The leaves of rank ≤ 18 need more work on top of that. At m = 20 their residuals may span a degenerate space, so
  they must be taken one hyperplane of K at a time.
- The open question is no longer whether single configurations can be decided.
- At g = 36 every pair of rank 22 is rigid, but there is no relation filter, and essentially all ~10¹² configurations
  would have to be decided. Theorem 10.8 still decides them one at a time: 20 random configurations of rank 22 at
  m = 22 were all excluded, after 2.5·10³ to 4·10⁵ search nodes (about 6 seconds each).

### What g ≥ 36 means

**Theorem 10.9** (proved; local homology). Fix a vertex v.
- Let V be the 70-dimensional space of vectors on the 84 distance-2 vertices whose sum over every star vanishes.
- Let A₂ be the graph on the distance-2 vertices and N = A₂ + 4I.

Then:
- (a) N maps V into itself, is self-adjoint, and N² ≡ 0 on V modulo 7.
- (b) The residual Gram on V is −2N. So W_v^⊥ ≅ V/ker N, and m = g − 14 = rank N.
- (c) The relations among residuals beyond the star sums form ker N. The neighbourhood relations
  4z_w + Σ_{w′∼w} z_{w′} = 0 span im N. The rest, ker N / im N, has dimension 70 − 2m = 98 − 2g. It is the same
  space at every vertex, namely C^⊥/(C ⊕ ⟨𝟙⟩).
- (d) Over Q, A₂ has on V only the eigenvalues 3 (multiplicity 40) and −4 (30). The homology of (c) splits into the
  7-unimodular parts of the two eigenlattices, of dimensions 54 − g and 44 − g.

*Proof.*
- (a) The μ-skeleton counts give (A₂ + 4I)M = M(3I − B + J), where M is the vertex–star incidence. So the star space
  U = col M is invariant.
- M^TM has eigenvalues 24, 10 and 12, all prime to 7. So F₇^84 = U ⊕ V, and V = U^⊥ is invariant too.
- On V, A₂² + A₂ − 12I = 2J − MM^T vanishes, and A₂ − 3I ≡ A₂ + 4I modulo 7.
- (b) Z = −2(A₂ + 4I) − 2M(3I + B)M^T + 4J by Theorem 4.2(c), and the last two terms vanish on V.
- (c) Use rank₇(A + 4I) = g + 1 and restrict to the distance-2 coordinates.
- (d) The eigenvalues follow from (a). The splitting is the glue of the eigenlattices of V ∩ Z^84, which is
  7-unimodular. ∎

So g ≥ 36 means at most 26 extra relations, with the −4 part at most 8-dimensional; at g = 42 it is 2-dimensional.
g = 44 would make it 0, which Theorem 10.1 excludes.

*Check* (`scripts/code99_local_homology_check.py`, `results/code99/local_homology_bvls.txt`). On srg(243,22,1,2) at
p = 3, with eigenvalues 4 and −5:
- U is invariant and N² = 0 on V;
- the spectrum on V is exactly {4^110, −5^88};
- the local rank is 44 = global rank − 23;
- the local homology has dimension 110, the global value.

*Remark* (Laplacians). E = 7I − L, where L is the Laplacian of the weighted graph on the 24 star vertices whose edge
weights are the coefficients of Lemma 10.4(b). Every vertex of that graph has weighted degree 7.
- So G ≡ 2L − 2wwᵀ modulo 7. A pair's corank is the 7-rank of the sandpile group of this transport graph, plus its
  number of components minus one.
- The blocks of Proposition 10.7 are its components.
- Coranks 1 and 2 behave like those of sandpile groups of random graphs.
- Likewise Z ≡ 2L′ + 4J for the whole distance-2 structure.

**Proposition 10.10** (proved; rigidity up to g − 36 dimensions). A line pair has rank at most 22 = 24 − 2. Suppose its
rank is 22.
- Its residuals span a non-degenerate 22-space V₀.
- Every outer residual is z_u = v_u + w_u, with v_u fixed by the option of u (Theorem 10.8) and w_u ∈ V₀^⊥, of
  dimension n = g − 36.
- The matrix (w_u·w_{u′}) = Z_RR − B G⁺ Bᵀ has rank at most n.

So every g from 36 to 42 is the same finite problem: a line configuration, the options of its 60 outer vertices, and an
n-dimensional correction. Once n outer vertices are chosen, the correction is fixed up to binary choices.

*The obstruction at g = 36 is local* (observed; `results/code99/rigidity/rank22_random800_star0.txt`, engine option
`RIGID_SUB=star:P`).
- For a line pair of rank 22, already the 10 outer vertices of a single star cannot be placed. This holds for 729 of
  729 random sign-valid configurations, and for 40 of 40 with φ fixing the star's two points.
- Lines of rank 21 (one free coordinate) are no looser (`rank21_random200_star0.txt`).
  - With the class δ = −1 that g = 36 forces, they have about 380 options per label (265 to 460).
  - A single star is infeasible for 61 of the first 62 random sign-valid configurations of `rank21_random200.txt`. The
    62nd, an outlier with about 1000 options per label, is undecided after 2·10⁶ nodes. The other class gives 13 of 13.
  - Each extra corank adds a free coordinate, a factor 7 in options, and removes one through a relation condition. So
    the number of options stays near 400.

  *Corrected 10 December.* An earlier version said that a single star is placeable at rank 21 in general. That came
  from a run that hit its node limit on such an outlier.
- A first-moment count of conditions against freedom puts the contradiction at about 10, 15, 20 and 25 outer vertices
  for g = 36, 38, 40 and 42, all within the 60 of one line ("Levers tested" below).

*What remains.* The number of line configurations, about 10¹² up to symmetry, is the same for every g ≥ 36. The cost
of deciding one is not: at g ≥ 38 a single line already defeats exhaustive search ("Levers tested" below). A proof for
g ≥ 36 must avoid enumerating them, in one of two ways:
- classify the rare lines that admit a star;
- or prove, for every configuration, a lower bound on the rank of three or four stars around a vertex. These ranks
  must be at most m.

**What follows.** Let M be the 60 × 36 incidence matrix of the sets N(u) ∩ (N(v) ∪ X_x ∪ X_x′) ∖ {v, x, x′}.
- MᵀM is fixed by (μ, ν, φ) (Lemma 10.5) and has rational rank 34.
  - The 36 equations MᵀM·w = 0, obtained by summing Lemma 10.4(c), are implied by (b) (checked on 1500
    configurations).
  - So the equations at the 60 vertices constrain a relation only through the skeleton itself, not through counts.
- MMᵀ = 2J + 12I − A_R − A_R², where A_R is the 8-regular graph on those 60 vertices. So (μ, ν, φ) also fixes the
  spectrum of A_R, up to choosing a root of θ² + θ = 12 − λ for each eigenvalue λ of MᵀM.
- Suppose a line through v has both transports of type other than 2³, and no relation with α ≠ 0 modulo the star
  sums. Then the 24 residuals span 22 dimensions, so m ≥ 22 and g ≥ 36.
- Three stars (two on a line and one more) span 31 dimensions unless they carry further relations, and 31 would force
  g ≥ 45. So a 99-graph needs relations among the residuals of a few stars. The open question is whether the joint
  skeleton allows them.
- Status: for fixed (μ, ν, φ), CP-SAT neither finds nor excludes a joint skeleton within ten minutes in the instances
  tried, including the Hamming-type configuration. Configurations that violate the signs in Lemma 10.5 are
  infeasible at once, for example φ(P) = P′ with flat μ.
- When the pair is rigid (rank m), Theorem 10.8 closes this gap. The norm and product conditions are what CP-SAT was
  missing.

### Levers tested

Added 10 December (third part). Sixteen parallel exploratory searches tested levers for g ≥ 36 (`results/code99/explore2/`,
with the shared brief and every agent's scripts). None reaches g ≥ 36. "Observed" below means an exploratory
computation with basic checks on Paley(9), BvLS, H(7,3) and G₁₄₇, unless a script in `scripts/` is cited.

**The arithmetic lever: why divisibility against size fails.** The model is Chebyshev's argument, the lever behind
Alpöge's proof of the Riemann hypothesis (November 2026): a nonzero integer whose forced divisibility exceeds its size.
- *Local determinants* (proved; found independently three times; `scripts/code99_local_lattice.py`). Let m = g − 14.
  - V ∩ Z⁸⁴ has determinant det(U ∩ Z⁸⁴) = 2²¹·3⁸·5⁶, independent of g.
  - A₂ splits it into eigenlattices L₃(v) of rank 40 and L₋₄(v) of rank 30. At 2 the eigenvalue 3 is alone in its
    residue class among {12, −2, 0, 3, −4}, and at 3 and 5 the eigenvalue −4 is, so each of these primes goes to one
    side.
  - At 7 the glue has index 7^m, since N² = 7N on V.
  - Hence det L₋₄(v) = 2²¹·7^m and det L₃(v) = 3⁸·5⁶·7^m.
- *Direction principle* (proved; `explore2/a1-inventory`).
  - Minors, characteristic coefficients, resultants and Gram determinants of matrices congruent to S modulo 7 have
    7-adic valuation at least k − g − 1, which decreases with g. Their archimedean size is fixed by the spectrum, which
    does not see g. So they bound g only from below.
  - Eigenlattice determinants (det L_s = 9·7^g, det L₋₄(v) = 2²¹·7^m) do grow with g. An upper bound from them needs a
    full set of integral eigenvectors of geometric-mean norm below 5.2 (L_s at g = 36), resp. 6.8 (L₋₄(v) at m = 22).
    λ = 1 and μ ≤ 2 forbid that: a CP-SAT relaxation of the local constraints gives norms at least 14 (eigenvalue −4)
    and 12 (eigenvalue 3), and BvLS's shortest eigenvectors have norm 18 to 30 (observed).
  - So g is invisible at the archimedean place. An upper bound on g must come from relations modulo 7, which is the
    rank and rigidity route above, not from size. This is also why Milgram's formula, which works through Gauss sums
    and not through size, is the one arithmetic lever that bites (Theorem 10.1).
- *Consistent by construction.*
  - Proved: local Milgram on the even lattices L₃(v) and L₋₄(v) gives i^m·ε = 1, which is the global relation again.
    The 2-, 3- and 11-adic Smith structure of A, A − 3I and A + 4I does not depend on g. δ = (−1)^{g/2+1}, and W_v^⊥ is
    hyperbolic for every even g.
  - Observed: the Delsarte LP of C, with all forced words and C ⊆ C^⊥, is feasible for every even g from 34 to 42, in
    exact rational arithmetic and with slack of order 7^g.
- *A free filter* (observed). At g = 36 a rank-22 pair spans W_v^⊥, so its discriminant must be a non-square. Half of
  the rank-22 configurations fail this. `code99_rigidity.cpp` computes the class but does not yet use it at r = m.

**Counting** (proved identities, observed sizes; `scripts/code99_config_identities.py`).
- Over the configurations of a graph, ΣF = 3·Flat and Σ#{P : φ(P) = P} = 2·Flat. Here F counts the flat slots on the
  three edges of the line, and Flat = 4158 − n₃ is the global flat-slot count. The script checks both on Paley(9),
  BvLS, T(7) and T(5) × H(2,3).
- Every induced-subgraph count up to order 8 is pinned within a few percent, and the generic twisted configuration
  satisfies all of them. So no averaging argument yields an unavoidable class smaller than about 5·10¹¹.

**Three stars** (proved closed form, observed statistics; `explore2/b1-triple`, `b2-symmin`).
- For a line pair of rank 22 and a third star X_y, the triple rank is 22 + rank Σ. Here Σ is a 10 × 10 Schur
  complement with 𝟙 in its kernel.
- So g = 36 requires Σ = 0 for every triple, and g = 38, 40 and 42 require rank Σ ≤ 2, 4 and 6.
- The generic triple rank is 31. The extra corank behaves like that of a random symmetric matrix over GF(7), over
  19 456 legal triples.
- The lowest triple rank found, symmetric families included, is 27. That triple also fails the real condition below
  (λ₂ = 3.40).

**Deciding single lines** (observed; `explore2/b3-symplace`, `b4-rank21`, `b5-ncorr`).
- *g = 36.*
  - Symmetric rank-22 lines place no star either: 160 of 161 infeasible, the last undecided, for stabilisers of order
    2 to 24.
  - Structured families (flat matchings, φ = id or ′, transports of type 2³) also fail.
  - So at the level of a star, consistency does not select symmetry. Symmetry only lowers the rank: the largest
    stabilisers seen are 24 at rank 22, 144 at rank 21 and 768 at rank 20.
  - Rank-21 lines behave the same (above). A prototype for rank 20 with a non-degenerate span gives 30 of 30
    infeasible; the degenerate case is not covered.
- *g ≥ 38.*
  - A CSP for the correction of Proposition 10.10, validated on planted solutions, places single stars at n = 2, 4
    and 6.
  - Its refutation trees for a full line are estimated at 10¹³ to 10³⁸ nodes per configuration.
  - A first-moment count gives about 2700 options per label and 1.68 admissible adjacency values per pair. It puts the
    contradiction at about 10, 15, 20 and 25 outer vertices for g = 36, 38, 40 and 42, and the expected number of
    solutions for all 60 below 10⁻⁶⁵⁰.
  - So the contradiction is certain heuristically but out of reach of search.

**The real side** (proved statements, observed tests; `scripts/code99_real_side.py`, `explore2/b8-interlace`,
`b9-realrigid`).
- *Proposition* (proved). Let H be a set of vertices.
  - If x lives on H with A_H x = 3x and Σx = 0, then x, extended by zero, is an eigenvector of A. The reason:
    P_r = (44I + 11A − 2J)/77, so the compression (I − P_r)_{HH} = (33I − 11A_H + 2J)/77 depends only on A_H, is
    positive semidefinite, and has xᵀ(33I − 11A_H + 2J)x = 0. The same holds for −4 without the sum condition.
  - Hence 27I − 9A_H + J is positive semidefinite of rank at most 44, and 44I + 11A_H − 2J of rank at most 54.
  - The script checks the analogue on BvLS: every eigenvector of a random induced subgraph is global, and their number
    equals the bound.
- Each closed neighbourhood inside H supplies one such vector, f_u = (A + 4I)e_u. Take H to be N[v] with the stars of
  k lines.
  - That gives 2k vectors, against the |H| − 45 required.
  - So one line needs nothing, a line plus one star needs one extra exact eigenvector, and two lines need ten.
- Real rigidity.
  - The 39 vertices of a line pair span 36 dimensions on each side.
  - Every outer vertex is its projection plus a correction in R⁸ (the −4 side) or R¹⁸ (the 3 side). The Gram matrices
    of the corrections are positive semidefinite of rank at most 8 and 18.
  - This holds for every g.
- Tests.
  - Random legal completions of a line plus one star all violate positive semidefiniteness: 27 of 27, with λ₂ between
    3.28 and 3.52. G₁₄₇ fails at that stage too.
  - Completions that pass do exist. When the pair's real rank drops to 35 (0.2% of rank-21 and 1.9% of rank-20 pairs),
    exact witnesses are found at once. For generic pairs a count suggests 10⁴ to 10⁶ exact completions.
  - In dimension the real test is the 7-adic one at n = 8, that is at "g = 44", plus positivity. It does not reach
    g ≥ 36 on its own.

**Positive control** (observed; `explore2/b7-bvls`).
- Every line of BvLS is flat (μ = ν = ′, φ = id).
- On BvLS a necessary rank test keeps the true line-plus-star configuration and rejects 180 of 180 random ones.
- So tests like the 729/729 at g = 36 do separate true configurations from generic ones. What they cannot reach is
  the rare configurations.

**Where this leaves g ≥ 36.** Every lever that sees only parameters or sizes is consistent by construction. Every local
test decides generic configurations heuristically, but cannot be run on all of them. What remains is the two routes
above:
- classify the rare lines (low rank, symmetric, or real-degenerate) that survive the local tests;
- or find a structural reason why Σ ≠ 0.

## Reproduce

    python3 scripts/code99_local.py                 # Theorem 4.2: rank 14, relation, norms 2, products
    python3 scripts/code99_lattice_check.py         # Theorem 3.1 on Petersen and srg(26,10,3,4)
    python3 scripts/code99_validate.py              # solver validation (16 cases)
    python3 scripts/code99_residual.py 2 sq 1000000 # and 2 nonsq, 4 sq, 4 nonsq, 6 sq, 6 nonsq
    python3 scripts/code99_pair_rank.py             # Gram rank of N[v] u N[u] over all matchings
    python3 scripts/bvls_code.py                    # BvLS graph and its code at 3
    python3 scripts/code99_star_relations.py        # §7: star ranks, mu-skeleton, Theorems 7.3-7.4
    python3 scripts/code99_star_relations_sat.py    # §7: independent SAT check of Theorem 7.3 (--all adds 2^3)
                                                    #     (results/code99/star_relations_sat_222.log)
    python3 scripts/code99_two_star_rank.py         # §7: joint rank of two stars on a line (observation)
    python3 scripts/code99_two_star_dfs_prep.py odd results/code99/two_star_dfs_odd.dat
    gcc -O2 -o two_star_dfs scripts/code99_two_star_dfs.c
    ./two_star_dfs 12 results/code99/two_star_dfs_odd.dat   # Theorem 10.2, seconds (results/code99/two_star_dfs_T12.txt)
    ./two_star_dfs 14 results/code99/two_star_dfs_odd.dat   # Corollary 10.3, about an hour (two_star_dfs_T14.txt)
    python3 scripts/code99_two_star_dfs_all_prep.py results/code99/two_star_dfs_all.dat
    gcc -O2 -o two_star_dfs_all scripts/code99_two_star_dfs_all.c
    ./two_star_dfs_all 14 results/code99/two_star_dfs_all.dat 0 11 0 99999 0   # Theorem 10.2, minutes (two_star_dfs_all_T14.txt)
    ./two_star_dfs_all 15 results/code99/two_star_dfs_all.dat 0 11             # ranks <= 15 (two_star_dfs_all_T15.txt)
    gcc -O2 -o two_star_dfs_leaves scripts/code99_two_star_dfs_leaves.c
    ./two_star_dfs_leaves 16 results/code99/two_star_dfs_all.dat <list of "x b">   # all leaves of rank <= 16
    python3 scripts/code99_pair_forced.py           # Theorem 10.2: every rank <= 16 leaf excluded (pair_forced.txt)
    ./two_star_dfs_leaves 18 results/code99/two_star_dfs_all.dat results/code99/rung32/partI.txt > leaves18_partI.txt   # Corollary 10.3, I = 0,1,2
    python3 scripts/code99_rung32_filter.py WORKDIR    # Proposition 10.6 at m = 18 (filter18_log.txt)
    g++ -O2 -o codimcheck scripts/code99_rung32_codimcheck.cpp   # C++ port of the filter (rank-14 codim-2 search)
    python3 scripts/code99_rung32_codim.py WORKDIR/survivors_codim.txt   # SURVIVE(codim1) leaves
    ./rigidity --leaves results/code99/two_star_dfs_all.dat results/code99/rung32/survivors.txt 18   # SURVIVE leaves
    python3 scripts/code99_rung32_verify.py WORKDIR filter18_log.txt survivors.txt survivors_rigidity.txt   # completeness
    python3 scripts/code99_pair_relations.py        # §10: Lemma 10.4(b), aggregates, Lemma 10.5 on srg(243,22,1,2)
    g++ -O2 -o rigidity scripts/code99_rigidity.cpp  # Theorem 10.8 (results/code99/rigidity/README.md)
    ./rigidity results/code99/rigidity/undecided34.txt 20      # the 46 CP-SAT-undecided m = 20 samples: all excluded
    ./rigidity --leaves results/code99/two_star_dfs_all.dat results/code99/rigidity/rung32_needed_cpsat.txt 18
    RIGID_DUMP=dump.txt ./rigidity results/code99/rigidity/check_config.txt 20
    python3 scripts/code99_rigidity_check.py results/code99/rigidity/check_config.txt dump.txt   # Prop 10.7, Thm 10.8 checks
    python3 scripts/code99_local_homology_check.py   # Theorem 10.9 on srg(243,22,1,2) at p = 3
    RIGID_SUB=star:0 ./rigidity results/code99/rigidity/rank22_random800.txt 22   # one star at g = 36 (Prop 10.10 remark)
    RIGID_SUB=star:0 ./rigidity results/code99/rigidity/rank21_random200.txt 22 -1 2000000   # rank-21 lines at g = 36
    python3 scripts/code99_local_lattice.py          # §10 "Levers tested": det(V cap Z^84) = 2^21 3^8 5^6
    python3 scripts/code99_config_identities.py small   # counting identities (also: bvls, mixed)
    python3 scripts/code99_real_side.py              # the real side: induced eigenvectors are global (BvLS), pair ranks
    python3 scripts/todd_coxeter.py                 # coset enumeration, self-test
    python3 scripts/code99_uniform_rules.py         # §8: Theorem 8.1 (F21, Z7 and random rules)
    python3 scripts/code99_twisted147.py 2000       # §8: G_147 and closing its ball (strong; weak 2000 s)

## Sources

Golay, Proc. IRE 37 (1949); Lloyd (1957); Assmus–Mattson, J. Combin. Theory 6 (1969); Pless, J.
Combin. Theory 5 (1968); Delsarte–Goethals, J. Combin. Theory A 18 (1975); Tietäväinen, SIAM J. Appl.
Math. 24 (1973); van Lint (1973); Berlekamp–van Lint–Seidel, in *A Survey of Combinatorial Theory*
(1973); Milgram (see Milnor–Husemoller, *Symmetric Bilinear Forms*); Conway–Sloane, *Sphere
Packings, Lattices and Groups*; Behbahani–Lam, Discrete Math. 311 (2011); Crnković–Maksimović,
Contrib. Discrete Math. 15 (2020); Cesarz–Woldar, Algebr. Comb. 8 (2025); Greaves–Iverson–Jasper–Mixon,
arXiv:2012.13642 (Theorem 4.6, g ≤ 44); informal: GitHub YesterdaysLemon/conway-99-research, "Wave 66" (§10 Remark).
