# The mod-7 code of the open members

Working notes, 8 December 2026. They continue [CODE99.md](CODE99.md) and [THREE_AND_SEVEN.md](THREE_AND_SEVEN.md).

**Setting.** The family srg(2m² + 1, 2m, 1, 2) has five feasible members, m = 2, 7, 11, 56, 497. The open ones are
m = 7, 56, 497 (v = 99, 6273, 494019): exactly the members with 7 | m (THREE_AND_SEVEN.md §1). CODE99.md studied
the GF(7) code of a putative 99-graph. This note asks two things: which of those facts hold for all three open
members, and what the code says about existence.

Notation. A is the adjacency matrix, S = J − I − 2A the Seidel matrix, r and s the eigenvalues other than k, and
d = r − s, so d² = 8m − 7. A *Seidel matrix* is any symmetric matrix with zero diagonal and entries ±1 off it.
*Switching* replaces S by DSD with D diagonal ±1; the *two-graph* of S is the set of triples {i, j, k} with
S_ij S_jk S_ki = −1, a switching invariant.

**Scope.** Everything here is 7-adic: congruences for S, the GF(7) code, and its lift to Z/49. The note does not
use the code's dimension as a search ladder, genus or theta-series invariants, grids, or arguments that some
substructure must exist.

Status labels as in CODE99.md: **proved**, **observed** (exact computation), **cited**.

---

## 0. Short answer

1. **For 99, existence is a congruence modulo 49 (new, proved; Theorem 3.1).** Let S be any Seidel matrix of
   order 99. If S² ≡ 0 (mod 49), then S is switching equivalent to the Seidel matrix of a 99-graph or of its
   complement. Nothing about valencies is assumed. Equivalently: a 99-graph exists if and only if some two-graph
   on 99 points has every pair of points in 24 or 73 triples (Corollary 3.3). The proof is short and elementary.
2. **Modulo 7 alone it fails (new, proved by exact computation; Proposition 3.5).** There is a Seidel matrix of
   order 99 with S² ≡ 0 (mod 7) that is not a member. It is built from the Paley graph on 49 points. Its
   switching class contains a graph whose valencies are all divisible by 7 and which has λ ≡ 1, μ ≡ 2 (mod 7) on
   every pair, but no regular graph at all.
3. **The mod-7 criterion is uniform (proved; Theorem 2.1).** For each open member, a 2m-regular graph on 2m² + 1
   points is a member if and only if S² ≡ 0 (mod 7). Its core is GIJM's Theorem 4.5 (item 6).

   So for 99 there are two ways to complete the condition S² ≡ 0 (mod 7): add the valency 14, or add the second
   7-adic digit. Each one alone decides. Without either, item 2 shows the condition does not decide.
4. **The two worlds square to zero in different places (proved; Theorem 2.4).** At the special prime 7, the
   Seidel matrix itself satisfies S² ≡ 0 (mod 49). At the special prime 3, the bordered matrix does:
   B² ≡ 0 (mod 9). The rule n ≡ 1 (mod p), for the number n of frame vectors, decides which. The smallest member of
   each world is rigid under its congruence: the 3 × 3 grid at 3, and the 99-graph at 7 (Theorem 3.1). In the
   3-world the rigid object exists and is unique. In the 7-world it is Conway's problem.
5. **The local structure is uniform (proved; §4).** CODE99.md's local computations hold for all three open members,
   with 2m in place of 14. That covers the inverse of the local Gram matrix, the relation 4y_v + Σ y_x = 0,
   projections of norm 2, and five classes of products with closed-form counts. The neighbourhood space is elliptic
   when m is odd (99, 494019) and hyperbolic when m is even (6273). The fractional reconstruction theorem holds
   verbatim for all three.
6. **Literature (cited).** Greaves, Iverson, Jasper and Mixon (arXiv:2012.13642, *GIJM* below) define mod-p
   strongly regular graphs and relate them to frames over finite fields. At p = 7 this is the frame picture of
   CODE99.md: their Theorem 4.6(c),(d) is CODE99.md Theorem 4.1 (⇒) with the bound 44. Proposition 3.5 meets the
   necessary condition they give at p = 7 without being a member.
7. **Not solved.** No obstruction was found. For 99 the question is now exactly whether the second 7-adic digit of
   S² can vanish. Nothing here decides that, and what a construction could start from remains unknown.

---

## 1. Arithmetic of the open members

**Proposition 1.1** (proved; Part A of `scripts/mod7_code.py`). Let 7 | m, that is, m ∈ {7, 56, 497}.
1. d = 7e and m = 7n with 8n = 7e² + 1. So (e, n) = (1, 1), (3, 8), (9, 71). Hence n ≡ 1 (mod 7),
   m ≡ 7 (mod 49), v ≡ 99 (mod 686) and v ≡ 1 (mod 49).
2. S² = d²I + cJ with c = v − 4k + 2λ + 2μ = 2m² − 8m + 7, and 49 | c. So S² = 49(e²I + c′J) with
   c′ = 1, 119, 10001.
3. Sj = 2m(m − 2)·j, that is 70j, 6048j, 492030j. In all three cases 2m(m − 2) ≡ 21 (mod 49).
4. S²/49 is invertible over Z/7. Its eigenvalues are e² ≡ 1, 2, 4 on j^⊥ and 2 on j.

*Proof.*
- (1) d² ≡ m (mod 7), so 7 | m ⟺ 7 | d. Then 8m = 49e² + 7, and 8 ≡ 1 gives n ≡ 1 (mod 7). So m = 7n ≡ 7
  (mod 49) and v = 98n² + 1 ≡ 99 (mod 686).
- (2) S has eigenvalue 2m(m − 2) on j and ∓d on the r- and s-eigenspaces. So S² = d²I + cJ with
  c = ((2m² − 4m)² − d²)/v = 2m² − 8m + 7. With m = 7n, c = 7(14n² − 8n + 1) and 14n² − 8n + 1 ≡ 1 − n ≡ 0.
- (3), (4) 2m(m − 2)/7 = 2n(7n − 2) ≡ 10 ≡ 3 (mod 7), and 3² ≡ 2. ∎

Part B of the script records a dilation identity: when t | d, A = ((t − 1)/2)I + tY, where Y carries the
eigenvalues of the member with d/t. For 99 and t = 7, Y = (A − 3I)/7 has the eigenvalues 0 and −1 of the triangle,
and Y(Y + I) = (2/49)J. This is the mod-7 collapse r ≡ s ≡ 3, written over the rationals.

## 2. The mod-7 criterion

**Theorem 2.1** (proved; (2) ⟺ (4) is the case p = 7 of GIJM Theorem 4.5). Let 7 | m and let Γ be a
2m-regular graph on 2m² + 1 points. The following are equivalent:
1. Γ is an srg(2m² + 1, 2m, 1, 2);
2. S² ≡ 0 (mod 7);
3. (A − 3I)² ≡ 2J (mod 7);
4. every two adjacent points have ≡ 1 and every two non-adjacent points ≡ 2 (mod 7) common neighbours.

*Proof.*
- For any k-regular graph, S² = (v − 2 − 4k)J + I + 4A + 4A². With k ≡ 0 and v ≡ 1 (mod 7) this is
  S² ≡ 4(A − 3I)² − J, and 4·2 ≡ 1. So (2) ⟺ (3).
- (3) says A² ≡ 2J − 2I − A. Its diagonal holds because k ≡ 0. Off the diagonal it is (4).
- (4) ⟹ (1) by counting. Fix a point x. Its numbers of common neighbours with the other points add up to
  k(k − 1) = 2m(2m − 1), since each neighbour of x has 2m − 1 further neighbours. By (4) each of the 2m
  neighbours contributes at least 1, and each of the 2m² − 2m non-neighbours at least 2. That is already
  2m + 2(2m² − 2m) = 2m(2m − 1). So every count is exactly 1 or 2.
- (1) ⟹ (4) is clear. ∎

So the open members are exactly the 2m-regular graphs on 2m² + 1 points whose Seidel matrix is self-orthogonal
modulo 7: whose GF(7) code (the row space of S, CODE99.md §1) is self-orthogonal.

The valency matters. For a k-regular graph with 7 | k the same count gives k² ≥ 2(v − 1) = 4m². So k ≥ 2m, with
equality exactly for members. Larger valencies occur: the complement of a member has valency 2m² − 2m and the same
S².

**Proposition 2.2** (switching form; proved). Let 7 | m. A switching class of Seidel matrices of order 2m² + 1
contains a member if and only if S² ≡ 0 (mod 7) and S has a ±1 eigenvector for the eigenvalue 2m(m − 2).

*Proof.* S² ≡ 0 is switching invariant. The graph with Seidel matrix DSD is 2m-regular exactly when
S(Dj) = 2m(m − 2)·Dj. Apply Theorem 2.1. ∎

**Proposition 2.3** (descendants; proved). Let Γ be an open member and x a point. Switch so that x is isolated,
and delete x. The resulting graph Δ_x on 2m² points has:
- valency 2m² − 4m + 3 at the 2m former neighbours of x, and 4m − 4 at the other points, both ≡ 3 (mod 7);
- λ ≡ 4 and μ ≡ 5 (mod 7) on all pairs.

So Δ_x is a non-regular (2m², 3, 4, 5)-SRG₇ in the sense of GIJM Definition 4.1. In their terms it is the object
of their Theorem 4.3 with a = c = 0: the bordered matrix [[0, jᵀ], [j, S_x]] is the Gram matrix of a
(0, 1, 0)-equiangular tight frame.

*Proof.*
- A former neighbour keeps its one neighbour inside N(x). It trades its 2m − 2 neighbours outside N[x] for its
  2m² − 4m + 2 non-neighbours there.
- Every other point loses its μ = 2 neighbours in N(x) and gains the remaining 2m − 2 points of N(x).
- The switched matrix is [[0, jᵀ], [j, S_x]], and its square is ≡ 0 (mod 7). This gives S_x j ≡ 0 and
  S_x² ≡ −J. Expanding S_x² entrywise, with valencies ≡ 3 and order ≡ 0, gives A_yz + (A_x²)_yz ≡ 5 for y ≠ z. ∎

**Theorem 2.4** (two worlds; proved, with GIJM Proposition 2.10 and Theorems 4.4 and 4.6).
1. For the open members (special prime 7), the Seidel matrix itself squares to zero modulo 49:
   S² = 49(e²I + c′J).
2. For the members with 3 | d (m = 2, 11, 56, 497; special prime 3), the bordered matrix B = [[0, jᵀ], [j, S]]
   squares to zero modulo 9.
3. The placement is forced. A (0, 1, 0)-ETF of n vectors over F_p is a Seidel-type Gram matrix G with G² ≡ 0
   (mod p). It needs n ≡ 1 (mod p): that is GIJM Proposition 2.10 with a = c = 0, and directly, the diagonal of G²
   is n − 1. Now v ≡ 1 (mod 7) but v ≡ 0 (mod 9). So at 7 the frame is the graph itself (n = v, GIJM Theorem 4.6),
   and at 3 it needs one more vector (n = v + 1, GIJM Theorem 4.4).

*Proof.*
- (1) is Proposition 1.1.
- (2) B² = [[v, 2m(m − 2)jᵀ], [2m(m − 2)j, d²I + (c + 1)J]] with c + 1 = 2(m − 2)². When 9 | d², 8m ≡ 7
  (mod 9), so m ≡ 2 (mod 9). Then v = 2m² + 1, 2m(m − 2), c + 1 and d² are all divisible by 9.
- (3) is as stated. ∎

So in the 3-world a member is a *descendant* of a two-graph whose matrix squares to zero mod 9. In the 7-world the
member's own two-graph squares to zero mod 49.

**The smallest member of each world is congruence-rigid.**
- *At 3* (proved; Part E4 of `scripts/mod49_rigidity.py`). Let B be a Seidel matrix of order 10 with B² ≡ 0
  (mod 9). The off-diagonal entries of B² are even and at most 8 in absolute value, so they vanish: B² = 9I.
  Hence B is the conference two-graph on 10 points, and its descendants are the 3 × 3 grid.
- *At 7* (Theorem 3.1). Every Seidel matrix of order 99 with S² ≡ 0 (mod 49) comes from a 99-graph.

The mechanism and the shape are the same. At 3 the rigid object exists and is unique; at 7 it is the open
problem.

**Which GIJM theorems apply where** (Part A; "dim" is GIJM's frame dimension, the rank of the Gram matrix mod p).
At every special prime the frame parameters are (0, 1, 0), since 2r + 1 = d and 2(r − s) = 2d.

| member | p = 3 | p = 5 | p = 7 |
|---|---|---|---|
| 9 | Thm 4.4: n = 10, (0,1,0), dim ≤ 5 *special* | Thm 4.4: (3,1,1), dim = 5 | Thm 4.4: (3,1,6), dim = 5 |
| 99 | — | Thm 4.4: n = 100, (2,1,4), dim = 45 (their Example 5.5) | Thm 4.6: n = 99, (0,1,0), dim ≤ 44 *special* |
| 243 | Thm 4.4: n = 244, (0,1,0), dim ≤ 111 *special* | — | Thm 4.6: n = 243, (2,1,4), dim = 111 |
| 6273 | Thm 4.4: n = 6274, (0,1,0), dim ≤ 2993 *special* | — | Thm 4.6: n = 6273, (0,1,0), dim ≤ 2992 *special* |
| 494019 | Thm 4.4: n = 494020, (0,1,0), dim ≤ 243105 *special* | Thm 4.4: (3,1,1), dim = 243105 | Thm 4.6: n = 494019, (0,1,0), dim ≤ 243104 *special* |

## 3. Modulo 7 versus modulo 49 at 99

**Theorem 3.1** (mod-49 rigidity; proved, new as far as we know). Let S be a Seidel matrix of order 99 with
S² ≡ 0 (mod 49). Then there are a diagonal ±1 matrix D and ε ∈ {±1} such that εDSD is the Seidel matrix of an
srg(99, 14, 1, 2). Equivalently, S² = 49·D(I + J)D.

No regularity, valency or sign pattern is assumed: all three come out of the congruence. The proof uses one lemma.

**Lemma 3.2** (coherence; elementary). Let E be a Seidel matrix of order n ≥ 4. If 2I + E is positive
semidefinite, then E = D(J − I)D for a diagonal ±1 matrix D.

*Proof.*
- Write 2I + E as the Gram matrix of vectors c₁, …, c_n: norms 2, products ±1.
- Suppose a triple u, w, x is incoherent: E_uw E_wx E_xu = −1. Put ε₁ = E_xu and ε₂ = E_xw. Then

      |c_x − ε₁c_u − ε₂c_w|² = 6 − 2 − 2 + 2·E_xu E_xw E_uw = 0,

  so c_x = ε₁c_u + ε₂c_w.
- A fourth vector c_y then has c_y·c_x = ε₁E_yu + ε₂E_yw ∈ {0, ±2}, not ±1.
- So for n ≥ 4 every triple is coherent. Switching with D₁₁ = 1 and D_ii = E_1i turns E into J − I. ∎

For n = 3 the incoherent triple is a genuine exception (Part E2 checks n = 3, …, 7 exhaustively).

*Proof of Theorem 3.1.*
- Every diagonal entry of S² is 98. Every off-diagonal entry is a sum of 97 terms ±1, so it is odd and at most 97
  in absolute value. If it is divisible by 49 it is ±49. So S² = 49(2I + E) for a Seidel matrix E.
- S² = SᵀS is positive semidefinite, so 2I + E is too. By Lemma 3.2, E = D(J − I)D, and S² = 49·D(I + J)D.
- Then (DSD)² = 49(I + J). By CODE99.md Lemma 1.2, DSD is the Seidel matrix of a 99-graph or of its complement,
  and the complement's Seidel matrix is the negative. ∎

**Corollary 3.3** (two-graph form; proved). For a pair {i, j}, let t_ij be the number of triples of the two-graph
of S that contain it. Then S_ij·(S²)_ij = 97 − 2t_ij. Hence, for a two-graph on 99 points:
- S² ≡ 0 (mod 7) if and only if every pair lies in a number of triples ≡ 3 (mod 7);
- S² ≡ 0 (mod 49) if and only if every pair lies in 24 or 73 triples.

So a 99-graph exists if and only if there is a two-graph on 99 points in which every pair lies in 24 or 73
triples. In that case the pairs lying in 73 triples form a 99-graph or the complement of one, and the two-graph is
the two-graph of that graph.

*Proof.* S_ij(S²)_ij = Σ_k S_ij S_jk S_ki is the number of k for which {i, j, k} is not a triple, minus the number
for which it is. The rest is Theorem 3.1 and the computation t_ij = (97 − 49·S_ij)/2 for S = S_Γ, which is 73 on
edges and 24 on non-edges. For −S_Γ the two values swap. ∎

**Remark 3.4** (other sizes; proved; Parts E3 and E5). The proof works whenever the order is n = 2q + 1, q is odd
and the modulus is q.
- The congruence S² ≡ 0 (mod q) leaves only ±q off the diagonal, and Lemma 3.2 gives S² = q·D(I + J)D.
- Then DSD commutes with J, so DSD·j = σj with σ² = 2q(q + 1). On j^⊥ its eigenvalues are ±√q, and its trace is
  0. If q is not a square, the trace forces σ = 0, which is impossible. So q = p², and 2(p² + 1) must be a square.
- That is a negative Pell equation: p = 1, 7, 41, 239, 1393, 8119, 47321, … (Part E5 lists all odd p < 10⁵).
- p = 7 gives n = 99 and Theorem 3.1. p = 41 gives n = 3363: a Seidel matrix of order 3363 with S² ≡ 0
  (mod 1681) comes from an srg(3363, 492, 71, 72) or its complement. That parameter set passes integrality, the
  Krein conditions and the absolute bound; its existence is not addressed here.
- At other sizes there are no solutions at all. For example, no Seidel matrix of order 7 has S² ≡ 0 (mod 3).
  Part E3 checks this over all 2¹⁵ representatives, with a positive control (the bordered Paley(9), order 10, is
  found by the same detector). It is a test that could have failed.

Inside the family, an analogue of Theorem 3.1 needs S² = m²·D(I + J)D, i.e. d² = c = m². That means
m² − 8m + 7 = 0, so m = 7 (or the trivial m = 1). Theorem 3.1 is special to 99 (Remark 3.8).

**Proposition 3.5** (modulo 7 is not enough; proved by exact computation, Part E1). Let Q be the Seidel matrix of
the Paley graph on F₄₉, and S₁ = [[0, jᵀ], [j, Q]] the conference matrix of order 50. Let T be the union of three
parallel lines of F₄₉ in a direction that is a square (21 points), and a = (−1, 1 − 2·1_T) ∈ {±1}⁵⁰. Put

    S = [[S₁, a jᵀ], [j aᵀ, Q]]        (order 99: a point ∞, then two copies of F₄₉).

Then:
1. S₁a = −7a, and

       S² = [[49(I + aaᵀ), −7ajᵀ], [−7jaᵀ, 49(I + J)]].

   So S² ≡ 0 (mod 7). S² ≢ 0 (mod 49) exactly on the 2·50·49 entries between the two blocks, which are ±7.
2. In two-graph form, pairs inside a block lie in 24 or 73 triples, and pairs across lie in 52.
3. Switching by x = (a, −(1 − 2·1_T)) gives a graph with valencies 28 (21 points), 56 (50 points) and 77
   (28 points), all divisible by 7, and λ ≡ 1, μ ≡ 2 (mod 7) on every pair: a (99, 14, 1, 2)-SRG₇ that is not
   regular.
4. S has eigenvalues ±7 on a 97-dimensional subspace, and the two irrational roots of x² + 7x − 2450 on
   span{(a, 0), (0, j)}. A k-regular graph in the switching class would need the even integer 98 − 2k as an
   eigenvalue, with a ±1 eigenvector. So no graph in the switching class is regular, and none is a member.
5. As a (0, 1, 0)-ETF over F₇ (GIJM) its frame has dimension rank₇ S = 32 and is hyperbolic.

*Proof.*
- The Paley graph on F₄₉ is the net of the four square directions, a conference graph: Qj = 0 and Q² = 49I − J. A
  point off T has 9 neighbours in T and a point of T has 12. This gives S₁a = −7a.
- The blocks of S² follow from aᵀa = 50 and Qj = 0. Item 2 follows from Corollary 3.3: across the blocks
  S_ij(S²)_ij = a_i·(−7a_i) = −7, so t = 52.
- For item 4, S maps span{(a, 0), (0, j)} to itself by the matrix [[−7, 49], [50, 0]]. S² − 49I has rank 2 with
  that span as column space, so S² = 49I on the orthogonal complement. The discriminant of x² + 7x − 2450 is 9849,
  not a square.
- Items 3 and 5 are exact computations. Part E1 checks every item. ∎

**Remark 3.6** (what tells Proposition 3.5 apart from a member; observed).
- It passes every test in this note that stops at mod 7:
  - the mod-7 code is self-orthogonal;
  - the mod-7 parameters are those of the 99-graph;
  - the frame dimension 32 is even and inside the window 26 ≤ g ≤ 44 that a 99-graph must satisfy (CODE99.md
    Theorems 3.1 and 7.4).
- In particular it meets GIJM's necessary condition at p = 7 (Theorem 4.6(d): a (0, 1, 0)-ETF of 99 vectors in
  dimension at most 44). That condition cannot exclude the 99-graph by itself.
- Among F₇-invariants, what separates it from a member is the type of its frame space: hyperbolic here, elliptic
  for every 99-graph (CODE99.md Theorem 3.2). Part E6 runs over all the choices in the construction: the 70 nets
  of AG(2, 7) with four parallel classes in the role of Paley(49), a second block, the direction and number of
  lines in T, and the sign at ∞. All 2240 resulting matrices are hyperbolic of dimension 32.
- The type is a genus-type invariant, so this is recorded as a fact, not proposed as a route. Whether a mod-7
  non-member with elliptic frame space exists is not known. Finding one would show that the type is not what
  separates the first digit from the second.

**Remark 3.7** (the lift to Z/49, and why lattices see nothing; proved).
- For a 99-graph, the row module of S over Z/49 is a self-dual code. S² ≡ 0 (mod 49) makes it self-orthogonal.
  Its size is 7⁹⁹ because the 7-adic Smith form of S is 1^g 7^(99−2g) 49^g, which S² = 49(I + J) forces.
- Its Construction-A lattice Λ = (1/7)(SZ⁹⁹ + 49Z⁹⁹) is unimodular. It contains the lattice spanned by the rows
  of S/7, whose Gram matrix is I + J. That is the root lattice A₉₉ in its star basis e₀ − e_i.
- The index is 10, and A₉₉ has exactly one unimodular overlattice of index 10 (glue generated by the class [10] of
  its discriminant group Z/100; it is odd). So Λ is the same lattice for every 99-graph. Invariants of Λ, such as
  its theta series, carry no information.
- What carries the information is the embedding: the star basis must go to vectors with one coordinate 0 and all
  others ±1/7.
- The 3-world has the same picture one prime down. The Seidel matrix of the Petersen graph is the conference
  matrix of order 10. Its Smith form is 1⁴3²9⁴, and its Z/9 row module is self-dual (Part D of
  `scripts/mod7_code.py`).

**Remark 3.8** (what kind of statement Theorem 3.1 is).
- The first step is pinning: 49 is more than a third of 97, so the congruence leaves ±49 as the only value of each
  entry. The content is the second step: positive semidefiniteness fixes all the signs, and with them regularity
  and the valency.
- This is why the theorem is special to 99. For 6273 and 494019 the 7-adic part of S² is also 49
  (S² = 49(e²I + c′J) with e² ≢ 0 mod 7). But entries of S² can be as large as v − 2, so a congruence modulo 49
  pins nothing, and the proof gives nothing. A modulus that pins must exceed (v − 2)/3. Such congruences exist
  (for 6273, S² ≡ 441I (mod 5831) forces a member up to switching and sign, by the same proof), but 5831 = 7³·17 is
  not a 7-adic modulus. It is the exact equation in disguise.
- At 99 the natural 7-adic modulus happens to be large enough, because there c = d² = 49. So for 99, and only for
  99, existence is a purely 7-adic question: the first two digits of S².

## 4. Local structure, uniformly

Let 7 | m, let Γ be a member, and fix a point v. Its 2m neighbours lie on m lines through v. Let P be the
line-mate involution on N(v), so the Seidel matrix of N(v) is T = J − I − 2P. Because λ = 1 and μ = 2, the points
at distance 2 correspond bijectively to pairs of neighbours on distinct lines: the *label* of w is its two
neighbours in N(v). Work in the frame model of CODE99.md §4: vectors y_u over F₇ with y_u·y_w = S_uw.

**Theorem 4.1** (proved; Part C of `scripts/mod7_code.py` checks every item for m = 7, 56, 497, with m = 2 and 11
as negative controls).
1. T⁻¹ ≡ 5I + 4P + 3J (mod 7).
2. det T = (2m − 3)(−3)^(m−1) ≡ (−3)^m, which is 4, 2, 2 for m = 7, 56, 497. So N(v) spans a non-degenerate
   2m-space W_v with (−1)^m·det T ≡ 3^m. Since 3 is not a square mod 7, W_v is elliptic when m is odd (99, 494019)
   and hyperbolic when m is even (6273).
3. 4y_v + Σ_{x∼v} y_x = 0.
4. A point w at distance 2 projects onto W_v with norm 2, and its residual has norm 5 ≠ 0. Hence the code has
   dimension at least 2m + 1.
5. Let w and w′ be at distance 2 from v, with labels L and L′. Let α = |L ∩ L′|, and let β be the number of points
   of L whose line-mate is in L′. Then the projections satisfy w₀·w₀′ ≡ 4 + 6α + 2β, and the five classes occur
   with these counts (unordered pairs):

   | (α, β) | (1, 1) | (1, 0) | (0, 2) | (0, 1) | (0, 0) |
   |---|---|---|---|---|---|
   | w₀·w₀′ mod 7 | 5 | 3 | 1 | 6 | 4 |
   | pairs | 2m(m−1) | 4m(m−1)(m−2) | m(m−1) | 4m(m−1)(m−2) | 2m(m−1)(m−2)(m−3) |

   For m = 7 these are the 84, 840, 42, 840 and 1680 of CODE99.md Theorem 4.2(c).

*Proof.* Use P² = I, PJ = JP = J and J² = 2mJ ≡ 0.
- (1) (J − I − 2P)(5I + 4P + 3J) has coefficient 5 + 4 − 3 − 6 = 0 on J (the term 6mJ vanishes), −5 − 8 ≡ 1 on I
  and −4 − 10 ≡ 0 on P.
- (2) T has eigenvalue 2m − 3 on j, −3 on the other m − 1 vectors fixed by P, and 1 on the m vectors negated by P.
  A 2t-space is hyperbolic exactly when (−1)^t·det is a square. Here (−1)^m(−3)^m = 3^m, and 3 is a non-square
  mod 7.
- (3) Pair with each y_u. The sum 4S_vu + Σ_{x∼v} S_xu is −2m when u = v, −4 − 1 + (2m − 2) = 2m − 7 when u ∼ v,
  and 4 − 2 + (2m − 2) = 2m when u is at distance 2. All are ≡ 0, and the y_u span a non-degenerate space.
- (4) Let ℓ ∈ {±1}^(2m) be the row of S from w to N(v): −1 on the label, +1 elsewhere. Then ℓᵀℓ = 2m ≡ 0,
  ℓᵀPℓ = 2m − 8 ≡ −1 and jᵀℓ = 2m − 4 ≡ 3. So ℓᵀT⁻¹ℓ ≡ −4 + 3·9 ≡ 2. Since y_w is isotropic, its residual has norm
  −2 ≡ 5. A non-zero residual means W_v is not the whole space.
- (5) ℓᵀℓ′ = 2m − 8 + 4α, ℓᵀPℓ′ = 2m − 8 + 4β and jᵀℓ = jᵀℓ′ = 2m − 4. So
  ℓᵀT⁻¹ℓ′ ≡ 5(4α − 8) + 4(4β − 8) + 3·16 ≡ 4 + 6α + 2β. The counts are elementary, since every pair on distinct
  lines is a label exactly once. They add up to the binomial coefficient C(2m(m − 1), 2). ∎

For m = 7, det T = 11·3⁶ as in CODE99.md Theorem 4.2(a).

The twisted geometry G₁₄₇ of CODE99.md §8 looks like a 99-graph up to radius 2. The identities of items 1, 3, 4
and 5 hold at its base point, and the relation of item 3 fails at every point at distance 3 (Part D). So these
identities are exactly as local as they claim to be.

**Theorem 4.2** (fractional reconstruction, uniform; proved by the proof of CODE99.md Theorem 2.1 with 2m for 14).
Let 7 | m, and let C be a self-orthogonal code over GF(7) of length 2m² + 1. A *distinguished codeword* has one 0,
2m entries 4 and 2m² − 2m entries 3. For each coordinate i, let π_i be a probability distribution on a set W_i of
distinguished codewords with 0 at i, independent across i. Let X_ij be the probability that coordinate j is a 4.
If every column of X sums to 2m, then every π_i is a point mass, and the 4-positions are the neighbourhoods of an
srg(2m² + 1, 2m, 1, 2).

*Proof.*
- Write w = 3j + b + 4e_i, where b is the indicator of the set B_w of 4-positions. For w ∈ W_i and w′ ∈ W_l with
  i ≠ l,

      w·w′ = 9v + 12m + 24 + |B_w ∩ B_w′| + 4a,    a = [l ∈ B_w] + [i ∈ B_w′].

  With v ≡ 1 and m ≡ 0 the constant is ≡ 5, and 4 ≡ −3. So w·w′ ≡ 0 gives |B_w ∩ B_w′| ≡ 2 + 3a (mod 7), the same
  congruence as at 99.
- Hence |B_w ∩ B_w′| ≥ L(a) ≥ 2 − a/2, with L(0) = 2, L(1) = 5 and L(2) = 1.
- Averaging and summing over l ≠ i as in CODE99.md: 4m² − Σ_j X_ij² ≥ 2(v − 1) − 2m = 4m² − 2m. So
  Σ_j X_ij² ≤ 2m = Σ_j X_ij, which forces X_ij ∈ {0, 1}.
- Equality throughout gives a ∈ {0, 2} and |B ∩ B′| = 1 or 2 according to adjacency. ∎

## 5. What is new here and what is known

- *Cited.*
  - GIJM: mod-p strongly regular graphs (Definition 4.1), Theorems 4.3–4.6, Propositions 2.6 (the discriminant
    of a frame) and 2.10, Example 5.5.
  - CODE99.md for m = 7: Lemma 1.2, Theorems 2.1, 3.1, 3.2, 4.1, 4.2 and 7.4.
  - Classical: switching and two-graphs (Seidel), Lemma 3.2 (an elementary exercise), the negative Pell equation,
    glue theory for A_n (Conway–Sloane).
- *New here, as far as we know* (not in GIJM, CODE99.md or the owner's earlier work):
  - Theorem 3.1 and Corollary 3.3: modulo 49 decides 99, and the 24-or-73 two-graph form;
  - Proposition 3.5: a mod-7 non-member on 99 points, with no regular graph in its class, and Remark 3.6;
  - Remark 3.4: the sizes 2p² + 1, and the next case 3363;
  - the uniform versions for 6273 and 494019: Theorem 2.1 with its counting step, Proposition 2.3, Theorem 2.4 in
    its mod-49 and mod-9 form with the rigidity parallel, Theorem 4.1 for general m with the type 3^m, and Theorem
    4.2.

## 6. Directions that stay 7-adic

1. *The second digit at 99.* By Theorem 3.1 the problem is: find a Seidel matrix of order 99 with S² ≡ 0
   (mod 7) whose obstruction S²/7 mod 7 vanishes. The obstruction vanishes exactly at members. Questions about it
   that do not need a search through members:
   - *Stability.* How few pairs can it be non-zero on? Proposition 3.5 has 2450, all between two blocks of 50
     and 49. A stability form of Theorem 3.1 would say that a mod-7 solution with the obstruction supported on few
     pairs is a member. One fact holds already: if the three pairs of a triangle all have (S²)_ij = ±49, the
     three signs multiply to +1. The proof of Lemma 3.2 shows this. Every off-diagonal entry of S²/49 is an odd
     multiple of 1/7, and a sum of two of them is not.
   - *Type.* Is there a mod-7 non-member with elliptic frame space (Remark 3.6)?
2. *Regular mod-7 solutions with other valencies.* A k-regular graph on 99 points with 7 | k and S² ≡ 0 (mod 7)
   has k ≥ 14, with equality only for 99-graphs (§2). The complement of a 99-graph has k = 84. Are there others,
   with k between 21 and 77? One would show that regularity and the mod-7 condition are not enough without the
   exact valency.
3. *6273 and 494019.* Theorem 3.1 has no analogue there (Remark 3.8), while §2 and §4 hold uniformly. A uniform
   obstruction would have to come from the mod-7 picture with the valency built in, as in Theorem 2.1 and
   Proposition 2.2.

Excluded, as requested: code-dimension ladders, genus and theta invariants, grids, and arguments that a
particular substructure must exist. Theorem 3.1 does not make a search easier by itself: its only solutions are
the 99-graphs.

## Reproduce

    python3 -I scripts/mod7_code.py        # §1, §2, §4: arithmetic, GIJM table, local structure, controls (~15 s)
    python3 -I scripts/mod49_rigidity.py   # §3: Proposition 3.5, Lemma 3.2 (n <= 7), Remark 3.4, variants (~10 s)

Outputs: `results/mod7/mod7_code.txt` and `results/mod7/mod49_rigidity.txt`. Both scripts use exact integer
arithmetic (Python integers, or numpy int64 with entries far below overflow) and linear algebra modulo primes.
Every check prints PASS or FAIL, negative controls included, and a script exits with status 1 on any FAIL.

## Sources

G. Greaves, J. W. Iverson, J. Jasper, D. G. Mixon, *Frames over finite fields: equiangular lines in orthogonal
geometry*, arXiv:2012.13642; J. J. Seidel, *A survey of two-graphs* (1976); J. H. Conway, N. J. A. Sloane,
*Sphere Packings, Lattices and Groups*, ch. 4 (A_n and its glue); CODE99.md and THREE_AND_SEVEN.md in this
directory.
