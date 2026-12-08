# Two phenomena: the 3-world and the 7-world, side by side

Working notes, 8 December 2026. They continue [THREE_AND_SEVEN.md](THREE_AND_SEVEN.md) and
[MOD7_CODE.md](MOD7_CODE.md). The aim is to understand the two phenomena, not to decide existence.

**Setting.** The family srg(2m² + 1, 2m, 1, 2) has five feasible members, m = 2, 7, 11, 56, 497
(v = 9, 99, 243, 6273, 494019). Write d = r − s, so d² = 8m − 7 and d ∈ {3, 7, 9, 21, 63}. A prime dividing d
is *special*: there the two eigenvalues r and s coincide.
- The *3-world*: the members with 3 | d. That is 9 and 243, which exist, and 6273 and 494019.
- The *7-world*: the members with 7 | d. That is 99, 6273 and 494019, all open.

Notation as in MOD7_CODE.md. S = J − I − 2A is the Seidel matrix; a *Seidel matrix* is any symmetric matrix with
zero diagonal and ±1 off it. *Switching* is S ↦ DSD with D diagonal ±1. The *two-graph* of S is the set of triples
{i, j, k} with S_ij S_jk S_ki = −1. The *code* of S at p is its row space over F_p, and the *frame* is the
configuration of vectors whose Gram matrix is S mod p (GIJM's frame, CODE99.md §1). Its dimension is rank_p S.

Two words used throughout:
- **First digit and second digit.** For a congruence S² ≡ 0 (mod p²), the first digit is the condition
  modulo p and the second digit is the condition modulo p².
- **Slot.** A Seidel matrix of order n = 1 + kp² is in *slot k* at p.

Status labels as in CODE99.md: **proved**, **observed** (exact computation), **cited**. Everything is checked by
`scripts/two_phenomena.py` (67 checks, about 35 seconds, output in `results/two_phenomena/two_phenomena.txt`).

---

## 0. Short version

1. **One congruence, read at two primes (proved; §1).** Every member satisfies S² ≡ (49/32)·J (mod p²) at each
   special prime p. Because 7² + 2⁵ = 3⁴, the number 49/32 is 0 modulo 49 and −1 modulo 81.
   - At 7 the member's own Seidel matrix squares to zero. The member is its own frame.
   - At 3 the square is −J, and adding one isolated point cancels it. The frame is the member *plus a point*.

   In two-graph language the two worlds say the same thing: a two-graph on n ≡ 1 (mod p²) points in which every
   pair lies in a number of triples ≡ −1/2 (mod p²). That number is 4 (mod 9) at 3 and 24 (mod 49) at 7.
2. **Two pinned slots (proved; §2).** The congruence fixes every entry of S² only in slot 1 (n = p² + 1, where
   S² = p²I: conference matrices) and in slot 2 (n = 2p² + 1, where S² = p²·D(I + J)D, which needs 2(p² + 1) to
   be a square). The 9-graph sits in slot 1 at 3 and the 99-graph in slot 2 at 7. 243, 6273 and 494019 sit in no
   slot. For 243 this is visible: the eight known 243-graphs have codes of seven different dimensions (§6).
3. **In slot 1 the first digit is already enough at 3 (proved; §3).** A Seidel matrix of order 10 with S² ≡ 0
   (mod 3) is the conference matrix. The reason is that over F₃ every nonzero number is ±1. The ten frame vectors
   are then forced to be the ten points of the elliptic quadric in dimension 4, a configuration with no room left.
   At 7 the same quadric has fifty points, but its inner products cannot be made ±1; the conference matrix of order
   50 is the quadric's Gram matrix *cubed entrywise*, and lives in dimension 16 instead of 4. Even so, among
   Cayley graphs on the groups of order 49 the first digit is still enough at order 50 (observed, exhaustive). In
   general that is not known.
4. **In slot 2 the first digit is never enough, and the reason is simple (proved; §4).** Put two smaller graphs side
   by side, with no edges between them: a conference graph on p² points and a regular graph from a conference
   two-graph on p² + 1 points. Both have the slot's local eigenvalues (p − 1)/2 and −(p + 1)/2. The result has
   S² = p²(I + J) on each block and −pJ across.
   - Modulo p it is indistinguishable from a slot-2 member. Modulo p² it differs only across the cut.
   - At 7 this is srg(50, 28, 15, 16) ⊔ Paley(49), on 99 points. After switching it is exactly the mod-7
     non-member of MOD7_CODE.md Proposition 3.5. At 3 it is T(5) ⊔ (3 × 3 grid), on 19 points.
   - For p = 3 and 7 these are the only two-piece unions of this kind that fit a pinned slot. Slot 1 has none at
     any prime.

   At 3 the second digit then finds nothing in slot 2 (20 is not a square). At 7 the second digit finds exactly
   the 99-graphs (MOD7_CODE.md Theorem 3.1), which is Conway's question.
5. **Shapes (proved; §5).** Members are exactly the Seidel matrices whose defect S² − d²I has rank 1 (up to
   switching and complement). The 3-world's frames are two-piece objects: the bordered matrix of 9 has defect 0,
   and those of 243, 6273 and 494019 have defect of rank 2. The slot-2 impostors also have rank 2.
6. **Dilations (observed and proved; §7).** In the 3-row the spectral identity A = ((t − 1)/2)I + tY is realised
   by exact quotients: BvLS onto the line and onto the grid, and the grid onto the line. In the 7-row it is only
   spectral. But if a 99-graph has an equitable partition into 3 equal cells (the earlier work's case (B)), its
   quotient is forced to be 3I + 7A(K₃) − J: the dilation of the line by 7.

The picture in one sentence: the 3-world's frames are glued objects (a point plus the member), and its smallest
member sits in the slot where the first digit already decides; the 7-world's frames are the members themselves, and
its smallest member sits in the slot where the first digit cannot tell one graph from two graphs side by side.

---

## 1. One congruence

**Proposition 1.1** (proved; Part A). For every member,

    32c = d⁴ − 18d² + 49     and     32(v − 1) = (d² + 7)²,

where S² = d²I + cJ. Hence, for each special prime p: S² ≡ (49/32)·J and v ≡ 1 + 49/32 (mod p²).

*Proof.* m = (d² + 7)/8 gives v − 1 = 2m² = (d² + 7)²/32 and c = 2m² − 8m + 7 = (d⁴ − 18d² + 49)/32. If p | d
then d² ≡ 0 (mod p²). ∎

Since 49 + 32 = 81:
- **At 7:** 49/32 ≡ 0 (mod 49). So S² ≡ 0 (mod 49) and v ≡ 1 (mod 49).
- **At 3:** 49/32 ≡ −1 (mod 9), and modulo 81 as well when 9 | d (243 and 494019). So S² ≡ −J and v ≡ 0. The
  bordered matrix B = [[0, jᵀ], [j, S]] then has B² ≡ 0 (mod 9) (MOD7_CODE.md Theorem 2.4).

Part A checks the congruence on the grid (S² ≡ −J mod 9) and on BvLS and all eight known 243-graphs
(S² ≡ −J mod 81). As a negative control, BvLS at the non-special prime 7 has S² ≡ 32I + 14J (mod 49), not 0.

**Where the all-ones vector sits** (proved). At 3, S̄² = −J̄ puts j in the code. At 7 the code is self-orthogonal
and S̄j = 2m(m − 2)·j ≡ 0, so j lies in the dual code. But j·j = v ≡ 1, so j is not in the code. In the 3-world
the all-ones vector is a codeword; in the 7-world it is the glue between the code and its dual.

**Two-graph form** (proved). For a Seidel matrix of order n, (S²)_ii = n − 1 and S_ij(S²)_ij = n − 2 − 2t_ij,
where t_ij is the number of triples containing {i, j} (MOD7_CODE.md Corollary 3.3). So S² ≡ 0 (mod p²) says:

    n ≡ 1 (mod p²), and every pair lies in t ≡ −1/2 (mod p²) triples.

This is one statement for both worlds. At 7 it is read on the member's own two-graph (n = v, t ≡ 24 mod 49). At 3
it is read on the two-graph of the member plus an isolated point (n = v + 1, t ≡ 4 mod 9).

## 2. Two pinned slots

**Proposition 2.1** (proved; Part B). Let S be a Seidel matrix of order n = 1 + kp² with S² ≡ 0 (mod p²). An
off-diagonal entry of S² is a sum of n − 2 terms ±1. So it has the parity of n, absolute value at most n − 2, and is
divisible by p². Its absolute value is determined exactly when k = 1 (it is 0) or k = 2 (it is p²).
- **Slot 1:** S² = p²I, a conference matrix.
- **Slot 2:** S² = p²(2I + E) with E a Seidel matrix, and positive semidefiniteness gives E = D(J − I)D, so
  S² = p²·D(I + J)D (MOD7_CODE.md Lemma 3.2). Then DSD commutes with J, and σ² = 2p²(p² + 1) must be a square.
  So 2(p² + 1) must be a square: p = 7, 41, 239, … (MOD7_CODE.md Remark 3.4).

| | slot 1: n = p² + 1 | slot 2: n = 2p² + 1 |
|---|---|---|
| p = 3 | n = 10: the conference two-graph, i.e. the 9-graph plus a point | n = 19: empty (20 is not a square) |
| p = 7 | n = 50: conference two-graphs (Paley(49) plus a point, srg(50, 21, 8, 9), …), not members | n = 99: the 99-graphs |

Where each member sits (Part B):

| member | p = 3 (n = v + 1) | p = 7 (n = v) |
|---|---|---|
| 9 | n = 10, **slot 1** | — |
| 99 | — | n = 99, **slot 2** |
| 243 | n = 244, k = 27 | — |
| 6273 | n = 6274, k = 697 | n = 6273, k = 128 |
| 494019 | n = 494020, k = 54891 | n = 494019, k = 10082 |

Each pinned member is a solution of "family ∩ slot".
- In slot 1 a member needs v = p², and among the members only v = 9 is a square (the grid is also the only member
  that is a conference graph, Part E).
- In slot 2 at a special prime p it needs v = 2p² + 1, i.e. m = p. Then p | d gives p | 8p − 7, so p = 7.

## 3. The first digit in slot 1

**Theorem 3.1** (proved; new as far as we know, and elementary; Part C). Let S be a Seidel matrix of order 10 with
S² ≡ 0 (mod 3). Then S is switching equivalent, after relabelling, to the conference matrix of order 10. In
particular S² = 9I.

Equivalently: a two-graph on 10 points in which every pair lies in 1, 4 or 7 triples is the regular two-graph,
with every pair in exactly 4 triples.

*Proof.*
1. S̄ = S mod 3 is symmetric with S̄² = 0, so its code is self-orthogonal in F₃¹⁰. The standard form on F₃¹⁰ is
   elliptic ((−1)⁵ is not a square mod 3), so its Witt index is 4. Hence g = rank₃ S ≤ 4.
2. Write S̄ = FᵀGF with G a nondegenerate g × g form and F of rank g. The columns f₁, …, f₁₀ of F are isotropic
   (S̄_ii = 0) with pairwise products ±1. In particular they are ten distinct points, pairwise non-orthogonal.
3. In a nondegenerate quadratic space over F₃ of dimension at most 4, the largest sets of pairwise non-orthogonal
   isotropic points have these sizes (classical): 0 or 2 in dimension ≤ 2; 4 in dimension 3 (a conic);
   4 in the hyperbolic 4-space (Q⁺(3, 3) is a 4 × 4 grid of lines, and non-orthogonal means not on a common line);
   10 in the elliptic 4-space (the elliptic quadric Q⁻(3, 3), an ovoid). So g = 4, the space is elliptic, and the
   ten frame points are all the points of Q⁻(3, 3).
4. Over F₃ every nonzero scalar is ±1. So each frame vector is determined by its point up to sign, and every product
   of two of them is automatically ±1. Two such frames, for S and for the conference matrix, differ by an isometry
   of elliptic 4-spaces, a relabelling and signs. Hence S̄ ≡ PDC̄DPᵀ, and since 1 ≢ −1 (mod 3), S = PDCDPᵀ. ∎

*Exhaustive check.* Every switching class contains a matrix with point 0 isolated. Part C enumerates all graphs
on the other 9 points whose bordered Seidel matrix squares to 0 mod 3. It finds 5040 labelled solutions, all of
them 3 × 3 grids; 5040 = 9!/72 = 10!/720. A control run with only the valency condition finds non-regular graphs,
so the pair condition does the work.

The uniqueness of the regular two-graph on 10 points is classical (Seidel). What Theorem 3.1 adds is that the
first digit alone already forces it. At 99 the first digit alone does not force membership (MOD7_CODE.md
Proposition 3.5, and §4 below). That is the first difference between the worlds, and the rest of this section
explains it.

### 3.2 Why F₃ is different: the quadratic character

Model the elliptic quadric Q⁻(3, p) on the 2 × 2 Hermitian matrices over F_{p²} with the form det. Its p² + 1
points are the rank-one matrices vv*, i.e. the points of PG(1, p²). Take representatives (1, 0) for ∞ and (x, 1) for
x ∈ F_{p²}. The Gram matrix is then G[∞][x] = 1 and G[x][y] = N(x − y), with N the norm to F_p.

**Proposition 3.2** (proved; Part D). Let h = (p − 1)/2 and let Q be the Seidel matrix of the Paley graph on
F_{p²}. Then, entrywise,

    G^∘h ≡ [[0, jᵀ], [j, −Q]]   (mod p),

and the right side is the conference matrix of order p² + 1 up to sign and switching. So:
- at p = 3 (h = 1), the conference matrix of order 10 *is*, modulo 3, the Gram matrix of the quadric;
- at p = 7 (h = 3), the conference matrix of order 50 is the quadric's Gram matrix cubed entrywise.

*Proof.* By Euler's criterion N(z)^h ≡ χ_p(N(z)). An element of F_{p²} is a square exactly when its norm is a square
in F_p. And Q_xy = −χ_{p²}(x − y). ∎

**Rank** (bound proved; equality observed). The rows of G^∘h are degree-h forms evaluated on the quadric. Forms
divisible by the quadratic form vanish there. So

    rank_p (conference matrix) ≤ C(h + 3, 3) − C(h + 1, 3) = (h + 1)² = ((p + 1)/2)².

Equality is observed at p = 3, 7, 11 (ranks 4, 16, 36). The value 16 at 7 was already computed in the earlier work
(rank₇(A − 3I) = 16 for Paley(49) and the 4-nets of AG(2, 7)). p-ranks and Smith forms of Paley matrices are
studied in the literature (Brouwer–van Eijl 1992; Chandler–Sin–Xiang). We expect the formula is there, but have not
checked it.

**No room at 3, room at 7** (proved). The conference code is self-orthogonal, so its dimension is at most the Witt
index of F_p^{p² + 1}. That index is (p² − 1)/2 for p ≡ 3 (mod 4) and (p² + 1)/2 for p ≡ 1 (mod 4). Now

    ((p + 1)/2)² ≤ (p² − 1)/2   ⟺   (p − 3)(p + 1) ≥ 0,

with equality only at p = 3. So only at 3 is the conference code a maximal self-orthogonal code. That is exactly
the fact the proof of Theorem 3.1 runs on. At 7 the conference code has dimension 16 in a space of Witt index 24.

**Phases** (observed; Part D). At 7 the quadric still gives fifty isotropic, pairwise non-orthogonal points in
dimension 4: frames of the right size and shape. But no rescaling of the fifty vectors makes all their products ±1.
Taking discrete logarithms modulo ±1 turns this into a linear system over F₇^×/{±1} ≅ Z/3, which has no solution.
The same holds at 11. A positive control (a ±1 matrix disguised by a random diagonal rescaling) is recognised. Over
F₃ the phase group F₃^×/{±1} is trivial and there is nothing to correct.

So the 3-world's smallest frame is geometry, the elliptic quadric itself. The 7-world's slot-1 frame is the
quadric seen through the quadratic character.

### 3.3 Order 50 at 7 (observed)

**Observation 3.3** (exact, exhaustive; Part C). Consider Cayley graphs on a group of order 49, bordered by one
isolated point. Over all 2²⁴ symmetric connection sets on Z₇² and on Z₄₉, those whose bordered Seidel matrix
squares to 0 mod 7 are exactly the 70 nets formed by 4 of the 8 directions of AG(2, 7). All 70 are conference
(S² = 49I). Z₄₉ gives none.

So among these graphs the first digit is still enough at order 50, as at order 10. §4 gives a structural reason why
slot 1 has no *glued* exceptions at any prime. Whether some other two-graph on 50 points has every pair in a number
of triples ≡ 3 (mod 7) without being regular is not known.

## 4. The first digit in slot 2: two graphs side by side

**Proposition 4.1** (proved for every odd prime p; Part E checks p = 3, 7, 11). Let Q be the Seidel matrix of
Paley(p²) and C = [[0, jᵀ], [j, Q]] the conference matrix of order p² + 1. Let T be the union of (p − 1)/2 parallel
lines of F_{p²} in a square direction, and a = (−1, j − 2·1_T).
1. Ca = −pa. Switching C by a gives a regular graph Γ′ = srg(p² + 1, (p² + p)/2, ((p + 1)/2)² − 1, ((p + 1)/2)²).
   This is T(5), the complement of the Petersen graph, at 3, and srg(50, 28, 15, 16), the complement of
   srg(50, 21, 8, 9), at 7.
2. The disjoint union U = Γ′ ⊔ Paley(p²), of order 2p² + 1, has

       S_U² = [[p²(I + J), −pJ], [−pJ, p²(I + J)]].

   So S_U² ≡ 0 (mod p), and S_U² ≢ 0 (mod p²) exactly on the cross block.
3. On a subspace of codimension 2, U has the eigenvalues (p − 1)/2 and −(p + 1)/2: those of a slot-2 member. On
   span{j₁, j₂} it has the two valencies, and S_U acts there by [[−p, p²], [p² + 1, 0]]. The roots of
   x² + px − p²(p² + 1) are irrational.
4. For p = 7, S_U is the matrix of MOD7_CODE.md Proposition 3.5 after switching by (a, j).

*Proof.*
- Paley(p²) is the net graph of the (p + 1)/2 square directions. A point of T has (p² − 1)/4 neighbours in T, and
  a point off T has ((p − 1)/2)² (12 and 9 at p = 7, as in MOD7_CODE.md). Write a = (−1, a′). The ∞-coordinate of
  Ca is jᵀa′ = p² − 2|T| = p. The other coordinates are −1 − 2(Q1_T)_x (using Qj = 0), and the two neighbour
  counts make them p on T and −p off T. So Ca = −pa.
- DCD (with D = diag(a)) has row sums −p and square p²I. So its graph is regular with Seidel eigenvalues ±p, hence
  strongly regular with the stated parameters.
- (2) is block multiplication with (DCD)J = −pJ, QJ = 0 and Q² = p²I − J. (3) is the strongly regular identity on
  each piece. (4) is direct. ∎

**First digit against second digit at 99.** A 99-graph has S² = 49(I + J). The impostor U has S² = 49(I + J) on both
blocks and −7J across. They agree modulo 7, and modulo 49 they differ only on the 2·50·49 cross entries: −7 instead
of 49. In two-graph terms, pairs inside a block lie in 24 or 73 triples, as in a member, and pairs across lie in 52.
Modulo 7 all three numbers are 3; modulo 49, 52 is the odd one out. Informally: the first digit is satisfied by the
local spectrum {3, −4}, which U has on 97 of its 99 dimensions. The second digit also sees the valencies: one graph
or two.

The same picture is one prime down at 19 = 2·3² + 1. T(5) ⊔ (3 × 3 grid) has S² = [[9(I + J), −3J], [−3J, 9(I + J)]].
Its local eigenvalues 1 and −2 are those of an srg on 19 points that the second digit shows cannot exist.

**Proposition 4.2** (which splits fit a pinned slot; proved; Part F). Let Γ₁ and Γ₂ be regular graphs on
n₁ ≤ n₂ points whose Seidel matrices have only the eigenvalues ±p on j^⊥ (n₁ = 1 allowed). Put n = n₁ + n₂.
- If n = p² + 1, then (n₁, n₂) = (1, p²) and Γ₂ is a conference graph. The union's Seidel matrix is the
  conference matrix itself, so slot 1 has no glued impostor at any p.
- If n = 2p² + 1, then (n₁, n₂) = (p², p² + 1), as in Proposition 4.1: any conference graph on p² points beside
  any regular graph from a conference two-graph on p² + 1 points. The only other option is (1, 2p²), which needs
  2p² − 1 to be a square. That fails for p = 3 and 7; at p = 5 it is a point beside the Hoffman–Singleton graph.

*Proof.* S_i² = p²I + c_iJ with c_i = n_i − 1 − p² (read off the diagonal), so the row sum σ_i satisfies
σ_i² = p² + n_i c_i. For n = p² + 1 this is p² − n₁n₂, which is negative unless n₁ = 1. For n = 2p² + 1 and
n₁ ≤ p² it is σ₁² = p² − n₁(p² + 1 − n₁), which is negative unless n₁ ∈ {1, p²}. ∎

This also explains the 2240 variants of MOD7_CODE.md Remark 3.6. In each of them a is an eigenvector of the
bordered net with eigenvalue ±7 (a short count, as in the proof above). So each is two graphs side by side in the
sense of Proposition 4.2: a net graph on 49 points beside srg(50, 28, 15, 16) or srg(50, 21, 8, 9). Their common frame
dimension 32 is then the two pieces' codes side by side, 16 + 16. That is observed for the Paley case here, at 3
(4 + 4 = 8), 7 (16 + 16 = 32) and 11 (36 + 36 = 72), all hyperbolic (Part E).

## 5. Shapes of the defect

**Lemma 5.1** (proved). Let m be one of the five members' parameters and S a Seidel matrix of order v = 2m² + 1
such that S² − d²I has rank 1. Then S is switching equivalent to the Seidel matrix of a member or of its complement.

*Proof.* Write S² − d²I = λxxᵀ. The diagonal gives λx_i² = v − 1 − d² = c ≠ 0 for every i, so x is a multiple of a
±1 vector ε. With D = diag(ε), (DSD)² = d²I + cJ. Since c ≠ 0, DSD commutes with J, so its graph is regular and
strongly regular with Seidel eigenvalues ±d on j^⊥. Then σ² = d² + cv forces σ = ±2m(m − 2), i.e. valency 2m or
2m² − 2m. ∎

**Proposition 5.2** (the bordered 3-world members; proved; Part F). For B = [[0, jᵀ], [j, S]] with S a member,

    B² − d²I = 2(m − 2)²(eeᵀ + ĵĵᵀ) + 2m(m − 2)(eĵᵀ + ĵeᵀ),     e = e_∞, ĵ = (0, j).

The coefficient matrix has determinant −16(m − 2)²(m − 1). So the defect is 0 for the grid (B² = 9I) and has rank 2
for 243, 6273 and 494019. There B has, besides ±d, the two irrational roots of x² − σx − v, with discriminant
4((m − 1)⁴ + 4m). At 243 that is x² − 198x − 243, discriminant 40176.

| object | matrix | defect | rank |
|---|---|---|---|
| any member, own Seidel matrix | S | cJ | 1 |
| 9-graph plus a point | B | 0 | 0 |
| 243, 6273, 494019 plus a point | B | Proposition 5.2 | 2 |
| slot-2 impostor (§4) | S_U | p²(j₁j₁ᵀ + j₂j₂ᵀ) − p(j₁j₂ᵀ + j₂j₁ᵀ) | 2 |

A union of two regular pieces with the right local spectrum always has its defect on the span of the two all-ones
vectors, so rank at most 2. One piece gives rank 1. In this sense the 3-world's frames are two-piece objects, a point
and the member. The 7-world's frames are one-piece objects, and two-piece objects there are impostors: the first
digit cannot tell, and in slot 2 the second digit can.

## 6. The unpinned members

For 243, 6273 and 494019 the congruence fixes no entry of S² (k = 27, 697, 128, 54891, 10082 in §2). A modulus that
pins must exceed (v − 2)/3. For 6273 such congruences exist, but their moduli are not 7-adic (5831 = 7³·17,
MOD7_CODE.md Remark 3.8).

The 3-world shows what "unpinned" looks like in practice. The eight known 243-graphs all satisfy B² ≡ 0 (mod 9) and
S² ≡ −J (mod 81), yet their frames over F₃ (bordered) differ (observed; Part G):

| graph (names as in THREE_AND_SEVEN.md §2) | \|Aut\| *(earlier work)* | frame dimension | type |
|---|---|---|---|
| BvLS | 3 849 120 | 67 | odd dimension |
| twin243 | 4320 | 86 | elliptic |
| gamma4_aut3888 | 3888 | 81 | odd dimension |
| new243_tricayley_Z3x4_grids25 | 2916 | 84 | hyperbolic |
| gamma3_aut864 | 864 | 90 | elliptic |
| new243_trade_aut162 | 162 | 95 | odd dimension |
| new243_trade_aut108 | 108 | 94 | elliptic |
| new243_trade_aut108_b | 108 | 90 | elliptic |

There are seven dimensions and all three types, all within GIJM's bound 111. In this data the frame grows as the
symmetry drops: the four graphs with |Aut| ≥ 2916 have frames of dimension at most 86, and the four with
|Aut| ≤ 864 have at least 90. The linear graph BvLS has the smallest frame. Eight graphs is too few to call this a
rule.

## 7. Dilations

When t | d, a member's adjacency matrix satisfies A = ((t − 1)/2)I + tY on j^⊥, where Y has the eigenvalues of the
member with d/t (MOD7_CODE.md §1).

**In the 3-row these are exact quotients** (observed; Part H). BvLS is a Cayley graph on F₃⁵, and a linear functional
f gives an equitable partition into 3 cells. Its quotient depends only on the weight of f on the 11 columns:
- 55 functionals (weight 9) give 4I + 9A(K₃), the line dilated by 9;
- the other 66 (weight 6) give 4I + 6J.

Two functionals of weight 6 whose sum and difference have weight 9 give 9 cells with quotient I + 3A(grid) + J: the
grid dilated by 3, up to J. The grid itself onto 3 cells gives 2A(K₃) = I + 3A(K₃) − J (diagonal cosets) or I + J
(rows). So the tower line ← grid ← 243 is realised exactly, by linear algebra over F₃.

**In the 7-row it is spectral.** The earlier work showed that a 99-graph's equitable partitions into equal cells are
either 11 grids or 3 cells of 33 (case (B), quotient 2I + 6(J − I)), by a trace condition. Part H confirms that a
3-cell quotient with the right spectrum is unique: it is [[2, 6, 6], [6, 2, 6], [6, 6, 2]] = 3I + 7A(K₃) − J,
exactly the dilation of the line by 7. So if a 99-graph has such a partition, it realises the 7-row dilation the way
BvLS realises the 3-row ones. Whether it has one is not known.

## 8. Summary: the two worlds, digit by digit

| | 3-world | 7-world |
|---|---|---|
| what squares to zero | the member plus an isolated point (two pieces) | the member itself (one piece) |
| congruence | B² ≡ 0 (mod 9), i.e. S² ≡ −J | S² ≡ 0 (mod 49) |
| two-graph form | n = v + 1, every pair in t ≡ 4 (mod 9) triples | n = v, every pair in t ≡ 24 (mod 49) triples |
| all-ones vector | in the code | in the dual code, not in the code |
| smallest member | 9, in slot 1 | 99, in slot 2 |
| first digit at the smallest | enough (Theorem 3.1) | not enough: two graphs side by side pass (Proposition 4.1) |
| second digit at the smallest | enough (pinning) | enough (MOD7_CODE.md Theorem 3.1) |
| what it leaves | the 9-graph (exists, unique) | the 99-graphs (open) |
| frame of the smallest | the elliptic quadric Q⁻(3, 3): dimension 4, maximal | elliptic, dimension 26 to 44 (CODE99.md); the impostors are hyperbolic of dimension 32 |
| the field | F₃^× = {±1}: values and signs coincide | F₇^× ⊋ {±1}: being ±1 is a real condition (phases) |
| larger members | 243 (eight known, frames of seven dimensions), 6273, 494019: unpinned | 6273, 494019: unpinned |
| dilations | exact quotients (BvLS → grid → line) | spectral; the only 3-cell quotient of a 99-graph would be one |

## 9. Questions this raises

1. *Order 50.* Is a two-graph on 50 points in which every pair lies in a number of triples ≡ 3 (mod 7) necessarily
   regular? Yes for Cayley descendants (Observation 3.3), and there is no glued exception (Proposition 4.2). At 10
   and 3 the analogue is Theorem 3.1.
2. *Order 99.* Is every Seidel matrix of order 99 with S² ≡ 0 (mod 7) either a member or switching equivalent to two
   graphs side by side as in Proposition 4.1? All mod-7 non-members known so far are of that kind.
3. *243.* What makes the frame dimension of a 243-graph larger or smaller? In the data it tracks the automorphism
   group (§6).

## 10. What is new here and what is known

**New here, as far as we know:**
- the single congruence S² ≡ (49/32)J (mod p²) with 7² + 2⁵ = 3⁴, a reformulation of MOD7_CODE.md Theorem 2.4;
- Theorem 3.1 (the first digit at order 10) and its two-graph form;
- the explanation through the quadratic character: Proposition 3.2, the rank bound by forms on the quadric, the
  tightness (p − 3)(p + 1) = 0 and the phase computation;
- Observation 3.3;
- Proposition 4.1 in disjoint-union form, for every odd p, including the order-19 analogue and the frame count
  16 + 16 (the matrix at p = 7 is MOD7_CODE.md Proposition 3.5);
- Proposition 4.2;
- Proposition 5.2 and Lemma 5.1;
- the frames of the eight 243-graphs;
- the identification of the earlier work's 3-cell quotient with the dilation by 7.

**Known, and cited:**
- the point counts of conics and quadrics over finite fields, the Hermitian model of Q⁻(3, q), and Euler's criterion
  (classical);
- uniqueness of the regular two-graph on 10 points (Seidel), and T(5) as the complement of the Petersen graph;
- conference two-graphs of order 50 and srg(50, 21, 8, 9) (Brouwer's table);
- p-ranks of Paley matrices (Brouwer–van Eijl 1992; Chandler–Sin–Xiang, arXiv:1401.8260);
- mod-p strongly regular graphs and frames over finite fields (Greaves–Iverson–Jasper–Mixon, arXiv:2012.13642);
- from the owner's earlier work (not in this repository):
  - the parameter sets with eigenvalues {3, −4}, namely (49, 24, 11, 12), (50, 21, 8, 9) and (99, 14, 1, 2);
  - rank₇ = 16 for Paley(49) and the 4-nets;
  - the equal-cell partitions of a 99-graph and their quotients;
  - the 243-graphs and their automorphism groups.

## Reproduce

    python3 -I scripts/two_phenomena.py [DIRECTORY_OF_243_EDGE_FILES]   # 67 checks, about 35 s

The output is in `results/two_phenomena/two_phenomena.txt`. Without the directory, Part G checks BvLS only (built
from the Golay code) and Part A skips the seven other 243-graphs. The script imports `scripts/mod49_rigidity.py` for
the Paley construction and the frame type.

## Sources

- A. E. Brouwer, C. A. van Eijl, On the p-rank of the adjacency matrices of strongly regular graphs,
  J. Algebraic Combin. 1 (1992) 329–346.
- D. B. Chandler, P. Sin, Q. Xiang, The Smith and critical groups of Paley graphs, arXiv:1401.8260.
- G. Greaves, J. W. Iverson, J. Jasper, D. G. Mixon, Frames over finite fields: equiangular lines in orthogonal
  geometry, arXiv:2012.13642.
- A. E. Brouwer, tables of strongly regular graphs (parameter sets (49, 24, 11, 12), (50, 21, 8, 9),
  (99, 14, 1, 2)).
- J. J. Seidel, A survey of two-graphs (1976), for regular two-graphs and conference matrices.
- In this repository: [MOD7_CODE.md](MOD7_CODE.md), [THREE_AND_SEVEN.md](THREE_AND_SEVEN.md),
  [CODE99.md](CODE99.md).
