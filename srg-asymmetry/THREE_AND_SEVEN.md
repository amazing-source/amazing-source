# Three and seven: why the 3-members of the family exist and the 7-members are open

Working notes, night of 7 to 8 December 2026. They continue [PARTIAL_QUADRANGLES.md](PARTIAL_QUADRANGLES.md),
[SYMMETRY99.md](SYMMETRY99.md) and [CODE99.md](CODE99.md).

**The family.** srg(v, k, 1, 2), i.e. partial quadrangles PQ(2, m − 1, 2). Every edge lies in exactly one
triangle (a *line*, 3 points), every point is on m lines, and two points at distance 2 have exactly two common
neighbours. Then v = 2m² + 1 and k = 2m. Five members pass the standard feasibility conditions:

| m | v | k | status |
|---|---|---|---|
| 2 | 9 | 4 | exists (3 × 3 grid) |
| 7 | 99 | 14 | open (Conway's 99-graph problem) |
| 11 | 243 | 22 | exists (Berlekamp–van Lint–Seidel, and more, §2) |
| 56 | 6273 | 112 | open |
| 497 | 494019 | 994 | open |

**Prior work.** Everything below was checked against the owner's index of the earlier work (not in this
repository) before it was written up. Results that were already there, and are only re-verified, extended or
cited here, are marked *(earlier work)*:
- the spread quotients of the open members are not integral;
- a 99-graph has equitable partitions into equal cells only of two kinds, 11 grids or 3 cells of 33 (a trace
  condition);
- every 3 × 3 grid of a 99-graph is a perfect code, and the 11-grid fabric results;
- four of the 243-graphs have equitable partitions into 27 grids with quotient K₉,₉,₉;
- four 243-graphs have no regular spread, and |Aut| of four of them;
- Makhnev's theorem: grid-full members are covered by the ternary cube, so v is a power of 3;
- H₁ = 0 for two diameter-3 twisted geometries. This killed the covering-and-divisibility route ("F2′")
  outside diameter 2 and left it open for strongly regular graphs;
- the "unfolding" (universal cover of the triangle-and-square complex, §5) and its size: at most 3⁷ = 2187
  points for 7 lines per point (Lean), the bound 3^m stated for m lines, a fundamental group of order at most 22
  and solvable, so a 99-graph is simply connected or has a cyclic cover of prime order p ≤ 19 (p ≤ 17 by a later
  linear programme, not refereed);
- the fibre of a cover is a perfect 2-error-correcting code (the ball of radius 2 lifts bijectively), and the
  sphere-packing reason why a folded ternary cube occurs only at 9 and 243;
- the exact fundamental groups of the eight 243-graphs, the three 729-point unfoldings, "a regular spread gives a
  triple cover" with its non-coboundary proof, and the open converse.

This last group (§4 and most of §5) was first written up here without the credit, from a check of the index that
missed the unfolding notes. It was found and corrected the next day: what §4 and §5 now claim as new is only
Theorem 4.2 for general m with its equality case, Proposition 5.4, the rows T(5) and T(7), and the
identification of the fibre code in Corollary 5.6.

Status labels as in CODE99.md: **proved**, **observed** (exact computation), **cited**.

---

## 0. Short answer

1. **The 3/7 split is exact, and the user's reformulation is right.** Each member has a *special prime*: a
   prime dividing d = r − s, the difference of its two eigenvalues. Modulo such a prime the two eigenvalues
   coincide.
   - The special prime is 3 for 9 and 243, 7 for 99, and both 3 and 7 for 6273 and 494019.
   - A member is open exactly when 7 is special. Equivalently, exactly when 7 divides the valency k.
   - 7 never divides the number of points v, for any m. 3 always divides v (even 9 does), and never divides k.

   So in the members that exist, the special prime sits in v, the number of points. In the open ones it sits in
   k, the valency, and never in v. "Can an srg(v, k, 1, 2) have k divisible by 7?" is precisely the open problem,
   for all three open members at once (§1, §7).
2. **What 7 forbids (new, proved).** Suppose the graph is cut into equal pieces that all look alike and are
   joined in a regular way (an equitable partition). Modulo 7, each piece must satisfy c ≡ 3(1 − n), where n is
   the size of a piece and c the number of neighbours a point has inside its own piece.
   - Among copies of smaller members of the family, only 3 × 3 grids pass. Lines fail, and copies of the
     243-graph fail. (Copies of a 99-graph satisfy the congruence, but 99 divides neither 6273 nor 494019.)
   - So no open member can be assembled regularly from lines or from 243-blocks.
   - If 6273 is assembled regularly from grids, the grids themselves form a strongly regular graph
     srg(697, 108, 9, 18). That parameter set is open in Brouwer's table. For 494019 they would form
     srg(54891, 990, 9, 18), which passes every standard test (§3).
3. **The 3-world is less tidy than the earlier notes said (correction).** The repo's previous answer was
   "3 = linear (built from a ternary code), 7 = not linear". That is true of the *constructions*, but not of
   the *members*. Of the eight known srg(243, 22, 1, 2) (the classical one, and seven found in the owner's
   earlier work):
   - seven are twisted, hence not linear;
   - six are not even vertex-transitive (four shown here, two more from the automorphism group orders of the
     earlier work);
   - four have no regular spread.

   Asymmetry and non-linearity are therefore not what separates 3 from 7. PARTIAL_QUADRANGLES.md §7's
   conjecture (every partial quadrangle with s ≥ 2 is a generalized quadrangle, comes from one, or is linear)
   is false. SYMMETRY99.md's Observation 3.2 (every (1,2)-geometry is homogeneous) fails as well (§2, §9).
4. **The topology of the 3-world (earlier work, re-verified; one new piece).** Fill every line with a triangle
   and every 4-cycle with a square. The fundamental group of the resulting complex splits the eight 243-graphs
   exactly along "has a regular spread" *(earlier work)*:
   - BvLS has fundamental group Z₃⁶, and its universal cover is the ternary cube H(11, 3);
   - the twin, Γ₃ and Γ₄ have fundamental group Z₃, with 729-point universal covers;
   - the four spread-free graphs are simply connected.

   One direction is a theorem: a regular spread forces a triple cover (Proposition 5.3, earlier work). This
   note re-verifies all of it with independent code. New here: each 729-point cover is a product Γ′ × (a line),
   where Γ′, the graph with its spread lines removed, is itself a simply connected geometry of the same kind
   with 10 lines per point (Proposition 5.4). Since simply connected members exist, no covering argument with
   divisibility, like Makhnev's for grid-full members, can exclude a 99-graph (§5).
5. **Partial quadrangles are small crystals (earlier work; completed here).** The earlier work proved that such
   a geometry with 7 lines per point has at most 3⁷ = 2187 points, the size of the ternary cube H(7, 3). So the
   universal cover of a putative 99-graph is at most 22 times bigger than the graph, and a 99-graph is either
   simply connected or has a cyclic cover of prime order at most 19 (17 by a later computation). New here: the
   same recursion gives exactly 3^m for every m up to 60 and for m = 100, 200, 497. Its optimum is unique, so
   the ternary cube is the only geometry that reaches the bound (Theorem 4.2). The number of points of a member,
   2m² + 1, is the size of a ball of radius 2 in the ternary cube. A member is such a ball closed up on itself,
   and it sits as a perfect 2-error-correcting code in each of its covers (Proposition 5.5, earlier work).
6. **So why 3 and not 7?** What the 3-world has is an *anchor*: a member that is grid-full, linear and
   symmetric, a folding of the ternary cube by a ternary code. The seven other 243-graphs were all found from
   3-adic data (earlier work):
   - switching the anchor at a line;
   - covers of the ternary Brouwer–Haemers graph;
   - a semiregular group Z₃⁴;
   - trades.

   All of them keep the anchor's partition into grids. No open member can be an anchor of this kind (proved,
   from cited theorems):
   - grid-full forces v to be a power of 3 (Makhnev);
   - linear forces r − s to be a power of 3 (Delsarte, Calderbank);
   - and for the 99-graph, symmetry is limited: its automorphism group has order at most 3 (Behbahani–Lam;
     Makhnev–Minakova; Crnković–Maksimović).

   This rules out the 3-world's *kind* of anchor, not anchors in general. Whether a 7-member has some other
   structure to grow from is not known. That question is the open problem itself.

   Underneath *(earlier work)*: every member is a perfect error-correcting code inside each of its covers
   (Proposition 5.5). For an anchor the cover is the ternary cube, and sphere packing allows that only at 9 and
   243, where the code is trivial or the Golay code (Corollary 5.6).

   So a 7-member cannot grow from a 3-world anchor (§6). The only structure it is *known* to have is 7-adic.
   That structure is uniform over the three open members: the mod-7 collapse of the eigenvalues, the GF(7)
   code, and the selection rule of item 2. [MOD7_CODE.md](MOD7_CODE.md) develops it.
7. **Not solved.** Neither existence nor non-existence follows. The fog is thinner in a precise sense. We now
   know what the dividing line is *not*: symmetry, linearity, homogeneity, simple connectivity. We also know
   which of the 3-world's structures the 7-world excludes. The sharpest open questions this leaves are in §6.

---

## 1. The family and its special primes

Let A be the adjacency matrix. λ = 1 and μ = 2 give

    A² + A − (2m − 2) I = 2J,   i.e.   (A − rI)(A − sI) = 2J,

with r, s = (−1 ± d)/2 and d² = 8m − 7. The multiplicities are integral only if d | 63 (PARTIAL_QUADRANGLES.md
§3), so d ∈ {3, 7, 9, 21, 63} and m ∈ {2, 7, 11, 56, 497}. A conference graph would need 2m = m², so m = 2, which
is integral anyway. Every srg with λ = 1 and μ = 2 has v = (k² + 2)/2, so k is even and the family is exactly
the graphs above.

**Proposition 1.1** (proved; `scripts/three_seven_quotients.py` checks every item).
1. d² ≡ m (mod 7). Hence 7 | k ⟺ 7 | m ⟺ 7 | d, which holds exactly for m = 7, 56, 497: the open members.
2. 7 never divides v = 2m² + 1, for any integer m: that would need m² ≡ 3 (mod 7), and 3 is not a square mod 7.
   When 7 | m, v ≡ 1 (mod 49).
3. 3 | d ⟺ m ≡ 2 (mod 3), which holds for m = 2, 11, 56, 497. 3 never divides k = 2m for these m.
4. 9 | v for all five members, because m ≡ ±2 (mod 9) in every case:
   - 8m = d² + 7, so 3 | d gives m ≡ 2 (mod 9);
   - d = 7 gives m = 7.

   The quotients v/9 are 1, 11, 27, 697 and 54891. So the 3 × 3 grid fits every member numerically.
5. If p | d then r ≡ s (mod p) and (A − rI)² ≡ 2J (mod p). For p = 7, r ≡ s ≡ 3. For p = 3, r ≡ s ≡ 1.

| m | v | d | special primes | 3 divides | 7 divides |
|---|---|---|---|---|---|
| 2 | 9 = 3² | 3 | 3 | v | — |
| 7 | 99 = 3²·11 | 7 | 7 | v | k |
| 11 | 243 = 3⁵ | 9 | 3 | v | — |
| 56 | 6273 = 3²·17·41 | 21 | 3, 7 | v | k |
| 497 | 494019 = 3⁵·19·107 | 63 | 3, 7 | v | k |

So the prime 3 always lives in v, and the prime 7, when it is special, lives in k. This matters in §3: the mod-7
trace argument bites because v is invertible mod 7. The analogous mod-3 argument is empty because 3 | v.

## 2. The eight srg(243, 22, 1, 2) graphs

BvLS is built here from the ternary Golay code. The seven others are the owner's earlier work: edge lists
(2673 edges each, verified here to be srg(243, 22, 1, 2)), kept with their earlier names.
`scripts/three_seven_243.py` computes:
- the 3 × 3 grids (induced K₃ × K₃) per vertex;
- the non-flat flags per vertex. A flag (x, a), with a a neighbour of x, is *flat* when the transport from x to
  a sends the two points of each line through x onto the two points of one line through a;
- by exact SAT, a regular spread (an equitable partition into 81 lines) and an equitable partition into 27 grids.
  Every partition found is re-checked, and its quotient computed.

Output: `results/three_seven/graphs243.txt`. The fundamental groups (last column) are from §5.

| graph | |Aut| *(earlier work)* | grids (per vertex) | non-flat flags per vertex | vertex-transitive | regular spread | grid partition: lines per quotient triangle | π₁ |
|---|---|---|---|---|---|---|---|
| BvLS | 3 849 120 | 1485 (55) | 0 (grid-full) | yes | yes | t ∈ {0, 9} | Z₃⁶ |
| twin243 | 4320 | 405 (13, 19, 55) | 0, 18, 20 | **no** | yes | t ∈ {0, 9} | Z₃ |
| gamma3_aut864 | 864 | 621 (23) | 19, 20 | **no** | yes | t ∈ {0, 9} | Z₃ |
| gamma4_aut3888 | 3888 | 837 (31) | 14, 20 | **no** | yes | t ∈ {0, 9} | Z₃ |
| new243_tricayley_Z3x4_grids25 | 2916 | 675 (25) | 22 | yes (a Cayley graph) | no | t ∈ {0, 9} | 1 |
| new243_trade_aut108 | 108 | 459 (17) | 22 | **no** (243 ∤ 108) | no | t ∈ {0, 3, 9} | 1 |
| new243_trade_aut162 | 162 | 459 (17) | 22 | **no** (243 ∤ 162) | no | t ∈ {0, 3, 9} | 1 |
| new243_trade_aut108_b | 108 | 513 (19) | 20, 21, 22 | **no** | no | t ∈ {0, 9} | 1 |

**Observation 2.1** (observed; exact).
1. All eight are strongly regular with these parameters.
2. Seven are twisted (not grid-full). By Makhnev's theorem or directly, they are not linear representations:
   in a linear representation every transport is a translation, hence flat.
3. Four are not vertex-transitive: their per-vertex counts are not constant. This agrees with the vertex
   orbits computed in the earlier work, [3, 60, 180] for the twin, [27, 108, 108] for Γ₃ and [81, 162] for Γ₄.
   The automorphism group orders of the earlier work (108 and 162, not divisible by 243) show that the two other
   trade graphs are not vertex-transitive either. So six of the eight are not. The tri-Cayley graph is a
   Cayley graph of a non-abelian group of order 243 *(earlier work)*.
4. The invariants computed here separate at least seven isomorphism classes. The trade graphs aut108 and aut162
   agree on every one of them; the earlier work separates them by automorphism group order.
5. **Every one of the eight has an equitable partition into 27 grids, with quotient K₉,₉,₉.** For BvLS, the
   twin, Γ₃ and Γ₄ this is *(earlier work)*: 55, 10, 15 and 19 such partitions. It is new for the four
   spread-free graphs. Regular spreads exist exactly in the four graphs of the first block, with quotient the
   Brouwer–Haemers graph srg(81, 20, 1, 6) (the spread-free four are *(earlier work)*). "No" is a SAT
   unsatisfiability verdict; no proof certificate was kept.
6. In the grid partitions found, a quotient triangle (three pairwise joined grids) carries t lines meeting all
   three grids.
   - In six graphs t ∈ {0, 9}. The 81 triangles with t = 9 then decompose K₉,₉,₉ into triangles, i.e. they form
     a Latin square of order 9.
   - In the trade graphs aut108 and aut162 the found partition has t ∈ {0, 3, 9}.

So the grid partition survives every local move that has been made at 243, including those that destroy the
spread, the symmetry and the flatness. It is the most robust structure known in the 3-world.

## 3. Quotients by sub-members, and the mod-7 selection rule

**Theorem 3.1** (quotient rule; proved). Let Γ be a member with m lines per point, and let Π be a partition of its
points into cells. Suppose each cell induces a member with m₀ lines per point: v₀ = 2m₀² + 1 points, and m₀ = 1
means a line.
1. A line of Γ meets a cell in 0, 1 or 3 points.
2. A point has at most one neighbour in each cell other than its own.
3. If Π is equitable, two cells are joined by a perfect matching or not at all. The *quotient graph* (cells
   adjacent when joined) is then

       srg(v/v₀, 2(m − m₀), (2m₀ − 1)², 4m₀² + 2),   with eigenvalues r − 2m₀ and s − 2m₀

   (complete when one of them has multiplicity 0).

*Proof.*
1. Suppose a line {x, y, z} has x, y ∈ C and z ∉ C. The edge xy lies in a triangle inside C, because C induces a
   graph with λ = 1. In Γ it lies in only one triangle, so z ∈ C.
2. Let x ∉ D have two neighbours y, y′ ∈ D.
   - If y ~ y′, then {x, y, y′} is a line with two points in D, so x ∈ D by item 1.
   - Otherwise y and y′ have two common neighbours inside D (because μ = 2 in D) and x besides. That is three,
     against μ = 2 in Γ.
3. Equitable means every point of C has the same number, 0 or 1, of neighbours in D. The quotient matrix is
   B = 2m₀I + A_Q. Its eigenvalues are eigenvalues of Γ, with k simple. So A_Q is connected and regular of valency
   2(m − m₀), with other eigenvalues r − 2m₀ and s − 2m₀. Then μ′ = k′ + r′s′ = 4m₀² + 2 and
   λ′ = μ′ + r′ + s′ = (2m₀ − 1)². ∎

The quotient matrix of an equitable partition also gives a trace condition.

**Proposition 3.2** (mod-7 selection rule; proved). Let 7 | m, and let Π be an equitable partition into t cells,
where cell i induces a c_i-regular graph. Then Σ c_i ≡ 3(t − 1) (mod 7). If all cells have n₀ points and degree
c, then

    c ≡ 3(1 − n₀)   (mod 7).

For cells that are sub-members (c = 2m₀, n₀ = 2m₀² + 1) this reads m₀(m₀ − 2) ≡ 0, i.e. m₀ ≡ 0 or 2 (mod 7).

*Proof.* tr B = Σ c_i = k + a·r + b·s with a + b = t − 1. Modulo 7 we have k ≡ 0 and r ≡ s ≡ 3. For equal cells,
t·n₀ = v ≡ 1 (mod 7) (Proposition 1.1), so multiplying t·c ≡ 3(t − 1) by n₀ gives c ≡ 3(1 − n₀). For sub-members:
2m₀ ≡ −6m₀² ≡ m₀² (mod 7). ∎

For 99 and equal cells this is the trace condition of the earlier work, which leaves only 11 grids or 3 cells of
33 *(earlier work)*. The point here is that one congruence handles all three open members at once.

The mod-3 analogue (when 3 | d: k ≡ r ≡ s ≡ 1) gives Σ c_i ≡ t (mod 3). Because 3 | v, it says nothing when
3 | t. It excludes none of the partitions in Table 3.3.

**Table 3.3** (`scripts/three_seven_quotients.py`, exact rational arithmetic; output
`results/three_seven/quotients.txt`).

| member | lines (m₀ = 1) | grids (m₀ = 2) | 243-blocks (m₀ = 11) |
|---|---|---|---|
| 9 | K₃ | — | — |
| 99 | srg(33, 12, 1, 6): multiplicity 180/7, impossible *(earlier work)* | K₁₁ *(earlier work)* | — |
| 243 | srg(81, 20, 1, 6), Brouwer–Haemers (exists) | K₉,₉,₉ (exists) | — |
| 6273 | srg(2091, 110, 1, 6): 9020/7, impossible *(earlier work)* | **srg(697, 108, 9, 18)**: 6^492, (−15)^204; Krein and absolute bound pass; **open ("?") in Brouwer's table** | 243 ∤ 6273 |
| 494019 | srg(164673, 992, 1, 6): 621984/7, impossible *(earlier work)* | **srg(54891, 990, 9, 18)**: 27^31350, (−36)^23540; integrality and Krein pass | srg(2033, 972, 441, 486): 12084/7, impossible |

Every impossibility in the table has denominator 7, as Proposition 3.2 predicts. Every grid case passes.

**Corollary 3.4** (proved).
1. No open member has an equitable partition into lines or into copies of the 243-graph.
2. An equitable grid partition of 6273 would yield an srg(697, 108, 9, 18), and one of 494019 an
   srg(54891, 990, 9, 18).
3. This test could have failed: had either parameter set been infeasible, equitable grid partitions of the
   sibling would have been excluded. Both pass. So the selection rule points at grids for all three open
   members, exactly the structure that is universal at 243 (Observation 2.1.5).

**Remark 3.5** (tight sub-members; proved). Interlacing gives, for an n₀-set inducing a c-regular graph,
c − n₀k/v ≤ r(1 − n₀/v). Equality means the set is a perfect code for the r-eigenspace: every outside point has
the same number of neighbours in it. For a sub-member, equality reduces to m₀ = m or m₀ = (d + 1)/4.
- For 99 (d = 7) this is m₀ = 2. Every grid of a 99-graph is a perfect code, and any 11 disjoint grids form an
  equitable partition with quotient K₁₁ *(earlier work)*.
- For 243 and 6273 it is not an integer.
- For 494019 it is m₀ = 16. But srg(513, 32, 1, 2) is not a member (8·16 − 7 = 121 and 11 ∤ 63).

So grids are tight only at 99. That is why the 99-graph's grid theory (the 11-grid fabric) is so rigid.

**Remark 3.6** (the 243 pattern cannot occur at 99; proved). Let a 99-graph have 11 disjoint grids.
- Every point x of a grid C has one neighbour in each of the other ten grids, on five lines. So x induces a
  perfect matching of the other ten grids.
- The nine points of C induce nine matchings, covering the 45 pairs with total multiplicity 45. So the mean of t
  over quotient triangles is exactly 1.
- The 243 pattern t ∈ {0, 9} would make the t = 9 triangles a Steiner triple system on 11 points. There is none
  (11 ≡ 5 mod 6, and 9 ∤ 165).

So a 99-graph cannot copy the Latin-square organisation that six of the 243-graphs show. Its grids would have to
be woven irregularly. That is the mixed regime of the earlier 11-grid fabric analysis, the one regime it left
open. (The all-anti regime gives a projective plane of order 10 with a polarity and is excluded by Lam; the
all-isomorphism regime is contradictory *(earlier work)*.)

## 4. (1,2)-geometries are finite and small

A *(1,2)-geometry* with m lines per point is a connected graph in which every edge lies in exactly one triangle,
every point is on m triangles, and two points at distance 2 have exactly two common neighbours (SYMMETRY99.md).
The members of the family are the (1,2)-geometries of diameter 2. Fix a base point and write Gᵢ for the points
at distance i, the *level* i. For a point y write c(y), a(y), b(y) for its numbers of neighbours one level down,
at the same level and one level up.

**What the earlier work proved** *(earlier work: the unfolding notes of 26 and 27 November 2026; Lean for
m = 7)*.
- *Sliding bijection.* For an edge y–z with third point t, the neighbours of y other than z, t correspond
  bijectively to the neighbours of z other than y, t: each v goes to the second common neighbour of v and z.
- *Pointwise inequality.* If z is one level above y, then c(z) − b(z) ≥ c(y) − b(y) + 3. So c ≥ level,
  c(z) ≥ c(y) + 1 along every up-edge, and b ≤ c + 2m − 3·level.
- *Size bound.* With 7 lines per point there are at most 3⁷ = 2187 points (Lean, `card_le_of_connected`; the
  ternary cube H(7, 3) attains it). The proof counts each point with weight 1/c along each of its down-edges.
- *Consequences for a 99-graph.* Its universal cover (§5) has 99n ≤ 2187 points, so n = |π₁| ≤ 22. Every group
  of order at most 22 is solvable. So a 99-graph is simply connected, or it has a connected cyclic cover of
  prime order p ≤ 19. A linear programme with further lemmas lowers this to n ≤ 18 and p ≤ 17 (certified
  arithmetic, hand lemmas, not refereed).

An earlier version of this section proved only c ≥ level and a count of at most 15123 points for m = 7. Both
are weaker rediscoveries of the items above and are withdrawn.

**Theorem 4.2** (proved for 2 ≤ m ≤ 60 and m = 100, 200, 497). A (1,2)-geometry with m lines per point has at
most 3^m points, with equality only for H(m, 3). The bound is the earlier work's (stated there for every m,
proved in Lean for m = 7). The computation for general m and the equality case are new.

*Proof.* The pointwise inequality uses only the local rules, so it holds for every m. Call a type (i, c)
(level i, c down-neighbours) admissible when i ≤ c ≤ 2m and bmax(i, c) ≥ 0, where

    bmax(i, c) = min(2m − c, c + 2m − 3i),
    val(i, c)  = 1 + bmax(i, c) · max { val(i + 1, c′)/c′ : c′ ≥ c + 1, (i + 1, c′) admissible },

and val(i, c) = 1 when no type above is admissible.
1. *The count.* Give each point z the share s(z) = 1 + Σ s(w)/c(w), summed over its up-neighbours w. Each
   point is counted exactly once in the share of the base point, because the weights along the up-paths
   leading to it add up to 1. By downward induction on the level, s(y) ≤ val(type of y). So the number of points
   is at most 1 + 2m · val(1, 1).
2. *The value.* `scripts/three_seven_size.py` computes val in exact rational arithmetic. In every case listed,
   1 + 2m · val(1, 1) = 3^m. At every level, val(i + 1, c′)/c′ is strictly decreasing in c′, so each maximum is
   attained only at the smallest admissible c′.
3. *Equality.* With 3^m points every inequality of the count is tight. By induction on the level, a point of
   type (i, i) then has b = bmax(i, i) = 2m − 2i, and each of its up-neighbours has type (i + 1, i + 1). So
   every point at distance i has c = i, a = i and b = 2m − 2i, from every base point. The graph is
   distance-regular with the intersection array of H(m, 3), and by Egawa's theorem (1981) it is H(m, 3). ∎

Step 3 uses the strict decrease found in step 2, which is why the theorem is stated for the values of m that
were run. They include every member of the family. A proof of the recursion for all m is not written.

A stronger, line-wise form also holds in every geometry tested. Let αᵢ be the least number of lines through a
point of Gᵢ that meet Gᵢ₋₁. Then αᵢ ≥ i would give b ≤ 2m − 2i directly. It is not needed for Theorem 4.2.
`scripts/three_seven_layers.py` (output `results/three_seven/layers.txt`) checks c ≥ level and αᵢ ≥ i on the
following geometries. Both hold in every case.

| geometry | m | points | layers | min cᵢ | min αᵢ |
|---|---|---|---|---|---|
| H(3,3), H(4,3), H(5,3) | 3, 4, 5 | 3^m | binomial | i | i |
| T(5) | 5 | 75 | 1, 10, 40, 22, 2 | 0, 1, 2, 6, 10 | 0, 1, 2, 4, 5 |
| T(7) | 7 | 147 | 1, 14, 84, 48 | 0, 1, 2, 7 | 0, 1, 2, 7 |
| T(11) | 11 | 363 | 1, 22, 220, 120 | 0, 1, 2, 11 | 0, 1, 2, 11 |
| T(13) | 13 | 507 | 1, 26, 312, 162, 6 | 0, 1, 2, 18, 26 | 0, 1, 2, 12, 13 |
| BvLS | 11 | 243 | 1, 22, 220 | 0, 1, 2 | 0, 1, 2 |

## 5. The triangle-and-square complex

Let K(Γ) be the 2-complex with the points and edges of Γ, a triangle on every line and a square on every
4-cycle. In a (1,2)-geometry every 4-cycle x–y–z–w joins two points at distance 2 through their two common
neighbours. The complex, its universal cover (the "unfolding") and most of this section are in the earlier
work's notes *(earlier work)*; what is new is marked.

**Lemma 5.1** (proved; earlier work). Every covering of K(Γ) is again a (1,2)-geometry with the same m.

*Proof.* The covering map is injective on the star of every point, and 2-cells lift. A line lifts to a
triangle, and every triangle upstairs maps to a line, so every edge upstairs lies in exactly one triangle.

Let x̃ and z̃ be at distance 2 upstairs, with a common neighbour ỹ. Their images x and z are distinct neighbours
of y.
- If x ~ z, the triangle on x, y, z lifts at ỹ and joins x̃ to z̃. So x and z are at distance 2.
- Their square through y lifts along x̃ỹz̃ and supplies a second common neighbour.
- A third common neighbour would map to a third common neighbour of x and z. ∎

So π₁(K(Γ)) is finite (§4), and Γ is a quotient of a simply connected (1,2)-geometry by a group of
that order acting freely. Makhnev's theorem says that for a grid-full member this geometry is H(m, 3), so
v | 3^m and v = 3^n. That is one proof that a 99-graph is twisted *(earlier work, cited: Makhnev 1988)*. The
earlier "F2′" route hoped for a similar divisibility contradiction for twisted members. It was killed outside
diameter 2 by two twisted diameter-3 examples with H₁ = 0, and left open for strongly regular graphs *(earlier
work)*.

`scripts/three_seven_homology.py` computes, for each geometry:
- dim H₁(K; F_p) for p = 2, 3, 5, 7 and 32749 (the last certifies H₁(K; Q) = 0);
- a *propagation certificate* for π₁ = 1. In the presentation of π₁ (generators the non-tree edges, relators
  the 2-cells), a relator all of whose edges but one are already trivial makes the last one trivial. If every
  edge becomes trivial, π₁ = 1;
- for a graph with H₁(K; F₃) of dimension r > 0, the connected Z₃^r-cover built from r independent cocycles.
  The script then certifies that cover simply connected, or, when it has 3^m points, checks that it is
  distance-regular with the intersection array of H(m, 3), which characterises H(m, 3) (Egawa 1981).

Output: `results/three_seven/homology.txt`. The earlier work did the same computation with its own tool
(generators the non-tree edges, relators the 2-cells, generators removed by short relators, then Smith normal
form). The script here is an independent re-implementation.

**Observation 5.2** (observed; exact, every claim certified as described; the rows with m = 11 are earlier
work, re-verified).

| geometry | m | points | dim H₁(F₂, F₃, F₅, F₇, F₃₂₇₄₉) | π₁ | universal cover |
|---|---|---|---|---|---|
| H(2,3), H(3,3), H(4,3) | 2–4 | 3^m | 0 | 1 (certified) | itself |
| dodecahedral geometry | 3 | 20 | 0 | **1 (certified)** | itself |
| T(5) | 5 | 75 | 0 | **1 (certified)** | itself |
| T(7) = G₁₄₇ | 7 | 147 | 0 | **1 (certified)** | itself |
| BvLS | 11 | 243 | 0, 6, 0, 0, 0 | Z₃⁶ | H(11, 3) (177147 points, verified) |
| twin243, gamma3, gamma4 | 11 | 243 | 0, 1, 0, 0, 0 | **Z₃** | 729 points, layers 1, 22, 220, 400, 82, 4 (certified simply connected) |
| the four spread-free graphs | 11 | 243 | 0 | **1 (certified)** | itself |

The earlier work had found H₁ = 0 over F₂, F₃, F₅, F₇ and Q for the twisted examples on 20 and 39 points, then
the exact fundamental groups of all eight 243-graphs, and it built the three 729-point covers (simply connected,
layers 1, 22, 220, 400, 82, 4) *(earlier work)*. Every m = 11 row above agrees with it. The rows T(5) and T(7) are
new.

So within the 3-world, BvLS is the only one of the eight that is a folding of the ternary cube. Three more fold
a 729-point geometry, and four fold nothing. The split coincides with the existence of a regular spread, and one
direction of that is a theorem *(earlier work)*.

**Proposition 5.3** (proved; earlier work, "S2"). Let Γ = srg(243, 22, 1, 2) have a regular spread S whose matchings can be made
translations: the points of each spread line can be labelled by Z₃ so that every matching between adjacent
spread lines is x ↦ x + a. Then H¹(K(Γ); F₃) ≠ 0. So K(Γ) has a connected triple cover, and π₁(K(Γ)) maps
onto Z₃.

The earlier work states this with the order-3 symmetry t that rotates every spread line, which is the same
hypothesis. Its cocycle is +1 on v → t(v) and 0 elsewhere, and it proves that the cocycle is not a coboundary
whenever v > 3(k − 1), i.e. for every member except the grid. The proof below is a second one, through the
quotient; item 2 is used again in Proposition 5.4.

*Proof.* Put h = 0 on the edges of spread lines and h = a on the edges of the matching from one spread line to
another.
1. *Every quotient triangle closes.* The quotient is Brouwer–Haemers srg(81, 20, 1, 6), with 270 triangles.
   Above each quotient triangle the matchings form a 2-regular graph on 9 points: three triangles, a 3-cycle and
   a 6-cycle, or a 9-cycle. Only the first carries lines of Γ, three of them. Γ has 891 − 81 = 810 lines outside
   S, which equals 3 · 270. So the composition of the matchings around every quotient triangle is the identity.
2. *h vanishes on every 2-cell.*
   - A spread line: 0.
   - Any other line: it lies over a quotient triangle, which closes by item 1.
   - A 4-cycle with no spread edge: it lies over a closed 4-walk of the quotient.
   - A 4-cycle with two spread edges: they are opposite, and the two matching edges cancel.
   - A 4-cycle with exactly one spread edge x–y: it would lie over a quotient triangle whose matchings carry y
     to x ≠ y, against item 1.
3. *h is not a coboundary.* If h = δφ, then φ is constant on spread lines and a is a coboundary on the quotient.
   Relabelling then makes every matching label-preserving, and Γ ≅ BH □ K₃. But two points of one label over
   non-adjacent quotient vertices would then have 6 common neighbours, not 2. ∎

The script checks the hypothesis on all four spread graphs (the matchings become translations after
relabelling). It also verifies the conclusion directly: the explicit cocycle vanishes on all 14256 2-cells and
is not a coboundary.

**Proposition 5.4** (proved; new). In the situation of Proposition 5.3, let Γ′ be Γ with the edges of the spread
lines removed.
1. Γ′ is a (1,2)-geometry with 10 lines per point.
2. The triple cover defined by h is Γ′ □ K₃ (Cartesian product with a line).

*Proof.*
1. Every edge of Γ′ lies in exactly one triangle of Γ′, namely its line of Γ, whose three points lie in three
   different spread lines. Let x and z be at distance 2 in Γ′. They are not in one spread line, since such
   points have no common neighbour in Γ′. So they are at distance 2 in Γ, with two common neighbours forming a
   4-cycle. By item 2 of the previous proof that 4-cycle has no spread edge, or two opposite ones. The second
   case would leave no common neighbour in Γ′. So both common neighbours survive. Γ′ is connected because the
   cover below is.
2. Write a point of Γ as (L, i): its spread line and its label. The cover has points (L, i, t), with matching
   edges (L, i, t) – (L′, i + a, t + a) and spread edges (L, i, t) – (L, j, t). In the coordinates ((L, t), i − t),
   the matching edges keep i − t and act as Γ′ on (L, t), and the spread edges change only i − t. ∎

For the twin, Γ₃ and Γ₄, π₁ = Z₃, so their universal cover is Γ′ □ K₃. The complex of a Cartesian product is
the 2-skeleton of the product of the two complexes, so π₁(Γ′) = π₁(Γ′ □ K₃) = 1. In particular Γ′ is a *simply
connected* (1,2)-geometry with 10 lines per point on 243 points, of diameter 4 (layers 1, 20, 180, 40, 2). These
are new examples of (1,2)-geometries. (The earlier work built the three covers but did not identify them as
products.)

**Proposition 5.5** (every member is a perfect code in each of its covers; proved; earlier work). Let Γ be a member, let
X → Γ be a connected covering of K(Γ), and let F be the fibre over a point x. Then the balls of radius 2 around
the points of F partition X. So F is a perfect 2-error-correcting code in X: distinct points of F are at distance
at least 5. Also |X| = v·|F|.

*Proof.*
1. Every closed walk of length at most 4 in Γ bounds in K(Γ).
   - A closed walk of length 2 is a backtrack.
   - A closed walk of length 3 is a triangle, hence a line.
   - A closed walk x–y–z–w of length 4 on four distinct points is a 4-cycle. It has no chord, since a chord xz
     would put the edge xz in two lines. So x and z are at distance 2, and the walk is a square of K(Γ).
   - Walks of length 4 with a repeated point reduce to the cases above.

   So such a walk lifts to a closed walk in X.
2. Let z̃ ∈ X. Γ has diameter 2, so a path of length at most 2 from the image of z̃ to x lifts to a path from z̃
   to a point of F.
3. Let f, f′ ∈ F both lie within distance 2 of z̃. The walk f → z̃ → f′ has length at most 4 and maps to a
   closed walk at x. That walk bounds, so its lift is closed, and f = f′. ∎

The earlier work states this for the universal cover: the ball of radius 2 around a lift of x maps bijectively
onto Γ, so the deck orbit of the lift is a perfect 2-error-correcting code. The form above, for any connected
cover, has the same proof.

`scripts/three_seven_perfect.py` (output `results/three_seven/perfect_codes.txt`) checks the conclusion on the
four covers built above, for the fibres over three points each. Every vertex of the cover is counted once per
fibre point within distance 2, so the test could fail.
- In H(11, 3), the cover of BvLS, the fibres have 729 words, and their balls of radius 2 partition the cube.
- In the 729-point covers of the twin, Γ₃ and Γ₄, the fibres have 3 points.

A ball of radius 2 in a (1,2)-geometry has 1 + 2m + 2m(m − 1) = 2m² + 1 points. This is also the size of a
ball of radius 2 in the ternary cube H(m, 3). So the family's v = 2m² + 1 has a meaning: a member is a single
such ball, closed up on itself.

**Corollary 5.6** (proved; the divisibility is earlier work, the identification of the code uses the classification
of perfect codes). Suppose the universal cover of a member
is the ternary cube H(m, 3). Then m = 2 or m = 11. For m = 11 the fibres are ternary codes of length 11 with 729
words and minimum distance 5, which are the parameters of the ternary Golay code. Such a code is unique up to
equivalence (Delsarte–Goethals 1975).

*Proof.* By Proposition 5.5 a fibre is a perfect 2-error-correcting code in H(m, 3). Over a three-letter
alphabet such a code is either trivial or has the parameters of the ternary Golay code (Tietäväinen 1973;
Zinoviev–Leontiev 1973). The trivial case is a single word, whose ball must be all of H(m, 3), so m ≤ 2. ∎

With Makhnev's theorem (a grid-full member is covered by H(m, 3)), this is a second explanation of why an anchor
exists only at 9 and 243. An anchor is a folding of the cube by a perfect code, and perfect ternary 2-codes exist
only in lengths 2 and 11. The earlier work had both halves: a folded ternary cube is a perfect code, so
1 + 2m² must divide 3^m, which leaves m = 2 and 11 *(earlier work)*.

For the open members, Proposition 5.5 restates existence *(earlier work)*. A 99-graph is a simply connected
(1,2)-geometry X with 7 lines per point, divided by a group of order n ≤ 22 (n ≤ 18 by the later linear
programme) that acts freely and whose orbits are perfect 2-codes in X. For n = 1 this is empty: Γ is its own universal cover. For n > 1, X would be a twisted cube that contains the
99-graph as a perfect code.

**What this says about 3 and 7.**
- The mechanism of Proposition 5.3 needs a regular spread, and the open members have none (Corollary 3.4;
  earlier work).
- Simply connected members exist (the four spread-free 243-graphs, earlier work). So a putative 99-graph may well
  be its own universal cover, and no divisibility argument through covers can exclude it. The F2′ route is dead in
  diameter 2 as well.
- For m = 7 two simply connected (1,2)-geometries are known: T(7) with 147 points (certified here) and H(7, 3)
  with 2187 points. Neither covers a 99-graph: 99 divides neither 147 nor 2187. A 99-graph's universal cover
  would be a third one, with 99n points for some n ≤ 22.
- Every group of order at most 22 is solvable. So π₁ of a 99-graph is trivial or maps onto Z_p with p ≤ 19, and
  then H¹(K; F_p) ≠ 0 and there is a regular Z_p cover with 99p points *(earlier work; p ≤ 17 by the later linear
  programme, not refereed)*.

## 6. Why 3 works and 7 does not: synthesis

**What the 3-world has.**
- An anchor: a member that is grid-full (every pair of lines at a point spans a grid), linear (a Cayley graph on
  F₃ⁿ whose lines are cosets) and highly symmetric. It is a folding of the ternary cube H(m, 3) by a ternary code:
  trivial for 9, Golay for 243. By Corollary 5.6 these are the only perfect codes that can occur. Over F₃ the
  triangles come for free, since x, x + h, x + 2h is always a line.
  That is why the prime 3, the size of a line, is the natural home of the family.
- A cloud of relatives built from 3-adic data *(earlier work)*: BvLS switched at a line, covers of the
  Brouwer–Haemers graph, graphs with a semiregular Z₃⁴, and trades. They lose flatness, symmetry, spreads and even
  the ternary cover, but they keep the equitable grid partition with quotient K₉,₉,₉ (Observation 2.1).

**What the 7-world is known not to have.**
- No anchor of the 3-world kind.
  - A grid-full member must have v = 3ⁿ (Makhnev).
  - A linear member must have r − s a power of 3 (Delsarte; Calderbank's classification, PARTIAL_QUADRANGLES.md
    §3).
  - None of the open v is a power of 3.
  - A 99-graph has at most 3 automorphisms (refereed: Behbahani–Lam 2011, Makhnev–Minakova 2004,
    Crnković–Maksimović 2020). An
    unrefereed 2026 preprint argues that it has none, conditional on companion manuscripts (FOUR_VERTEX.md,
    after Corollary 1).
- No cloud built from a group. A group of order at most 3 cannot be used to build a 99-graph. Without a symmetric
  member there is also no known starting point for local moves: the "asymmetric orphan" observation
  *(earlier work)*.
- No regular assembly from lines or from 243-blocks (Corollary 3.4), and no Latin-square weaving of grids at 99
  (Remark 3.6).

**What is not excluded.** An anchor of some other kind: a structure, not of the 3-world type, from which a
7-member could be built. Nothing above rules one out. Finding one or excluding every one is the open problem.

**What the two worlds share.**
- The 3 × 3 grid. It fits numerically everywhere (9 | v). It is the only sub-member allowed as an equitable cell
  in the 7-world (Proposition 3.2). It is universal in the known 3-world (Observation 2.1.5). And it is tight
  exactly at 99 (Remark 3.5).

**The hidden structure the user asked about.** Two candidates stand out.
1. *The grid partition.* If every member must contain an equitable grid partition, as all eight known
   243-graphs do, then:
   - the 99-graph reduces to the mixed regime of the 11-grid fabric;
   - 6273 reduces to the existence of srg(697, 108, 9, 18), which is open;
   - 494019 reduces to srg(54891, 990, 9, 18).
2. *The 7-adic structure.* It is uniform over the three open members: (A − 3I)² ≡ 2J (mod 7), v ≡ 1 (mod 49),
   the GF(7) code of CODE99.md, and Proposition 3.2. A non-existence proof that works modulo 7 would kill all
   three at once. Conversely, a construction cannot start from a 3-world anchor, so the known 3-adic routes do
   not apply. What a construction could start from is unknown. [MOD7_CODE.md](MOD7_CODE.md) develops the
   7-adic side.

**The sharpest open questions this leaves.**
1. Must an srg(v, 2m, 1, 2) contain a partition into disjoint grids? Is there a counterexample among
   switchings at 243? For 99 the relevant tools already exist *(earlier work)*: grids are perfect codes, the Gram
   matrix of grids has rank at most 54, and at most 11 grids are pairwise disjoint.
2. Does srg(697, 108, 9, 18) exist?
3. Is π₁(K(Γ)) ≠ 1 equivalent to having a regular spread for srg(243, 22, 1, 2)? This holds for 8 of 8 graphs,
   and it is open in the earlier work too. (By Theorem 3.1 a regular spread has quotient
   srg(v/3, 2m − 2, 1, 6), which is feasible only at 9 and 243. At 9 the grid has a regular spread and is simply
   connected, so the equivalence is special to 243.)
4. *(The earlier work's open problem.)* Which of the primes 2, 3, 5, 7, 11, 13, 17 can be the order of a cyclic
   cover of a 99-graph? Equivalently (Proposition 5.5): which simply connected (1,2)-geometries with 7 lines per
   point carry a free action of a group of order n ≤ 18 whose orbits are perfect 2-codes? A 99-graph is either
   simply connected or arises this way.
5. Prove the recursion of Theorem 4.2 for every m, or prove αᵢ ≥ i, which would give the bound by a one-line
   count.

## 7. "Can an srg(v, k, 1, 2) be divisible by 7?"

Evaluated precisely:
- **v**: never, for any m (Proposition 1.1.2). The question cannot be about v.
- **k**: exactly the open members. "There is no srg(v, k, 1, 2) with 7 | k" is equivalent to the non-existence of
  all three of 99, 6273 and 494019. It is a restatement, not a reduction. But it is the right restatement: every
  structural fact that distinguishes the open members is a statement about the prime 7 — the eigenvalue
  collapse, the code, the selection rule. The facts that make the existing ones work are statements about the
  prime 3 dividing v.
- **|Aut|**: an automorphism of order 7 of a 99-graph is excluded in the literature (Behbahani–Lam). Since 7 ∤ v,
  any such automorphism of an open member would have fixed points. The fixed subgraph is again a member or a
  small graph (the earlier work's nesting table).

The user's instinct that "the question is no longer whether Conway's graph exists but whether 7 can divide k" is
sound in this sense. All three open cases are one 7-adic question, and the tools should be chosen for that
prime.

## 8. Route (d) (background runs)

The symmetric Nullstellensatz test of `crosspoll/methods/ns/` ran through the night:
- m = 7, degree 3, modulo 101: **no refutation**. This is the prime at which a refutation would have been a
  proof. The certificate kills all 65145 rows and was re-checked from a fresh rebuild of the system.
- m = 5 and m = 6, degree 3, modulo 11: no refutation, although srg(51, 10, 1, 2) and srg(73, 12, 1, 2) are
  excluded by their eigenvalues. So degree 3 is blind there too, as it is at 33 vertices. In the whole family it
  refutes only the 19-vertex case.

Details and certificates are in `crosspoll/methods/ns/RESULTS.md`.

## 9. Corrections to other notes

- **PARTIAL_QUADRANGLES.md §3 and §7.** "The 3/7 split is precisely linear / not linear" is correct about the
  constructions, not about the members. The 3-world contains seven non-linear members (§2). The conjecture of §7
  item 4 is false as stated:
  - the twisted srg(243, 22, 1, 2) are partial quadrangles with s = 2;
  - they are not generalized quadrangles;
  - they do not come from one (μ = 2 excludes both templates, as §3 there shows);
  - they are not linear representations.

  A repaired form ("… or obtained from a linear representation by switching") would still imply non-existence
  of the open members, since 99, 6273 and 494019 are not powers of 3. But it is ad hoc.
- **SYMMETRY99.md Observation 3.2 and §5.** Homogeneity fails for (1,2)-geometries, already in diameter 2:
  - six 243-graphs are not vertex-transitive;
  - in Γ₃ and Γ₄ flat and non-flat transports coexist.

  The central inversions generate a vertex-transitive group (every neighbour of x is the image of x under the
  central inversion at the third point of their line). So in a graph that is not vertex-transitive, some
  central inversion is not an automorphism. The branch "if Observation 3.2 holds for all (1,2)-geometries, then
  no 99-graph exists" is therefore void. The other branch applies: nothing known prevents a 99-graph from being
  asymmetric.

## Reproduce

    python3 -I scripts/three_seven_quotients.py                 # §1, §3: family, quotient rule, mod-7 rule
    python3 -I scripts/three_seven_243.py [edge lists]          # §2: the 243-graphs (BvLS built in)
    python3 -I scripts/three_seven_size.py                      # §4: Theorem 4.2 (the 3^m recursion, exact)
    python3 -I scripts/three_seven_layers.py                    # §4: layers, c >= level, alpha_i (its crude
                                                                #     bound B(m) is superseded by Theorem 4.2)
    python3 -I scripts/three_seven_homology.py [edge lists]     # §5: H_1, pi_1 certificates, covers, spreads
    python3 -I scripts/three_seven_perfect.py [edge lists]      # §5: Proposition 5.5 on the covers

The seven edge lists other than BvLS come from the owner's earlier work and are not in this repository. Each
script takes them as command-line arguments, reads them as data ("u w" per line) and verifies the parameters
before using them. Outputs are in `results/three_seven/`. The SAT calls use pysat (CaDiCaL). Everything else is
exact integer or rational arithmetic, or linear algebra modulo primes with integer-valued entries.
