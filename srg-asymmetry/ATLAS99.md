# Atlas of a Conway 99-graph: everything known, everything open, and what it would look like

This is the most detailed description available of a hypothetical strongly regular graph srg(99, 14, 1, 2)
(Conway's 99-graph problem, one of his five $1,000 problems). It combines:
- the map of the earlier work (`amazing-source/conway99-map`, ids S###-###);
- the December work on this branch: `CODE99.md`, `TWIST99.md`, `FOUR_VERTEX.md`, `FORCED.md` and their scripts;
- the two notes of 11 December 2026 (the grid note and the ternary note);
- new derivations, each checked by brute force on the two graphs in the family that exist.

Nothing here assumes the graph exists, and nothing here proves it doesn't.

**Status key**
- **[D]** Follows from the definition by an argument written here or in `FORCED.md`. Numbers were computed two ways and, where the formula is general, checked by brute force on srg(9,4,1,2) and srg(243,22,1,2).
- **[P]** Proved by hand in the record or the notes.
- **[C]** Computer-assisted with an exact certificate or a replay that passed here.
- **[S]** Solver verdict with no portable certificate.
- **[L]** Literature.
- **[U]** In the record but not audited.

**Contents**
1. The object and its equivalent forms
2. What it looks like: forced structure, from one point to the whole
3. Forced numbers
4. Spectra and geometry
5. Arithmetic: codes, lattices, labellings
6. Symmetry and topology
7. The bounded free part: twist, prisms, grids, ranks
8. What is open: the wiring
9. The family: the 9-vertex and 243-vertex siblings
10. The portrait
11. The frontier: where every method stops

---

## 1. The object and its equivalent forms

A **Conway graph** has 99 vertices, each of degree 14. Adjacent vertices have exactly 1 common neighbour, and
non-adjacent vertices have exactly 2. Each of the following is equivalent to it:

| Form | Status |
|---|---|
| A symmetric 0/1 matrix A with zero diagonal, A·1 = 14·1 and A² + A − 12I = 2J | [D] |
| A partial quadrangle PQ(2, 6, 2): 99 points, 231 lines of 3 points, 7 lines on each point; a point off a line is collinear with at most one of its points; two non-collinear points have exactly 2 common neighbours | [D] |
| A distance-regular graph with intersection array {14, 12; 1, 2}. Its complement is srg(99, 84, 71, 72) | [D] |
| A Seidel matrix S = J − I − 2A with S² = 49(I + J) | [D] |
| 99 equiangular lines in R⁴⁵ at angle arccos(1/7) ≈ 81.8°, using the Gram matrix (S + 7I)/7 of rank 45. The sign of each cosine encodes adjacency: −1/7 for neighbours, +1/7 for the rest | [D] |
| A balanced two-distance set: 99 equal vectors in R⁴⁴ (the −4 eigenspace) with only two angles between them (Section 4) | [D] |
| 99 isotropic points of an elliptic orthogonal space over GF(7), with pairwise products ±1 and vanishing frame operator | [P] CODE99 §4 |
| A self-orthogonal code over GF(7) of dimension g with the right distinguished codewords. The code determines the graph | [P] CODE99 §1–2 |

---

## 2. What it looks like: forced structure, from one point to the whole

Everything in this section holds at **every** point, edge, triangle, square and non-adjacent pair [D] unless
marked otherwise.

### 2.1 One point x: a windmill whose link is a complete graph

- **The windmill.** The 14 neighbours of x form 7 disjoint edges. So x and its neighbours make 7 triangles
  that share only x: the friendship (windmill) graph F₇.
- **The link is K₁₄.** Any two of the 14 edges at x bound exactly one face. For the 7 pairs inside a blade
  it is a triangle. For the other 84 pairs (a, b) it is the square x–a–v_ab–b, where v_ab is the second
  common neighbour of a and b. So, with all triangles and squares filled in, **x is a corner where 7
  triangles and 84 squares meet, and every pair of its edges spans exactly one of them.**
- **Lines at x.** 7 lines pass through x. 84 touch x in exactly one point (6 through each neighbour). The
  other 140 don't touch x at all. No line touches x twice.

### 2.2 From one point, the whole graph is three shells: 1 + 14 + 84

- **Shell 0:** x.
- **Shell 1:** the 14 neighbours (the windmill).
- **Shell 2:** the 84 far points, at distance exactly 2. Nothing is further away.
  - Each far point v is joined to exactly 2 neighbours of x, taken from different blades.
  - Each pair of neighbours from different blades has exactly one far point joined to both. So the far
    points are labelled by these pairs: 84 = C(14,2) − 7.
- **The 21 rectangles.** The far points split into 21 groups of 4, one for each pair of blades. A rectangle
  closes into a square exactly when its two blades lie in a common 3×3 grid.
- **The far graph.** The 84 far points induce a 12-regular graph. It consists of exactly **140 triangles**
  (the lines missing x; each far point lies on 5) plus a **2-regular graph F_x** of 84 edges, one per line
  touching x once. F_x is a set of disjoint loops.
  - Each closed rectangle (each grid through x) is one 4-loop of F_x.
  - Loops that are not closed rectangles wander between rectangles. That is how twisting looks from x.
- **Far-graph spectrum:** 12 (×1), 3 (×40), 0 (×7), −2 (×6), −4 (×30). Checked by three moments; the third
  gives exactly 140 triangles. The same derivation predicts the 243-vertex sibling's far spectrum exactly.
- **Attachment matrix.** B (84 far × 14 neighbours) satisfies BᵀB = 11I + J − A₁, where A₁ is the 7-edge
  matching on the neighbours.
- **Equitable partition** {x}, neighbours, far points, with quotient [[0,14,0],[1,1,12],[0,2,12]].

**Per-point cycle counts.** Every point lies on exactly the same number of cycles of each length up to 11.
The reason: rooted closed-walk counts are diagonal entries of matrices in span{I,A,J}, and every
non-cycle walk type lives on a forced pattern. From length 12 on, points can differ, because the number of
prisms through a point varies.

| Length | Cycles through each point |
|---|---|
| 3 | 7 |
| 4 | 84 |
| 5 | 2,100 (1,680 induced pentagons + 420 houses) |
| 6 | 26,040 |
| 7 | 306,936 |
| 8 | 3,870,552 |
| 9 | 48,354,768 |
| 10 | 590,397,360 |
| 11 | 7,143,165,120 |

### 2.3 One edge uv (inside its triangle {u, v, p})

- Exactly **1 triangle and 12 squares** contain uv, so 13 faces meet along every edge.
- **The transport.** Each of the 12 other neighbours a of u has exactly one partner b among the 12 other
  neighbours of v: the second common neighbour of a and v. This is a perfect matching, and every pair
  gives an induced square u–a–b–v. Through it, the 6 other lines at u and the 6 at v link into loops. The
  2-loops are exactly the prisms that have uv as a rung. CODE99 §7 relates the loop type to the residual
  rank of a star, 11 − 2e.
- **Around an edge:** N[u] ∪ N[v] has 27 points and 51 edges inside it. 72 points are adjacent to neither
  end, with exactly **366 edges** among them.
- The 5-part partition {u,v}, {p}, the 24 other neighbours, the 12 other neighbours of p, and the
  remaining 60 is equitable.

### 2.4 One non-adjacent pair {u, w}

- Exactly 2 common neighbours, which are not adjacent. So the pair is the diagonal of exactly one induced
  square.
- 71 points are adjacent to neither u nor w.
- **Closure.** Repeatedly add every point that has 2 neighbours already in the set. The result is a 3×3
  grid or the whole graph [P grid note §9; L Ibrahim–LaFayette–McCall]. At least 2,106 of the 4,158 pairs
  grow into the whole graph [C, using G ≤ 114].

### 2.5 One triangle T = {t₀, t₁, t₂}: the 36 + 60 structure

- **The 36 neighbours** split into three groups Y₀, Y₁, Y₂ of 12. Each group is 6 disjoint pairs
  ("slots"); together with tₐ, each slot is one of the other lines through tₐ.
- Between any two groups there is a **perfect matching**. A point of Yₐ has exactly one neighbour in Y_b.
- The neighbours with these edges form a 3-regular graph B on 36 points.
  - **c(T)** is the number of connected pieces of B (S024-215, S030-57): between 1 and 6.
  - A piece shaped like a prism is exactly a grid on T. So c(T) is at least the number of grids d(T),
    and c(T) = 6 exactly when T lies in six grids.
  - The record proves rank Π_T = 7 + c(T) [P].
- **The 60 far points** (adjacent to no point of T). Each sees exactly 2 points of each group, from
  different slots. Each cross-slot pair of a group has exactly one far point joined to both. So the 60 far
  points are in bijection with the 60 cross-slot pairs of each group: three bijections.
- **Common far neighbours.** For u ∈ Yₐ and v ∈ Y_b (a ≠ b), the number of far points joined to both is
  2 − B_uv − (B²)_uv.
- **Equitable partition** T, neighbours, far points, with quotient [[2,12,0],[1,3,10],[0,6,8]] and
  eigenvalues 14, 3, −4.
- **Far graph of T.** The 60 far points form an 8-regular graph. Its spectrum is fixed by B: it is 8, then
  −1 − θ for each eigenvalue θ ≠ 3 of B on vectors summing to zero on each group, then 3 or −4 for the
  rest. Checked exactly on the 243-vertex sibling.
- **Grids on T:** 0, 1, 2, 3, 4 or 6, never 5 [P grid note §2].
- **Shapes.** The number of possible shapes of B (line configurations) is 187,381,435,694 classes under the
  triangle's symmetry, of which 147,579,095,390 are admissible [C S031-86..92]. The December enumerator
  counted about 1.52·10¹¹ sign-valid classes.

### 2.6 One square Q = a–b–c–d

- **Tips.** Each side lies in exactly one triangle, giving 4 distinct tips, one per side.
  - Tips of neighbouring sides are never adjacent.
  - Tips of opposite sides are adjacent **exactly when Q and those two triangles form a prism**.
- **Layers.** 4 tips; 40 points touching exactly one corner (10 per corner); 51 untouched. No point touches
  two opposite corners. Checked on 9 (4/0/1) and 243 (4/72/163).
- 44 squares share a side with Q, and 244 share exactly one corner.
- Q lies in at most 2 prisms and at most 1 grid.

### 2.7 One induced pentagon

Each side's triangle gives a tip, and the 5 tips are distinct. For each non-adjacent pair of corners, their
second common neighbour (the "diagonal partner") lies outside.

The tips and diagonal partners are all distinct, except in one case: a tip may touch the corner opposite its
side. That tip is then also two of the diagonal partners, which coincide. Over the whole graph this happens
exactly 8,316 − 6P times, in (pentagon, side) pairs. So the layer structure around pentagons is not
forced; it moves with P.

### 2.8 The whole thing as a 2-dimensional complex

Fill in the 231 triangles and 2,079 squares:
- every edge carries 13 faces (1 triangle, 12 squares);
- every vertex link is K₁₄;
- every vertex lies on 7 triangles and 84 squares.

The record's analysis of its coverings ("unfolding"): the complex is either simply connected or a cyclic
cover of prime order at most 17. p = 19 is excluded [U, certified arithmetic, not refereed;
`round2/unfolding.md`].

---

## 3. Forced numbers

**Basic counts**

| Quantity | Value |
|---|---|
| Points, degree | 99, 14 |
| Edges | 693 |
| Triangles | 231 |
| Non-adjacent pairs | 4,158 |
| Induced squares | 2,079 (every 4-cycle is induced) |
| Bowties (two triangles sharing one point, i.e. pairs of lines that meet) | 2,079 |
| Clique number | 3 |
| Independence number | at most 22 (Hoffman) |
| Chromatic number | at least 5 |

**Every 4-point pattern** [D; direct formulas plus all six counting identities]

| Pattern | Count |
|---|---|
| 4 isolated points | 1,469,160 |
| one edge + 2 isolated | 1,517,670 |
| 2 disjoint edges | 126,819 |
| 2-path + isolated | 507,276 |
| triangle + isolated | 13,860 |
| 3-path | 91,476 |
| claw | 27,720 |
| square | 2,079 |
| paw | 8,316 |
| diamond | 0 |
| K₄ | 0 |

**5-point patterns** [D]

| Pattern | Count |
|---|---|
| 5-cycles | 41,580 (33,264 induced pentagons + 8,316 houses; none with 2 chords) |
| induced K₁,₄ | 55,440 |
| crickets | 41,580 |
| bowties | 2,079 |

**Cycles of every length** [D, exact engine `scripts/forced/engine*.py`]. Checked against brute force on the
9-vertex graph at every length (including 0 for lengths 10–12) and on the 243-vertex graph for lengths 3–8.

| Length | Cycles |
|---|---|
| 3 | 231 |
| 4 | 2,079 |
| 5 | 41,580 |
| 6 | 429,660 |
| 7 | 4,340,952 |
| 8 | 47,898,081 |
| 9 | 531,902,448 |
| 10 | 5,844,933,864 |
| 11 | 64,288,486,080 |
| 12 | 707,366,607,948 + 157·P |

**6-cycles by shape**, governed by the one free number P [D]

| Shape | Count |
|---|---|
| induced hexagon | 213,444 − 3P |
| triangle on a pentagon | 158,004 + 6P |
| domino | 37,422 + 3P |
| bowtie closed by a path | 8,316 |
| twisted quadrilateral with both ears | 4,158 − 3P |
| short + long chord | 8,316 − 6P |
| prism | P |

**Walks** [D]. The number of walks of length L between two points depends only on whether they are
equal, adjacent or not. For length 3 the counts are 14, 39 and 26. In general
tr A^L = 14^L + 54·3^L + 44·(−4)^L.

**Interlacing** [D]. Any m points carry eigenvalue 3 at least m − 45 times and −4 at least m − 55 times.

---

## 4. Spectra and geometry

| Object | Spectrum or value |
|---|---|
| A | 14 (×1), 3 (×54), −4 (×44) |
| Projector onto −4 | (27I − 9A + J)/63 |
| Projector onto 3 | (44I + 11A − 2J)/77 |
| Seidel S | 70 (×1), −7 (×54), 7 (×44) |
| NNᵀ = A + 7I (vertex–line incidence) | 21, 10 (×54), 3 (×44) |
| Meet graph of the 231 lines | 18-regular; 18, 7 (×54), 0 (×44), −3 (×132) |
| Far graph at a point | 12, 3 (×40), 0 (×7), −2 (×6), −4 (×30) |

**The two pictures in space** [D]
- **44 dimensions.** 99 unit vectors on a sphere, perfectly balanced: they sum to zero and form a tight
  frame. Neighbours are **106.6°** apart (cosine −2/7). Non-neighbours are **88.0°** apart (cosine 1/28).
  Each point is almost perpendicular to 84 points and pushed back from 14.
- **54 dimensions.** Neighbours at 78.2° (cosine 9/44), non-neighbours at 92.6° (cosine −1/22).
- **45 dimensions.** 99 equiangular lines at 81.8°.

**Star complements** [L; record S011-790, S024-39; listed among earlier dead ends]. There is a set of 45
points whose induced subgraph lacks eigenvalue 3 and determines the whole graph through exact quadratic
equations. Likewise a set of 55 points for −4.

---

## 5. Arithmetic: codes, lattices, labellings

| Fact | Status |
|---|---|
| **Mod 7.** The row space of S over GF(7) is self-orthogonal of dimension g, spanned by 99 codewords of weight 98 | [D] |
| g is even and 34 ≤ g ≤ 42 | [P] CODE99 §3, §10 |
| The map's window is g ∈ {36, 38, 40, 42} (r = g + 1 ∈ {37, 39, 41, 43}) | [U] |
| The code determines the graph, and its automorphisms are the graph's | [P] |
| The code is not an ideal of any group algebra and is not duadic | [P] CODE99 §5 |
| The MacWilliams LP for its weights is feasible for every allowed g | [C] |
| **Eigenlattices.** disc L₋₄ ≅ Z/9 ⊕ (Z/7)^g and disc L₃ ≅ Z/11 ⊕ (Z/7)^g. The code is the intersection of their reductions mod 7. The quadratic space is elliptic | [P] CODE99 §3 |
| **Forced short vectors.** min L₃ ≤ 36 and min L₋₄ ≤ 44 (Minkowski). 21 first-order types, none excluded | [U] S050-50 |
| **Mod 3.** rank₃ N ≥ 88, so at most 11 independent good labellings (functions mod 3 summing to 0 on every triangle). The record had rank ≥ 77 | [P] ternary note, checked here |
| A nonzero good labelling vanishing on a point and its neighbours has weight 54, 60 or 66, and such labellings form a space of dimension at most 3 | [P] ternary note, checked here |
| **Mod 2, mod 5.** rank N ≥ 72, and the line codes contain their duals | [U] S046-104 |
| Ranks of polynomials in A modulo 2, 3 and 11 are fixed by the parameters. Modulo 7 the rank is the free g + 1 | [U] |

---

## 6. Symmetry and topology

| Fact | Status |
|---|---|
| No automorphism of order 3 | [P] hand + Lean |
| No automorphism of order 2 | closed by the owner; one transfer recheck pending |
| Order 7 | [P] unrefereed |
| Order 11 | [L] Wilbrink 1984 |
| Any non-trivial automorphism moves at least 81 points | [L] Wilbrink |
| **Working conclusion: no symmetry at all.** The full \|Aut\| statement is a listed debt | — |
| Covering structure: simply connected, or a cyclic cover of prime order at most 17 | [U] |
| If symmetry were present, the code's automorphisms would be the graph's | [P] |

---

## 7. The bounded free part: twist, prisms, grids, ranks

These are the numbers that can differ between two hypothetical Conway graphs, with everything known about
their ranges.

### 7.1 Twist and prisms

- **The twist.** Take the 4,158 "transport slots": a square together with a pair of opposite sides. A slot
  is **twisted** when the two tips are not adjacent. The total twist is n₃ = 4,158 − 3P (TWIST99).
- **A Conway graph must twist** [P TWIST99 Theorem 1].
  - n₃ ≥ 909, which is 21.9%, from order-8 second moments [C].
  - **n₃ ≥ 1,600, which is 5/13 or about 38%, from order-9 positivity** [C exact]. This is the same fact
    as **P ≤ 852** (exact bound 11088/13).
- So **0 ≤ P ≤ 852** and **1,600 ≤ n₃ ≤ 4,158**. No lower bound on P is known; P = 0 passes every
  relaxation (S016-188).
- Induced hexagons = 213,444 − 3P, so between 210,888 and 213,444.
- Every 6-point shape containing a 6-cycle is a fixed affine function of P (Section 3).

### 7.2 Grids

- **Count:** 0 ≤ G ≤ **114** [C grid note, replayed; the record had 126].
  - 3P + 4G ≤ 2,772 [C].
  - P − 3G ≤ 693, so P ≥ 694 would force a grid [P, uses N9].
- **Per point:** at most 17 grids (20 configurations survive at 17) [P]. The average is at most
  9G/99 ≤ 10.4 of the 21 rectangles.
- **Per line:** d(L) ∈ {0, 1, 2, 3, 4, 6}. **Lines in six grids are pairwise disjoint**, so there are at
  most 33 of them [C grid note]. Moreover 252G ≤ 27,324 + 48U [P].
- **If a grid exists**, it is a perfect code: each of the other 90 points touches it exactly once, giving 9
  classes of 10. What remains is the equation H² + H = 12I + 2J − K on the 90 outside points (OWNER_NOTES).
- **Excluded grid structures:** closed grid layers (Lean); pure regimes of a weave of 11 grids.

### 7.3 Lines: c(L)

- Some line has c(L) ≤ 3 [S]: "c ≥ 4 for every line" fails at the weighted root, 79/79, with no portable
  certificate.
- c(L) ≥ d(L), and c(L) = 6 exactly when d(L) = 6.

### 7.4 Code dimension

- g ∈ {34, 36, 38, 40, 42} [P], or {36, 38, 40, 42} by the map [U].
- For g = 36, the condition around each triangle was turned into a finite enumeration of about 1.5·10¹¹
  configurations (`scripts/g36`). Square-discriminant configurations die for free. Every sampled generic
  configuration dies. A tail of symmetric configurations of rank ≤ 19 is undecided. The owner ruled this
  route out (cost).

### 7.5 Mod-3 labellings

1 ≤ dim K ≤ 11. The constants always qualify.

### 7.6 Cocliques

α ≤ 22. If α = 22 (a Hoffman coclique), every outside point has exactly 4 neighbours in it. The record
studied the Hoffman-coclique case (2,141 classes, paused).

---

## 8. What is open: the wiring

The forced facts fix every local rule and every count above. They do not fix **which 693 of the 4,851
pairs are edges.** The open information lives at these choice points:

| Where | What is free | Size of the choice |
|---|---|---|
| Each of the 231 triangles | its 36-neighbour graph B (the three matchings), then how its 60 far points attach | about 1.5·10¹¹ shapes for B; then a further search per shape |
| Each of the 693 edges | the transport's loop pattern among the 6 + 6 other lines (2-loops = prisms) | free beyond Σ(2-loops) = 3P |
| Each of the 99 points | which of its 21 rectangles close (up to 17); what each open rectangle looks like inside; the loop lengths of F_x (only the total of 84 is fixed) | free |
| Distributions | grids per point and per line, c(L) per line, prisms per edge and per point | only sums and caps known |
| Patterns of 7–10 points | thousands of counts, tied by linear equations | the order-9 census has 33,892 types; order 10 adds 42,430; the feasible region is large |
| The code | which g-dimensional self-orthogonal subspace of GF(7)⁹⁹ | only g's window and weight constraints known |
| The lattices | which short vectors exist and how the glue sits | Minkowski forces short vectors; their configuration is open |
| Existence | — | open |

**Measured sizes of what's open** (from the record's finite covers):

| Cover | Size |
|---|---|
| High-prism branch | 163,448 frames × about 10¹² completions each; none refuted |
| Low-prism branch | 1,382,947 records × a median tree of 10^15.6 |
| Triangle balls plus columns (Route Omega) | ≥ 1.7·10¹⁰ CPU-hours |
| Four stars plus 8 labels (R8) | 5·10⁷ to 10¹² core-hours |
| Rank 37 (= g 36) | 5–6.5·10⁴ core-hours (October); about 2.1·10⁴ in December, plus an undecided tail |

**Why it stays open.**
- The forced facts are local rules and statistics.
- Two whole families of global tests have explicit fake solutions that pass them:
  - a fractional witness passes every linear and positive-semidefinite (PSD) test (S082-164);
  - a lattice model passes every genus test (S017-173).
- Every shape that can be ruled out (Section 7, forbidden pieces) is avoidable. Every unavoidable shape
  (some line with c ≤ 3, the code dimension) splits into too many cases.

**Forbidden pieces** (the graph must avoid them; all are avoidable):
- K₄, diamonds, K₂,₃ [D];
- the cube H(3,3) and the twisted cube [P Lean];
- 9 points with 17 edges (N9) [P];
- kk5 and kk6 [P/DRAT];
- a regular spread, a two-graph descendant, a one-class Godsil–McKay switching [P];
- two touching six-grid lines [C];
- weight-48 good labellings vanishing near a point [P];
- a construction from perfect ternary codes, since 99 is not a power of 3 [D].

---

## 9. The family: the 9-vertex and 243-vertex siblings

Every λ = 1, μ = 2 strongly regular graph has n = 1 + 2N² and k = 2N, where N is the number of lines per
point. The members are N = 2 (9 points, exists), N = 7 (99, open), N = 11 (243, exists), N = 56 (6,273,
open) and N = 497 (494,019, open).

| | 9 points | **99 points** | 243 points |
|---|---|---|---|
| lines per point N | 2 | **7** | 11 |
| eigenvalues | 4, 1⁴, (−2)⁴ | **14, 3⁵⁴, (−4)⁴⁴** | 22, 4¹³², (−5)¹¹⁰ |
| triangles / squares | 6 / 9 | **231 / 2,079** | 891 / 13,365 |
| prisms (maximum possible = 2·squares/3) | 6 = max | **≤ 852 of 1,386** | 8,910 = max |
| twist n₃ | 0 | **1,600 to 4,158** | 0 |
| grids | 1 | **≤ 114** | 1,485 |
| rectangles closed at a point | 1 of 1 | **≤ 17 of 21 (≤ 10.4 on average)** | 55 of 55 |
| far loops at a point | one 4-loop | **84 edges in loops; closed rectangles = 4-loops; the rest open** | 55 four-loops |
| good mod-3 labellings (dim K) | 4 | **1 to 11** | 12 |
| built on F₃ coordinates | yes, F₃² | **impossible** | yes, F₃⁵ (ternary Golay syndromes) |
| symmetry | order 72 | **none (as recorded)** | 3⁵ : (2 × M₁₁) |

The siblings are **flat crystals**. Every rectangle closes into a grid, every twisted slot closes into a
prism, and the structure is generated by mod-3 coordinates. A Conway graph shares their local rules, but
can't be flat. At least 38% of its slots twist, and roughly half of its rectangles stay open. With 7 lines
per point instead of 2 or 11, it sits in a regime where no coordinate recipe exists.

---

## 10. The portrait

From any point, a Conway graph looks like this:
- the point is the hub of a **seven-bladed windmill**;
- its **84 far points** are labelled by pairs of blade tips from different blades, so nothing is more than
  two steps away;
- every pair of its 14 edges spans exactly one face, either a triangle or one of the 84 squares at the
  point;
- the far points form **21 rectangles**, threaded by loops, and carry 140 triangles of their own, five
  through each far point.

The picture is identical from all 99 points, down to the number of cycles of every length up to 11.

In space it is **99 points on a sphere in 44 dimensions**, perfectly balanced. Each point stands at
106.6° from its 14 neighbours and at 88.0° from the other 84. Equivalently, it is 99 lines through the
origin of 45-dimensional space, every pair at 81.8°.

Its arithmetic fingerprint is a **self-orthogonal code over GF(7)** of dimension 34 to 42, which pins
down every edge. It is of a new kind: not a group code, not duadic. The graph carries almost no mod-3
structure: at most 11 good labellings, against 12 for its 243-point sibling.

It must **twist**. Where its siblings close every rectangle into a 3×3 grid and every square-with-ears into
a prism, a Conway graph leaves at least 38% of its squares twisted and about half of its rectangles open.
Its far loops wander between rectangles instead of closing into squares. It has **no symmetry**: the
regularity of a dodecahedron with none of a dodecahedron's symmetry.

What is not known is the **wiring**. That means:
- how each triangle's 36 neighbours are matched (about 10¹¹ shapes each);
- how the twisting is arranged;
- which rectangles close;
- which code it is.

Every local rule and every count is consistent, and so is every relaxation. Nobody has found the graph, and
nobody has proved there isn't one.

---

## 11. The frontier: where every method stops

The full route inventory, with ids, is in `ONE_GOAL_PROMPT.md` §4. In one line each:

- **Relaxations** (counting, LP, SDP, theta, genus): dead as a class, because explicit witnesses pass them.
- **Finite covers** (frames, records, line configurations, ranks): finite but at least 10⁴ to 10¹⁰
  CPU-hours, with undecided symmetric tails.
- **Sufficient local laws** (ODD-PURE, NG7, ...): no proof route; the supporting data were withdrawn.
- **Algebraic constructions** (Paley ansätze, simplices, descent, twisted groups): either they collapse to
  symmetric objects, or they need the answer (the code) as input. The closest one had the right local
  rules but 147 points (G₁₄₇).
- **Symmetry** (Conjecture S): would finish it, but it is unproved.
- **The two December notes:**
  - Six-grid lines are disjoint (G ≤ 114). This extends to lines in many grids, never to grid-free graphs.
  - rank₃ N ≥ 88. This caps ternary structure, which nothing forces to be large.
