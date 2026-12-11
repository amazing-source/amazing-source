# Everything a Conway 99-graph is forced to have

This is a catalogue of every fact that holds in **every** srg(99,14,1,2): forced structures, forced numbers,
forced arithmetic, and forced existence statements. It also lists the forced absences and the forced limits
on optional structures, then states what is still free. Sources are this branch (`CODE99.md`), the map
(`amazing-source/conway99-map`, ids S###-###), and the two notes of 11 December 2026 (the grid note and the
ternary note).

"Exhaustive" here means every forced fact that has been derived so far, plus the elementary consequences
at distance 1 and 2, written out. Anything that follows from the definition is forced, so the list can
always grow. Its boundary is Section 12: what is not forced.

**Status key**
- **[D]** Follows directly from the definition. Elementary, and checked here; the numbers were computed two ways by `scripts/forced/forced_counts.py`.
- **[P]** Proved by hand in the record, `CODE99.md` or the notes, and checked line by line where marked.
- **[C]** Computer-assisted with a replay that passed here.
- **[S]** Solver verdict without a portable certificate.
- **[L]** Literature, not re-read.
- **[U]** In the record but not audited.

---

## 1. Equivalent forms (each one is the whole problem)

| Form | Status |
|---|---|
| A symmetric 0/1 matrix with zero diagonal, A·1 = 14·1, A² + A − 12I = 2J | [D] |
| A partial quadrangle PQ(2,6,2): 99 points; 231 lines of 3 points; 7 lines per point; a point off a line is collinear with at most one of its points; two non-collinear points have exactly 2 common neighbours | [D] |
| A Seidel matrix S = J − I − 2A with S² = 49(I + J) | [D] |
| 99 equal-length vectors in R⁴⁴ (the −4 eigenspace) with only two inner products between distinct vectors; likewise in R⁵⁴ (the 3 eigenspace) | [D] |
| 99 isotropic points of an elliptic orthogonal space over GF(7), with pairwise products ±1 and vanishing frame operator | [P] CODE99 §4 |
| A distance-regular graph with intersection array {14, 12; 1, 2} | [D] |
| Its complement is srg(99, 84, 71, 72) | [D] |

## 2. Forced global numbers

**Basic counts**

| Quantity | Value | Status |
|---|---|---|
| Vertices, degree | 99, 14 | [D] |
| Edges | 693 | [D] |
| Triangles (lines) | 231, every edge in exactly one, 7 through each vertex | [D] |
| Non-adjacent pairs | 4,158, each with exactly 2 common neighbours, which are non-adjacent | [D] |
| Induced squares (4-cycles) | 2,079: every non-adjacent pair is the diagonal of exactly one. Every 4-cycle is induced | [D] |
| Diameter | 2 | [D] |
| Clique number ω | 3 (no 4 mutually adjacent vertices) | [D] |
| Independence number α | at most 22 (Hoffman) | [D] |
| Chromatic number χ | at least 5 | [D] |

**Spectra**

| Object | Spectrum | Status |
|---|---|---|
| A | 14 (×1), 3 (×54), −4 (×44) | [D] |
| Projector onto the −4 eigenspace | (27I − 9A + J)/63 | [D] |
| Projector onto the 3 eigenspace | (44I + 11A − 2J)/77 | [D] |
| Seidel matrix S | 70 (×1), −7 (×54), 7 (×44) | [D] |
| Vertex–line incidence N (99 × 231) | NNᵀ = A + 7I, with eigenvalues 21 (×1), 10 (×54), 3 (×44) | [D] |
| Meet graph of the 231 lines (adjacent when they share a point) | 18-regular, with eigenvalues 18 (×1), 7 (×54), 0 (×44), −3 (×132) | [D] |

**Every 4-vertex pattern has a fixed count** [D]. Each value below was computed by a direct structural
formula, and the table also satisfies all six independent counting identities (edges, 2-paths, matchings,
triangles, 3-stars, 3-paths).

| Induced pattern | Count |
|---|---|
| 4 isolated vertices | 1,469,160 |
| one edge + 2 isolated | 1,517,670 |
| two disjoint edges | 126,819 |
| 2-path + isolated | 507,276 |
| triangle + isolated | 13,860 |
| 3-path | 91,476 |
| claw K₁,₃ | 27,720 |
| square C₄ | 2,079 |
| paw (triangle + pendant) | 8,316 |
| diamond | 0 |
| K₄ | 0 |
| **total** | C(99,4) = 3,764,376 |

**Forced 5-vertex counts** [D]. The cycle formula was checked by brute force on both real siblings:
36 five-cycles on 9 vertices and 438,372 on 243 vertices, exactly as predicted (`scripts/forced/`).

| Pattern | Count |
|---|---|
| 5-cycles (as subgraphs) | **41,580** |
| of which induced pentagons | **33,264** |
| of which houses (a triangle on a square) | **8,316** |
| of which 5-cycles with 2 or more chords | 0 |
| bowties (two triangles sharing one vertex) | 2,079 |
| induced K₁,₄ | 55,440 |
| cricket (a vertex with 4 neighbours, exactly 2 of them adjacent) | 41,580 |

**Walks** [D]. A^L is a combination of I, A and J, so the number of walks of length L between two vertices
depends only on whether they are equal, adjacent or not. For length 3 the counts are 14 (closed), 39
(between neighbours) and 26 (between non-neighbours); in general tr A^L = 14^L + 54·3^L + 44·(−4)^L.

**6-cycles and 7-cycles** [D]. There are exactly **429,660** 6-cycles and **4,340,952** 7-cycles. These
were computed by the trace decomposition tr A^L = Σ_H (copies of H) × (closed L-walks covering H). The same
computation gives 60 / 72 on the 9-vertex graph and 7,466,580 / 127,127,880 on the 243-vertex graph,
matching brute force exactly (`scripts/forced/traces.py`, `cyc.cpp`).

**Cycles of every length up to 11 are forced; the prism count P first enters at length 12** [D].

| Length | Number of cycles |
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
| 12 | **707,366,607,948 + 157·P** |

*How these were computed* (`scripts/forced/engine.py`, `engineP.py`):
- Each count is the number of injective maps of the cycle divided by 2L. That number is a Möbius sum of homomorphism counts.
- Homomorphism counts are computed exactly inside the algebra span{I, A, J}: series steps are matrix products, parallel steps are entrywise products.
- When that gets stuck, the engine uses three local laws: no 4 mutually adjacent vertices; the two tips of a "diamond" pattern must map to the same vertex (the triangle rule); and no two vertices share 3 neighbours. Prisms are carried as the unknown P, with inj(prism) = 12P.

*Checks:*
- On the 9-vertex graph the engine reproduces brute force at every length, including 0 cycles of length 10, 11 and 12.
- On the 243-vertex graph it reproduces brute force for lengths 3 to 7. The length-8 brute-force check is still running.
- hom(prism) = 12P + 72 on the 9-vertex graph and 12P + 10,692 on the 243-vertex graph. Both equal brute force (144 and 117,612) at their actual P.

**How the 6-cycles split: everything is fixed by one free number, the prism count P** [D]. Each type was
derived by hand. In the 243-vertex graph every chord-count bucket matches brute force.

| 6-vertex type containing a 6-cycle | Count |
|---|---|
| induced hexagon | 213,444 − 3P |
| hexagon + one short chord (a triangle on an induced pentagon) | 158,004 + 6P |
| hexagon + one long chord (two squares sharing a side: a "domino") | 37,422 + 3P |
| two short chords at one vertex (a bowtie closed by a path) | 8,316 |
| two opposite short chords (a square with ears on opposite sides, ear tips not adjacent) | 4,158 − 3P |
| one short + one long chord | 8,316 − 6P |
| prism (3 chords, 3 hexagons each) | P |

So **induced hexagons + 3 × prisms = 213,444** exactly. With P ≤ 852 there are between 210,888 and
213,444 induced hexagons. Every row stays non-negative for all P ≤ 852, so nothing new is cut. All 6-cycle
patterns move together with P alone.

Larger patterns are not all fixed: prisms (6 vertices) and grids (9 vertices) vary (Section 10). The
counts of all patterns up to 10 vertices are tied together by exact linear equations (the census)
[P, S034-96, R37].

**Interlacing** [D]. Every induced subgraph on m vertices has eigenvalue 3 at least m − 45 times and
eigenvalue −4 at least m − 55 times. So any 46 vertices already carry the eigenvalue 3. The 60 far
vertices of any triangle carry 3 at least 15 times and −4 at least 5 times.

**Star complements** [L, Cvetković–Rowlinson–Simić; already in the record: S011-790, S024-39, S029-37,
and listed among the earlier dead ends in `state/DEAD_ENDS.md` F3]. There is a set of 45 vertices whose induced subgraph H
does not have eigenvalue 3, and H determines the whole graph. Each of the other 54 vertices is fixed by
its 0/1 adjacency vector b into H, and these vectors satisfy:
- bᵀ(3I − A_H)⁻¹b = 3 for each vertex;
- b_uᵀ(3I − A_H)⁻¹b_v = −1 if u and v are adjacent, and 0 if not.

The same holds for eigenvalue −4 with a set of 55 vertices.

## 3. At every vertex x

| Fact | Status |
|---|---|
| Its 14 neighbours form 7 disjoint edges, i.e. 7 triangles fanning out from x | [D] |
| 84 vertices at distance 2 (the "far set"). Each is joined to exactly 2 neighbours of x, from different fan triangles. Each such pair of neighbours has exactly one far vertex joined to both (84 = C(14,2) − 7) | [D] |
| The far set splits into **21 rectangles** of 4, one for each pair of fan triangles. A rectangle is a square exactly when its two triangles lie in a common grid | [D] |
| The attachment matrix B (84 far × 14 neighbours) satisfies BᵀB = 11I + J − A₁, where A₁ = 7K₂ is the fan | [D] |
| **The far graph** (the 84 far vertices with their edges) is 12-regular. It consists of exactly **140 triangles** (each far vertex lies in 5) plus a **2-regular graph F_x** (84 edges, a union of cycles) drawn by the triangles through the neighbours of x | [D] |
| **Far-graph eigenvalues:** 12 (×1), 3 (×40), 0 (×7), −2 (×6), −4 (×30). Derived here from A₂B + BA₁ + B = 2J and A(0,0,w) = (0,0,A₂w); checked by the first, second and third moments (the third gives exactly 140 triangles) | [D] |
| 84 squares pass through x | [D] |
| The partition {x}, neighbours, far set is equitable, with quotient [[0,14,0],[1,1,12],[0,2,12]] | [D] |
| The same far-graph theorem, applied to the 243-vertex sibling, predicts 20, 4 (×110), 0 (×11), −2 (×10), −5 (×88). That is exactly its computed spectrum | [D], checked |
| Of the 231 triangles: 7 pass through x, 84 touch x in exactly one point, 140 miss x entirely. No triangle touches x in two points | [D] |
| A good labelling mod 3 that vanishes on x and its neighbours has weight 54, 60 or 66 (weight 48 is impossible), and such labellings form a space of dimension at most 3 | [P] ternary note, checked here |

## 4. At every edge uv (in its triangle {u, v, p})

| Fact | Status |
|---|---|
| Exactly one triangle and exactly **12 squares** | [D] |
| **Transport.** The 12 squares on uv match the other 12 neighbours of u one-to-one with the other 12 neighbours of v. This links the 6 other triangles at u and the 6 at v into cycles. The 2-cycles are exactly the prisms that have uv as a rung | [D]; cycle types and ranks in CODE99 §7 [P] |
| 72 vertices are adjacent to neither u nor v, and there are exactly **366 edges** among them | [D] |
| N[u] ∪ N[v] has 27 vertices and exactly 51 edges inside it | [D] |

## 5. At every non-adjacent pair {u, w}

| Fact | Status |
|---|---|
| Exactly 2 common neighbours, non-adjacent, giving exactly one induced square with diagonal uw | [D] |
| 71 vertices are adjacent to neither u nor w | [D] |
| **Closure.** Repeatedly adding every vertex with 2 neighbours already in the set produces either a 3×3 grid or the whole graph | [P] grid note §9; [L] Ibrahim–LaFayette–McCall |

## 5b. At every square Q = a–b–c–d

| Fact | Status |
|---|---|
| Each side lies in exactly one triangle, giving 4 distinct **tips**, one per side. Each tip touches exactly the 2 corners of its side | [D] |
| Tips of neighbouring sides are never adjacent. Tips of opposite sides are adjacent **exactly when Q and those two triangles form a prism**. So Q lies in at most 2 prisms, and in at most 1 grid | [D] |
| **Layers:** 4 tips; 40 vertices touching exactly one corner (10 per corner); 51 vertices touching no corner. No vertex touches two opposite corners | [D], checked on 9 (4/0/1) and 243 (4/72/163) |
| 44 squares share a side with Q, and 244 share exactly one corner | [D] |

## 6. At every triangle T = {t₀, t₁, t₂}

| Fact | Status |
|---|---|
| Its 36 neighbours split into three groups Y₀, Y₁, Y₂ of 12. Each group is 6 disjoint pairs ("slots") | [D] |
| Between any two groups there is a perfect matching | [D] |
| 60 far vertices. Each sees exactly 2 points of each group, from different slots | [D] |
| Each pair of points from different slots of one group has exactly one common far vertex. So the 60 far vertices are in bijection with the 60 cross-slot pairs of each group | [D] |
| For u ∈ Y_a and v ∈ Y_b (a ≠ b), the number of far vertices joined to both is 2 − B_uv − (B²)_uv | [D] grid note §1 |
| The number of grids on T is 0, 1, 2, 3, 4 or 6, never 5 | [P] grid note §2, checked here |
| A point outside T is adjacent to at most one point of T | [D] |
| The partition T, neighbours, far vertices is equitable, with quotient [[2,12,0],[1,3,10],[0,6,8]] (eigenvalues 14, 3, −4) | [D] |
| **Far graph of a triangle.** The 60 far vertices form an 8-regular graph. Its spectrum is determined by the 36-vertex neighbour graph B: it consists of 8; then −1 − θ for each eigenvalue θ ≠ 3 of B on vectors summing to zero on each group; and 3 or −4 for everything else. Checked exactly on the 243-vertex sibling | [D], checked |

## 7. Arithmetic, codes and lattices

| Fact | Status |
|---|---|
| **Mod 7.** The row space C of S over GF(7) is self-orthogonal of dimension g. It is spanned by the 99 rows of S, each of weight 98 | [D] |
| g is even, and 34 ≤ g ≤ 42 | [P] CODE99 §3, §10 |
| In the map's convention r = rank₇(A + 4I) = g + 1, the window is r ∈ {37, 39, 41, 43} (g ∈ {36, 38, 40, 42}) | [U] S041-1..3 |
| The code determines the graph (at most one graph per code), and every coordinate permutation preserving the code is an automorphism | [P] CODE99 §2 |
| The code is not an ideal of any group algebra and is not duadic | [P] CODE99 §5 |
| The MacWilliams identities constrain its weight distribution. The LP is feasible for every allowed g | [C] |
| **Eigenlattices.** disc L₋₄ ≅ Z/9 ⊕ (Z/7)^g and disc L₃ ≅ Z/11 ⊕ (Z/7)^g. C is the intersection of their reductions mod 7. The quadratic space is elliptic | [P] CODE99 §3 |
| **Forced short vectors.** min L₃ ≤ 36 and min L₋₄ ≤ 44 (Minkowski). 21 first-order types; none excluded | [U] S050-50, S046-101 |
| **Mod 3.** rank₃ N ≥ 88, so at most 11 independent good labellings (the record had ≥ 77) | [P] ternary note, checked here |
| **Mod 2 and mod 5.** rank₂ N ≥ 72 and rank₅ N ≥ 72. The line codes contain their duals for p = 2, 3, 5 | [U] S046-104 |
| The ranks of polynomials in A modulo 2, 3 and 11 are fixed by the parameters. Modulo 7 the rank is the free number g + 1 | [U] map C4, F1 |

## 8. Symmetry

| Fact | Status |
|---|---|
| No automorphism of order 3 | [P] hand proof + Lean, S020-80 |
| No automorphism of order 2 | closed by the owner; one transfer recheck pending |
| Order 7 | [P] computer-free case analysis, not refereed (S009-536) |
| Order 11 | [L] Wilbrink 1984 |
| Any non-trivial automorphism moves at least 81 vertices | [L] Wilbrink 1984 |
| **Working conclusion: the automorphism group is trivial.** The full statement about \|Aut\| is a listed debt (MAP §3.6) | — |

## 9. Unavoidable existence statements (something must be there)

| Fact | Status |
|---|---|
| At least **2,106** of the 4,158 non-adjacent pairs close to the whole graph | [C] via G ≤ 114 |
| Some triangle has c ≤ 3 ("c ≥ 4 for every line" is impossible) | [S] S025-83, S008-44 |
| If P ≥ 694, a grid exists (from P − 3G ≤ 693) | [P] uses lemma N9 |
| Short vectors exist in both eigenlattices (Section 7) | [U] |
| Every vertex, edge, triangle and non-adjacent pair carries the structures of Sections 3–6 | [D] |

## 10. Forced limits on optional structures

| Fact | Status |
|---|---|
| Prisms P ≤ 852 (exact bound 11088/13) | [C] exact certificate |
| 3P + 4G ≤ 2772 | [C] |
| P − 3G ≤ 693 | [P] |
| Grids G ≤ **114** (the record had 126) | [C] grid note, replayed here |
| 252G ≤ 27324 + 48U, where U = number of lines in six grids | [P] grid note §8, checked here |
| Lines in six grids are pairwise disjoint, so U ≤ 33 | [C] grid note, replayed here |
| Grids through a vertex ≤ 17; 20 configurations survive at 17 | [P] |
| A grid, if present, is a perfect code: each of the other 90 vertices touches it exactly once | [D] |

## 11. Forced absences

| Absent | Status |
|---|---|
| 4 mutually adjacent vertices; diamonds (two triangles on one edge) | [D] |
| An induced cube H(3,3); an induced twisted cube | [P] Lean |
| A 9-vertex set with exactly 17 edges (N9) | [P] hand |
| Configurations kk5 and kk6 | [P]/DRAT; kk6 files not archived |
| A regular spread; a two-graph descendant; a one-class Godsil–McKay switching | [P] |
| A good mod-3 labelling of weight 48 vanishing around a vertex | [P] ternary note |
| A construction as a coset graph of a perfect ternary code (99 is not a power of 3) | [D] |

## 12. Not forced: the free parameters

Everything not listed above is open. In particular:

- **Counts of optional shapes:** the number of grids (0 to 114), prisms (0 to 852), and lines in six grids (0 to 33).
- **Per-element distributions:** the number of grids on each line and through each vertex.
- **Hidden structure at each vertex and edge:** which rectangles are squares, the cycle lengths of each F_x, and the cycle type of each transport.
- **The code:** its dimension g within its window, and the code itself.
- **Mod 3:** the number of good labellings, anywhere from 1 (constants only) to 11.
- **Other invariants:** the values c(L) beyond "some line has c ≤ 3", and whether a 22-coclique exists.
- **Existence itself.**

None of these facts, alone or in any combination tried so far, gives a contradiction. Two whole families of
conditions can never give one, because the record has explicit witnesses that satisfy them:
- the linear and PSD conditions, by a fractional witness (S082-164);
- the lattice conditions, by a lattice model (S017-173).
