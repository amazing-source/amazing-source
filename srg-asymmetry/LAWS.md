# What governs asymmetry in strongly regular graphs

Working notes, 29 November 2026. Everything here is computed from Spence's catalogues
(43,718 strongly regular graphs, 34,661 of them asymmetric) with the scripts in this folder.
Statements are sorted by status: **proved** (short proofs below), **observed** (true for every
graph checked, with counts) and **open**.

Nothing is assumed about parents, about broken symmetry, or about the size of the asymmetry
being fixed by the parameters. Those three ideas are tested in sections 3 and 4.

## 0. Vocabulary

G is strongly regular with parameters (n, k, λ, μ), adjacency matrix A, eigenvalues k > r > s.
Write t = λ − μ = r + s, so (r − s)² = t² + 4(k − μ).

* **Mismatch.** For a bijection π from G to a graph H with the same parameters, F(π) is the set
  of vertex pairs {i,j} with A_G(i,j) ≠ A_H(πi,πj), and mism(π) = |F(π)|.
* **Trade.** Relabel H by π so that both graphs live on one vertex set, G' = π⁻¹(H), and put
  Δ = A' − A. Entries of Δ are 0, +1 (pair added) or −1 (pair removed). A trade is any such Δ ≠ 0:
  a rewiring of G that keeps it strongly regular with the same parameters. |F| is its size, T its
  set of touched vertices, and ρ(v) the number of neighbours v gains (= the number it loses).
* **Near-symmetry.** A trade from G to a copy of itself (π not an automorphism).
* **Vertex swap.** The trade of a transposition (u v). It changes 2|Δ_uv| pairs, where Δ_uv is the
  set of vertices adjacent to exactly one of u, v; |Δ_uv| is 2(k−λ−1) if u ~ v and 2(k−μ) if not.
  D denotes the smaller of the two numbers, so a vertex swap changes at least 2D pairs.
* A(G) is the Erdős–Rényi degree of asymmetry (fewest edge changes that create an automorphism);
  B(G) = min over π ∉ Aut(G) of mism(π) is Spencer's asymmetry. Always A(G) ≤ D and B(G) ≤ 2D.

## 1. Proved

**T1. Exactness.** In any regular graph, δ(v) = #{w : A(v,w) ≠ A(πv,πw)} is even and Σ δ(v) = 2·mism(π).
So π maps neighbourhoods exactly at no fewer than n − mism(π) vertices, and every mismatched pair
lies inside the remaining set.

*Proof.* δ(v) = |N(v) Δ π⁻¹N(πv)| = 2k − 2|N(v) ∩ π⁻¹N(πv)|. Each mismatched pair is counted at
both ends. ∎

**T2. Trade algebra.** Let Δ = A' − A be a trade between strongly regular graphs with the same
parameters. Then

    A Δ = Δ (t·I − A'),        A' Δ = Δ (t·I − A).

Consequently:

1. Δ maps the r-eigenspace of A' into the s-eigenspace of A, and the s-eigenspace into the
   r-eigenspace. A trade *exchanges the two eigenvalue types*.
2. The column space of Δ is invariant under A and consists of vectors supported on T. If Δ has
   rank 2q, then T carries q independent r-eigenvectors and q independent s-eigenvectors of A.
3. Δ = (r − s)(E_r' − E_r), a multiple of a difference of two projections. Its non-zero
   eigenvalues are ±(r − s)·sin θ_i for the principal angles θ_i between the old and the new
   r-eigenspace, and

       |F| = (r − s)² · Σ sin² θ_i .

4. |T| ≥ max(2r + 2, −2s).

*Proof.* Both matrices satisfy X² = (k−μ)I + tX + μJ. Subtracting, A'² − A² = tΔ, and
A'² − A² = A'Δ + ΔA. Transposing gives the other identity. If A'x = θx with θ ∈ {r,s} then
A(Δx) = (t − θ)Δx, and t − r = s, t − s = r; Δ·1 = 0 because both graphs are k-regular. This is 1
and the invariance in 2. Since E_0 = J/n is common and E_s = I − E_0 − E_r, Δ = (r−s)(E_r' − E_r);
a difference of two projections of equal rank has eigenvalues ±sin θ_i, which gives 3 and the
count in 2 (tr Δ² = 2|F|). For 4: an eigenvector x for θ ≠ k, scaled so its largest entry is
x_v = 1, has Σ_{w~v} x_w = θ and Σ_{w≁v} x_w = −1 − θ, so its support has at least
1 + |θ| + |θ + 1| vertices. ∎

**T3. Rank 2 trades are set swaps, and their size is quantised.** If Δ has rank 2 there are
disjoint vertex sets X = X⁺ ⊔ X⁻ and Y = Y⁺ ⊔ Y⁻ with |X⁺| = |X⁻| = p/2, |Y⁺| = |Y⁻| = q/2 such that

* F is the set of all pairs between X and Y;
* every vertex outside X ∪ Y has equally many neighbours in X⁺ and in X⁻ (and in Y⁺ and Y⁻);
* each vertex of Y⁻ is adjacent to all of X⁺ and none of X⁻, each vertex of Y⁺ the reverse;
* every x ∈ X has (neighbours on its own side of X) − (neighbours on the other side) = α, every
  y ∈ Y has the same quantity equal to γ, and α + γ = λ − μ;
* the trade exchanges the roles of X⁺ and X⁻, and

      |F| = p·q = (r − s)² − (2α − λ + μ)².

A vertex swap is the case p = 2 (α = 0 for non-adjacent, α = −1 for adjacent vertices). In the
literature this operation is Wang–Qiu–Hu switching.

*Proof.* A symmetric rank 2 matrix with eigenvalues ±σ is u wᵀ + w uᵀ with u ⟂ w. Zero diagonal
forces disjoint supports X, Y; entries ±1 force |u| and |w| constant on their supports, so
Δ = a bᵀ + b aᵀ with a ∈ {±1}^X, b ∈ {±1}^Y, and Δ·1 = 0 gives Σa = Σb = 0. Then Δ² = q·aaᵀ + p·bbᵀ,
and substituting into AΔ + ΔA + Δ² = tΔ forces A a = αa − (p/2)b and A b = −(q/2)a + γb with
α + γ = t. Reading these coordinate by coordinate gives the three bullet points. By T2 the
restriction of A to span{a,b} has eigenvalues r and s, so αγ − pq/4 = rs = μ − k, hence
pq = 4(k − μ) + 4α(t − α) = (r−s)² − (2α − t)². ∎

**T3′. Where a set swap can be cheaper than a vertex swap.** α must lie in [−p/2, p/2 − 1] and γ
in [−q/2, q/2 − 1], and p, q are even. Enumerating the solutions of pq = (r−s)² − (2α−t)²:

| parameters | vertex swap | possible set-swap sizes | cheaper than a vertex swap |
|---|---|---|---|
| (25,12,5,6) | 24 | 16, 24 | 16 (p = q = 4) |
| (26,10,3,4) | 24 | 16, 24 | 16 (p = q = 4) |
| (29,14,6,7) | 28 | 28 | impossible |
| (35,18,9,9) | 32 | 32, 36 | impossible |
| (36,14,4,6) | 32 | 32, 36 | impossible |
| (36,15,6,6) | 32 | 32, 36 | impossible |
| (37,18,8,9) | 36 | 36 | impossible |
| (40,12,2,4) | 32 | 32, 36 | impossible |
| (45,12,3,3) | 32 | 32, 36 | impossible |
| (50,21,8,9) | 48 | 40, 48 | 40 (p = 4, q = 10) |
| (64,18,2,6) | 48 | 48, 60, 64 | impossible |

For (29,14,6,7) and (37,18,8,9) the vertex swap is the *only* set swap that exists at all.
For conference graphs in general a cheaper set swap needs (n − (2j+1)²)/4 = u·v with u, v ≥ j+1 for
some j ≥ 1: possible for n = 25, 41, 45, 49, 61, impossible for n = 29, 37, 53.

**T4. A single exchange forces a large trade.** If some vertex i has ρ(i) = 1, losing a and
gaining b, then every vertex adjacent to exactly one of a, b is touched. So |T| ≥ D + 2.

*Proof.* For an untouched j, the number of common neighbours of i and j changes by [b~j] − [a~j],
and it must not change. ∎

**T5. Small supports (Spencer 1976).** A permutation moving m points, 2 ≤ m ≤ D, has
mism ≥ m(D + 2 − m) ≥ 2D.

**T6. Parents.** If G is the descendant of a two-graph Ω at a point x then Aut(G) is the stabiliser
of x. So a two-graph with more automorphisms than points has no asymmetric descendant, and an
asymmetric descendant exists exactly when Aut(Ω) has a regular orbit on points.

## 2. Observed across the families

**O1. Nothing beats the vertex swap.** For every asymmetric graph checked, every permutation
other than the identity mismatches at least 2D pairs, with one exception (26 vertices), and
A(G) = D with no exception. So far 4,982 asymmetric graphs are done: all of the families on 25,
26, 29, 35, 40, 45 and 50 vertices and (36,14,4,6), and the first 2,682 of (36,15,6,6); see
`results/census_summary.md`. The rest of (36,15,6,6) and the 37-vertex family are still running.

The same holds for most symmetric graphs, with "automorphism" in place of "identity": for all
graphs on 25 and 26 vertices, for 39 of the 41 on 29 vertices, and for the 147 symmetric graphs
with |Aut| ≤ 64 in (36,14,4,6), every permutation is an automorphism or mismatches at least 2D
pairs. The gap between exact symmetry and everything else is a property of strong regularity, not
of asymmetric graphs in particular.

**O2. Complete trade spectra of three families** (`scripts/trade_matrix.py`: every pair of graphs,
symmetric ones included, every bijection within n − 3 mismatches).

* (25,12,5,6), 120 pairs: the only trades below 24 pairs are set swaps of 16 pairs (rank 2), 82 of
  them, all between *different* graphs. No graph of this family, symmetric or not, has a
  near-symmetry below 24 pairs. Paley and the two graphs with |Aut| = 72 have no trade at all.
* (26,10,3,4), 55 pairs: again only 16-pair set swaps; 31 between different graphs and 2 that
  return to the same graph. Both of those belong to the asymmetric graph.
* (29,14,6,7), 861 pairs: set swaps are impossible here (T3′), and none occurs. The only trades
  below 28 pairs are of a different kind: four disjoint alternating hexagons (24 pairs, rank 16,
  every touched vertex exchanges one neighbour for another). They join graphs 1–23, 27–30 and
  31–32 and occur as near-symmetries of graphs 28 and 29. All eight graphs have an automorphism of
  order 3 and every one of these trades is invariant under it. The 18 asymmetric graphs take part
  in none: any other strongly regular graph with these parameters, in any labelling, differs from
  an asymmetric one in at least 28 pairs.

So cheap trades exist, but each one has a visible reason: an arithmetic coincidence (set swaps,
T3′) or an existing symmetry of order 3 (hexagon trades). And a cheap trade that returns a graph to
its own isomorphism class is rare: one asymmetric graph (26 vertices) and two symmetric ones
(29 vertices) in the three families.

**O3. Asymmetry is always visible in 4-vertex counts.** Colour each pair (u,v) by adjacency and by
the number of edges inside N(u) ∩ N(v), then run colour refinement on the vertices. In all 34,661
asymmetric graphs of the catalogue this separates every vertex from every other. It fails to
recover the orbit partition for 103 graphs, all of them symmetric. Put the other way round: a
strongly regular graph in which 4-vertex counting cannot tell two vertices apart always has a
non-trivial automorphism.

**O4. The 4-vertex condition forces symmetry.** Every graph in the catalogue for which both
4-vertex counts are constant has a non-trivial group (smallest: 24).

**O5. The rank law.** For each prime p dividing (r − s)², the rank over GF(p) of 2A − (λ−μ)I
(for p = 2: A + rI) is not fixed by the parameters. In every family and for every such prime the
most symmetric graph has the smallest rank, no asymmetric graph occurs at the lowest ranks (none
more than 4 below the maximum of its family), and the typical group order falls as the rank rises
(strictly in 12 of the 15 tables; in (36,15,6,6) for p = 2 strictly within even and within odd
ranks). At the top rank almost everything is asymmetric.

**O6. Parents are not needed and leave little trace.** At 36 and 37 vertices most asymmetric graphs
have an asymmetric parent, and three families have no two-graph parent at all. Asymmetric graphs
of both kinds are swap-tight alike. Asymmetric two-graphs occur only at maximal rank.

Tables for O3–O6 are in section 5.

## 3. Exceptions

**The asymmetric graph on 26 vertices** is the only asymmetric graph so far with a near-symmetry
below a vertex swap. T3′ explains why it can exist there (16 = 4·4) and nowhere in most other
families. Concretely, three disjoint set-swap sites, each on 8 vertices, are permuted cyclically
by a permutation π of order 6; applying one swap moves the graph to π⁻¹(G). π itself needs 24 edge
changes to become an automorphism, so A(G) is still D = 12. The same graph is the only asymmetric
graph in the catalogue with a constant 4-vertex count on edges.

**Graphs 28 and 29 of the 29-vertex family** (|Aut| = 3) have near-symmetries below a vertex swap
even though set swaps are impossible there. Each has three involutions π with mism(π) = 24 < 28;
the mismatched pairs form four alternating hexagons; π inverts the automorphism g of order 3, so g
and π generate a copy of S3. Deleting 12 edges turns the graph into one with automorphism group
S3, which is cheaper than a vertex swap (14). For these two graphs that changes nothing, because
they are symmetric already. But it shows that the equality A(G) = D for asymmetric graphs is not
forced by the parameters alone: an asymmetric graph with such an involution would have A(G) < D.
None has been found.

**Hexagon trades** in general show that not every cheap trade is a set swap.

**Symmetric graphs that fool 4-vertex counting.** In the families on 35, 36, 40, 45, 50 and 64
vertices 103 symmetric graphs have inequivalent vertices that 4-vertex refinement cannot separate
(the smallest group among them has order 2). None of them is asymmetric.

## 4. What this says

**What makes asymmetry possible.** Strongly regular graphs with the same parameters are linked by
trades. Where trades exist, a graph can be rewired locally without leaving its parameter set, and
the rewired graph has no reason to keep any symmetry. On 25 and 26 vertices every asymmetric graph
is one 16-pair set swap away from a symmetric one, and the set swaps cross between descendants of
different two-graphs. On 29 vertices the opposite holds: the asymmetric graphs are isolated, at
least a vertex swap away from every other graph of the family. So neither a symmetric parent (T6)
nor a nearby symmetric graph is needed. What is needed is only that the parameter set has many
solutions.

**What governs it.** A graph can be made symmetric cheaply only through a cheap trade that returns
to the same graph. T1 confines any such trade to a small vertex set on which the permutation is
not exact; T2 forces that set to carry eigenvectors of both eigenvalues; T3 and T3′ say that the
simplest trades come in quantised sizes that, for most parameter sets, cannot be smaller than a
vertex swap. Where smaller trades exist they have a reason (an arithmetic coincidence at 25 and 26
vertices, a symmetry of order 3 at 29), and with one exception they lead to other graphs or occur
in graphs that are symmetric already. That is why the size of the asymmetry comes out equal to D:
it is the price of the one trade that always exists and always returns, the vertex swap. It is an
observed regularity with a partial proof, not a theorem; the exceptions in section 3 show both
ways it could fail.

**What prevents it.** (a) Arithmetic: asymmetric graphs need r ≥ 2 and s ≤ −3 (Seidel's
classification of smallest eigenvalue −2), which first happens at 25 vertices. (b) Too much
symmetry upstream: a parent with more automorphisms than points (T6). (c) Regularity one level up:
constant 4-vertex counts (O4). (d) Rank deficiency: low rank over GF(p) (O5). (e) Absence of
trades: Paley(25) and the most symmetric graph on 26 vertices admit no trade below a vertex swap.

## 5. Tables

One row per graph is in `results/laws_FAMILY.csv`; set swaps on 4 + q vertices are in
`results/pairswaps_FAMILY.csv`; the complete trade spectra are in `results/trades_FAMILY.csv`.
The tables below are printed by `scripts/laws_tables.py`.

### 4-vertex counts and symmetry

| family | graphs | asymmetric | asymmetric graphs with all vertices separated | orbit partition recovered | graphs with the 4-vertex condition (their \|Aut\|) |
|---|---|---|---|---|---|
| (16,6,2,2) | 2 | 0 | 0 | 2 | 1,152 |
| (25,12,5,6) | 15 | 2 | 2 | 15 | 600 |
| (26,10,3,4) | 10 | 1 | 1 | 10 | none |
| (28,12,6,4) | 4 | 0 | 0 | 4 | 40,320 |
| (29,14,6,7) | 41 | 18 | 18 | 41 | 406 |
| (35,18,9,9) | 3,854 | 2,240 | 2,240 | 3,848 | 40,320 |
| (36,14,4,6) | 180 | 28 | 28 | 148 | 24, 32, 64, 12,096 |
| (36,15,6,6) | 32,548 | 25,634 | 25,634 | 32,506 | 51,840 |
| (37,18,8,9) | 6,760 | 6,726 | 6,726 | 6,760 | 666 |
| (40,12,2,4) | 28 | 1 | 1 | 23 | 51,840, 51,840 |
| (45,12,3,3) | 78 | 8 | 8 | 76 | 51,840 |
| (50,21,8,9) | 18 | 2 | 2 | 17 | none |
| (64,18,2,6) | 167 | 1 | 1 | 157 | 138,240 |

All 34,661 of 34,661 asymmetric graphs are separated.

### The rank law

Each cell: rank: graphs / asymmetric graphs / geometric mean of |Aut|.

| family | p | from lowest to highest rank |
|---|---|---|
| (25,12,5,6) | 5 | **9**: 1 / 0 / 600; **11**: 4 / 0 / 20.8; **12**: 10 / 2 / 2.4 |
| (26,10,3,4) | 5 | **10**: 1 / 0 / 120; **12**: 2 / 0 / 4.9; **13**: 7 / 1 / 4.0 |
| (28,12,6,4) | 2 | **6**: 1 / 0 / 40,320; **8**: 3 / 0 / 237 |
| (35,18,9,9) | 2 | **7**: 1 / 0 / 40,320; **9**: 3 / 0 / 168; **11**: 44 / 0 / 14.3; **13**: 574 / 103 / 3.0; **15**: 3,232 / 2,137 / 1.4 |
| (35,18,9,9) | 3 | **11**: 1 / 0 / 12.0; **13**: 3,853 / 2,240 / 1.7 |
| (36,14,4,6) | 2 | **8**: 1 / 0 / 12,096; **10**: 2 / 0 / 55.4; **12**: 20 / 0 / 9.5; **14**: 157 / 28 / 3.7 |
| (36,14,4,6) | 3 | **12**: 2 / 0 / 83.1; **13**: 2 / 0 / 13.9; **14**: 176 / 28 / 4.2 |
| (36,15,6,6) | 2 | **7**: 1 / 0 / 51,840; **8**: 2 / 0 / 644; **9**: 3 / 0 / 211; **10**: 12 / 0 / 11.0; **11**: 43 / 0 / 14.9; **12**: 363 / 100 / 2.8; **13**: 595 / 102 / 3.3; **14**: 5,737 / 3,843 / 1.4; **15**: 3,481 / 2,036 / 1.5; **16**: 22,311 / 19,553 / 1.1 |
| (36,15,6,6) | 3 | **12**: 2 / 0 / 249; **13**: 12 / 1 / 5.1; **14**: 29 / 0 / 16.8; **15**: 32,505 / 25,633 / 1.2 |
| (40,12,2,4) | 2 | **10**: 1 / 0 / 51,840; **12**: 2 / 0 / 272; **14**: 8 / 0 / 26.7; **16**: 17 / 1 / 21.4 |
| (40,12,2,4) | 3 | **11**: 1 / 0 / 51,840; **13**: 3 / 0 / 272; **15**: 24 / 1 / 20.7 |
| (45,12,3,3) | 2 | **15**: 8 / 0 / 94.0; **19**: 40 / 1 / 6.3; **21**: 30 / 7 / 3.4 |
| (45,12,3,3) | 3 | **15**: 2 / 0 / 7,728; **17**: 9 / 0 / 34.0; **18**: 9 / 0 / 12.1; **19**: 26 / 1 / 4.8; **20**: 32 / 7 / 2.9 |
| (50,21,8,9) | 7 | **19**: 1 / 0 / 504; **21**: 2 / 0 / 36.4; **23**: 5 / 0 / 5.8; **25**: 10 / 2 / 3.8 |
| (64,18,2,6) | 2 | **14**: 1 / 0 / 138,240; **16**: 10 / 0 / 650; **18**: 156 / 1 / 13.2 |

### Reproduce

    python3 scripts/laws.py 25-12-5-6 26-10-3-4 29-14-6-7        # invariants and set swaps
    LAWS_NOSWAP=1 python3 scripts/laws.py 36-15-6-6              # large family, invariants only
    gcc -O3 -march=native -fopenmp -o scripts/trade scripts/trade.c
    python3 scripts/trade_matrix.py 29-14-6-7 26                 # complete trade spectrum
    CENSUS_SYM=64 CENSUS_BIN=census2 python3 scripts/census_run.py 36-14-4-6   # symmetric graphs

## 6. Open

1. Prove O1. The missing piece is trades of rank ≥ 4: why does none of them return an asymmetric
   graph to itself below 2D pairs?
2. Is every trade below a vertex swap either a set swap or a union of alternating cycles?
3. Explain the rank law. Trades of rank 2q change the p-rank by at most 2q, so the p-rank behaves
   like a height on the trade graph with the geometric graph at the bottom. Is that the reason?
4. On 25 vertices the 16-pair trades never join two graphs on the same side of a bipartition that
   complementation exchanges. Which invariant is responsible?
5. Does any asymmetric strongly regular graph have a near-symmetry of order 2 below a vertex swap?
   That would give A(G) < D. Two symmetric graphs on 29 vertices have one.
6. Is every trade below a vertex swap either a set swap or invariant under a non-trivial
   automorphism? True in the three complete families.
