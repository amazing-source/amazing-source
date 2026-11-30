# What governs asymmetry in strongly regular graphs

The synthesis of these findings, with the new results T13 to T17, is in [THEORY.md](THEORY.md).

Working notes, 29 November 2026. Part I (sections 0 to 6) is computed from Spence's catalogues
(43,718 strongly regular graphs, 34,661 of them asymmetric) with the scripts in this folder.
Part II (sections 7 to 11) delimits the four-vertex law after a counterexample to its first
wording, and adds Latin squares of order 7 and 8 and Steiner triple systems of order 19
(333,111 graphs in all). Statements are sorted by status: **proved** (short proofs below),
**observed** (true for every graph checked, with counts) and **open**.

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
| (57,24,11,9) Steiner triple graphs of order 19 | 48 | 48, 60, 64 | impossible |
| (64,21,8,6) Latin square graphs of order 8 | 48 | 48, 60, 64 | impossible |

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
A(G) = D with no exception. So far 27,935 asymmetric graphs are done: all of the families on 25,
26, 29, 35, 36, 40, 45, 50 and 64 vertices; see `results/census_summary.md`. Only the 37-vertex
family is still running.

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

**O3. Asymmetry is always visible in pair-rooted 4-vertex counts.** Colour each pair (u,v) by
adjacency and by the number of edges inside N(u) ∩ N(v), then run colour refinement on the
vertices. In all 34,661 asymmetric graphs of the catalogue this separates every vertex from every
other. It fails to recover the orbit partition for 98 graphs, all of them symmetric (an earlier
version of these notes said 103; that was a miscount). Put the other way round: in the catalogue, a
strongly regular graph in which this refinement cannot tell two vertices apart always has a
non-trivial automorphism.

The statement is about *pairs*. Read as a statement about *vertices* (rooted 4-vertex counts at
each vertex tell the vertices apart) it is false, already for the asymmetric graph on 26 vertices
and for every asymmetric anti-Pasch Steiner triple system of order 19. Part II separates the two
readings, proves the pair-rooted one in the family of the counterexample, and extends the test to
310,852 asymmetric graphs.

**O4. The 4-vertex condition forces symmetry, in the catalogue.** Every graph in the catalogue for
which both pair-rooted 4-vertex counts are constant has a non-trivial group (smallest: 24). This is
a theorem for Steiner triple and Latin square graphs (section 8). In general it is open; the
smallest group known among such graphs elsewhere has order 4 (section 11).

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
vertices 98 symmetric graphs have inequivalent vertices that 4-vertex refinement cannot separate
(the smallest group among them has order 2). None of them is asymmetric, and the same refinement
on pair-rooted 5-vertex counts recovers the orbits of all 98 (section 9).

**Asymmetric graphs whose vertices have identical rooted 4-vertex counts.** The asymmetric graph on
26 vertices has no K4, and the 2,536 asymmetric anti-Pasch Steiner triple systems of order 19 have
exactly 232 K4s on every vertex of their block graphs. Section 8 explains both.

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
constant pair-rooted 4-vertex counts (O4; proved for least eigenvalue −3, section 8, and forced by
the parameters when λ ≤ 1 or a Krein condition is tight, T12). (d) Rank deficiency: low rank over GF(p) (O5). (e) Absence of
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

---

# Part II. The four-vertex law, delimited

Added 29 November 2026 after a counterexample to O3 as it was first worded ("asymmetry is always
visible in 4-vertex counts"): *the block graphs of the asymmetric anti-Pasch Steiner triple
systems of order 19 are strongly regular (57,24,11,9), and all 57 vertices have identical rooted
4-vertex counts.* The counterexample is correct; it is reproduced below on 2,536 such systems.
This part works out exactly what it breaks, what it leaves standing, and what that says about the
conditions under which asymmetry can exist. New data: all Latin squares of order 7 and 8, random
and anti-Pasch Steiner triple systems of order 19, and switched symplectic graphs on 63 vertices.

## 7. Two statements that were being confused

For a vertex x and t ≥ 3 let **V_t(x)** be the vector of *vertex-rooted* counts: for every t-vertex
graph with one marked vertex, the number of t-sets containing x that induce it with x marked. For
x ≠ y let **P_t(x,y)** be the vector of *pair-rooted* counts, with x and y marked. The t-vertex
condition of Hestenes and Higman says that P_t(x,y) depends only on whether x ~ y. It holds for
t = 3 exactly in strongly regular graphs and for t = n exactly in rank 3 graphs.

Two integers carry everything at level 4:

    ε(x,y) = number of edges inside N(x) ∩ N(y),        κ(x) = number of K4 containing x.

**T7. Level-4 reduction.** In a strongly regular graph

1. every entry of P_4(x,y) is an affine function of ε(x,y), with coefficients that depend only on
   the parameters and on whether x ~ y;
2. every entry of V_4(x) is an affine function of κ(x);
3. Σ_{y~x} ε(x,y) = 3κ(x) and Σ_{y≁x} ε(x,y) = k·C(λ,2) − 3κ(x);
4. in the complement, ε̄(x,y) = c − ε(x,y) with c depending only on the parameters and on x ~ y.

*Proof.* Split the vertices other than x, y into four zones by adjacency to x and to y (11, 10, 01,
00); their sizes are fixed. A 4-set {x,y,z,w} is determined up to isomorphism by the zones of z, w
and by whether z ~ w, so P_4(x,y) is determined by the ten numbers e(Z,Z′) of edges between zones.
e(11,11) = ε. A vertex z of zone 11 has λ common neighbours with x; they are y (if x ~ y), its
neighbours in zone 11 and its neighbours in zone 10; so e(11,10) = |11|(λ − [x~y]) − 2ε. The same
count for z in zone 10 gives 2e(10,10) = |10|λ − e(11,10), and counting the μ common neighbours of
z ∈ 10 and y gives e(10,01) = |10|(μ − [x~y]) − e(11,10). The remaining numbers follow from the
degrees: e(11,00), e(10,00), e(01,00), and finally e(00,00) = const + ε. This proves 1, and 4
because ε̄ counts the non-edges inside zone 00. For 3: Σ_{y~x} ε(x,y) counts each triangle of the
local graph Γ(x) three times; and Σ_{y≁x} ε(x,y) = Σ over edges zw of Γ(x) of (λ − 1 − t(zw)),
where t(zw) is the number of triangles of Γ(x) on zw. For 2: Γ(x) is λ-regular on k vertices, so its
numbers of 3-sets with 0, 1, 2, 3 edges are affine in κ(x); the mixed counts follow from 3 and from
the same zone argument with one root. ∎

Both statements were checked by machine: on every graph tested, the number of distinct vectors P_4
equals the number of distinct values of ε, and the number of distinct vectors V_4 equals the number
of distinct values of κ (`scripts/pairlevel.c`, `scripts/rooted.c`, `scripts/levels.c`).

**The defect.** Let δ(x,y) = ε(x,y) − (mean of ε over pairs of the same kind, adjacent or not).
The 4-vertex condition is δ = 0. By T7.3,

    Σ_{y~x} δ(x,y) = 3(κ(x) − κ̄) = − Σ_{y≁x} δ(x,y),      so every row of δ sums to zero.

So there are two different "four-vertex laws":

* **(V) vertex-rooted:** the vectors V_4(x) tell the vertices apart, or at least are not all
  equal. V_4 sees only the *row sums of δ over neighbours*.
* **(P) pair-rooted:** δ ≠ 0, and in the strong form (P+): colouring the pairs by ε and refining
  the vertex colours separates all vertices. This is what O3 measured (`wl4` in `laws.py`).

The counterexample is a matrix δ ≠ 0 whose rows sum to zero over neighbours. It refutes (V). It
does not touch (P).

## 8. Why (V) fails and (P) cannot, in the family of the counterexample

**T8. Steiner triple graphs.** Let G be the block graph of a Steiner triple system of order v,
r = (v−1)/2 blocks on a point. For blocks B, B′ let P(B,B′) ∈ {0,1,2} be the number of Pasch
configurations containing both, P(B) the number containing B, and for disjoint B, B′ let Q(B,B′) be
the number of pairs of blocks meeting both B and B′ that meet each other in a point outside B ∪ B′.
Then

    ε(B,B′) = C(r−2,2) + 8 + P(B,B′)        if B, B′ meet,
    ε(B,B′) = 18 + Q(B,B′)                  if B, B′ are disjoint,
    κ(B)    = (r−1)(C(r−2,2) + 8) + P(B),
    mean of Q = 9(2 − P̄) / (2(r − 3)),      P̄ = mean of P(B,B′) over meeting pairs.

*Proof.* If B = {p,a₁,a₂} and B′ = {p,b₁,b₂}, the common neighbours are the r − 2 other blocks on
p (a clique) and the four blocks C_ij through a_i, b_j. Each C_ij meets exactly one of the other
blocks on p; C_ij and C_i′j′ meet when i = i′ or j = j′ (4 pairs), and C₁₁, C₂₂ (or C₁₂, C₂₁) meet
exactly when they close a Pasch configuration with B, B′. If B, B′ are disjoint, the common
neighbours are the nine blocks C_ab, a ∈ B, b ∈ B′; two of them meet on B or B′ in 18 cases, and
otherwise only in a common third point. κ follows from T7.3, and the mean of Q from T7.3 with
k = 3(r−1), λ = r+2, n−k−1 = 2(r−1)(r−3)/3. ∎

Consequences.

* **(V) fails exactly on Pasch-regular systems.** V_4 is constant if and only if every block lies
  in the same number of Pasch configurations. Every anti-Pasch system qualifies, symmetric or not.
  That is the whole mechanism of the counterexample: in a Steiner graph the only K4s not forced by
  the parameters are the Pasch configurations, and an anti-Pasch system has none.
* **(P) cannot fail.** In an anti-Pasch system the edge values are constant, but the non-edge
  values have mean 18 + 9/(r−3). For v = 19 that is 19½: not an integer, so ε takes at least two
  values on non-edges of every anti-Pasch STS(19). In general (Higman 1971; Kaski, Khatirinejad
  and Östergård 2012) the block graph of a Steiner triple system satisfies the 4-vertex condition
  only for the projective spaces PG(m,2) and for AG(2,3), which are rank 3.

**T9. Latin square graphs.** Let G be the graph of a Latin square L of order N (cells adjacent in
the same row, column or symbol). For cells x, y on a common line let I(x,y) ∈ {0,1} say whether
they lie in an intercalate (2×2 subsquare), and I(x) be the number of intercalates through x. For
x = (r₁,c₁,s₁), y = (r₂,c₂,s₂) in general position let J(x,y) ∈ {0,1,2,3} count the coincidences
L(r₁,c₂) = L(r₂,c₁); (s₂ in row r₁ and s₁ in row r₂ in the same column); (s₂ in column c₁ and s₁ in
column c₂ in the same row). Then

    ε(x,y) = C(N−2,2) + I(x,y) on a line,     ε(x,y) = 6 + J(x,y) otherwise,
    κ(x) = 3·C(N−1,3) + I(x),                 mean of J = 3(1 − Ī)/(N − 2).

So (V) fails exactly when every cell lies in the same number of intercalates, and:

**T10. The 4-vertex condition in the two geometric families.** If the graph of a Latin square of
order N ≥ 6 satisfies the 4-vertex condition, the square is isotopic to the Cayley table of an
elementary abelian 2-group.

*Proof.* I is constant. If I ≡ 0, J is constant and equal to 3/(N−2), which is not an integer for
N ≥ 6. If I ≡ 1, any two rows differ by a fixed-point-free involution of the symbols. Normalise one
row to the identity: every row is then an involution σ_r, and σ_rσ_r′ is an involution, so the σ_r
commute. They generate an elementary abelian 2-group that is transitive, hence regular, hence
equal to {σ_r}: L is its Cayley table. ∎

*Credit (added 30 November).* The case I ≡ 1 is Bailey's Lemma 6 (J. Austral. Math. Soc. A 33
(1982)), proved by Heinrich and Wallis (1981). FOUR_VERTEX.md extends T10 to nets of every degree
and to Steiner systems of every block size.

By Neumaier's theorem (1979) all strongly regular graphs with least eigenvalue −3, apart from
finitely many parameter sets, are Latin square graphs or Steiner triple graphs. So:

> **Theorem (pair-rooted four-vertex law, least eigenvalue −3).** Apart from finitely many
> parameter sets, a strongly regular graph with least eigenvalue −3 that satisfies the 4-vertex
> condition is complete multipartite, the block graph of PG(m,2) or the Latin square graph of
> Z₂^m, and has a vertex-transitive group. In particular every asymmetric one has δ ≠ 0. By T7.4
> the same holds for the complements (second eigenvalue 2).

This is the correctly delimited theorem: the *pair-rooted* law is provable in the very family that
supplies the counterexample to the *vertex-rooted* one.

## 9. What the instruments show

`scripts/levels.c` computes κ, ε and four refinements for every graph; `scripts/rooted.c` the
vectors V_5, V_6; `scripts/pairlevel.c` the vectors P_5, P_6 with refinement.

### Asymmetric graphs

| source | asymmetric graphs | (V) fails: K4 count per vertex constant | edge values of ε constant | non-edge values constant | (P+): all vertices separated at level 4 | from edge values only | from non-edge values only | from κ and the graph |
|---|---|---|---|---|---|---|---|---|
| Spence catalogue, 12 parameter sets, 25 to 64 vertices | 34,661 | 1 | 1 | 0 | 34,661 | 34,659 | 34,661 | 34,595 |
| Latin squares of order 7, (49,18,7,6) | 44 | 0 | 0 | 0 | 44 | 44 | 44 | 44 |
| Latin squares of order 8, (64,21,8,6), all 283,657 main classes | 270,611 | 0 | 0 | 0 | 270,611 | 270,555 | 270,611 | 270,555 |
| random Steiner triple systems of order 19, (57,24,11,9) | 3,000 | 0 | 0 | 0 | 3,000 | 3,000 | 3,000 | 3,000 |
| anti-Pasch Steiner triple systems of order 19 | 2,536 | 2,536 | 2,536 | 0 | 2,536 | 0 | 2,536 | 0 |
| total | 310,852 | 2,537 | 2,537 | 0 | 310,852 | 308,258 | 310,852 | 308,194 |

The anti-Pasch systems were generated here (`scripts/sts_anneal.c`: hill climbing, then simulated
annealing on the number of Pasch configurations with cycle switches). 62,000 systems fall into
2,582 isomorphism classes; 2,591 exist (Colbourn et al. 2010), so the collection is 99.7% complete.
2,536 classes are asymmetric and 46 have groups of order 2, 3, 6, 9 or 171.

* **(V) fails 2,537 times.** Once inside the catalogue: the asymmetric graph on 26 vertices has
  *no K4 at all*, so its vertices have identical rooted 4-vertex counts. It is the smallest
  instance of the phenomenon, and the census had it all along. And 2,536 times among the
  anti-Pasch systems: κ = 232 for every block of every one of them, as T8 predicts. No asymmetric
  Latin square of order 7 or 8 has the same number of intercalates through every cell.
* **(P+) never fails**, on 310,852 asymmetric graphs from five unrelated sources. For the
  anti-Pasch graphs the refinement runs on the non-edge values alone and finishes in three rounds.
* One-sided versions (last three columns). Refinement from the non-edge values alone separates
  every asymmetric graph in the table. Refinement from the edge values alone fails for 2 catalogue
  graphs, 56 Latin squares and all anti-Pasch systems; refinement of the graph started from κ fails
  for 66 catalogue graphs, 56 Latin squares and all anti-Pasch systems. (By T7.4 "edge" and
  "non-edge" change places under complementation; the table uses the member with k < n/2 of each
  complementary pair, except for (35,18,9,9).)
* V_4 alone never separates the vertices of any asymmetric graph (too few values).

### Vertex-rooted counts recover only slowly

| source | asymmetric | V_5 separates all vertices | V_6 | still not separated at level 6 |
|---|---|---|---|---|
| Spence catalogue | 34,661 | 32,644 | 34,187 | 474 |
| anti-Pasch STS(19) | 2,536 | 0 (38 to 56 classes of 57; never constant) | 240 of 240 tested | 0 of 240 tested |

In 474 asymmetric catalogue graphs two vertices still have identical rooted counts on all 6-vertex
subgraphs. Vertex-rooted counting of small subgraphs is a weak instrument, and the counterexample
is a counterexample to the weak instrument. For the graphs where (V) fails the information is not
lost, only delayed by a level or two: the asymmetric 26-vertex graph has 1, 14 and 26 classes at
levels 4, 5 and 6, and the anti-Pasch graphs have 1 class at level 4, 38 to 56 at level 5 and 57 at
level 6. Level 5 cannot be switched off at this order: the only Steiner triple system of order 19
without Pasch and mitre configurations is cyclic (Colbourn et al. 2010).

### Symmetric graphs, and the next level

| source | symmetric graphs | orbit partition recovered at level 4 | at level 5 |
|---|---|---|---|
| Spence catalogue | 9,042 | 8,944 | 9,042 |
| Latin squares of order 7 | 103 | 103 | 103 |
| Latin squares of order 8 | 13,046 | 13,034 | 13,046 |
| anti-Pasch STS(19) | 46 | 46 | 46 |
| 4-vertex-condition graphs on 63 vertices (below) | 22 | 1 | 22 |

**O7. Two levels suffice, everywhere examined.** For every one of 333,111 strongly regular graphs,
pair-rooted counts with refinement give exactly the orbit partition at level 5, and for every
asymmetric one already at level 4. The 131 graphs that need level 5 (98 in the catalogue, 12 Latin
squares, 21 on 63 vertices) are all symmetric.

**The graphs that are blind at level 4.** The catalogue has 14 graphs with δ = 0 (all symmetric,
smallest group 24), order 8 has one (Z₂³) and order 7 none, as T10 says. To test the next level on
graphs that are not rank 3, `scripts/fourvc_walk.py` starts from the symplectic graph Sp(6,2),
(63,30,13,15), and applies every Godsil–McKay switching on a 4-set and every line swap of Brouwer,
Ihringer and Kantor, keeping only graphs with δ = 0. The search closes after 22 graphs (ε = 30 on
edges and 45 on non-edges throughout), with groups of order 32 to 4,608 and up to 15 orbits. Level
4 sees nothing in them; level 5 recovers the orbit partition of all 22. Brouwer, Ihringer and
Kantor report 280 such graphs on 63 vertices from a wider switching search, with groups down to
order 4, none trivial.

### How large is the defect

Σ δ² over all pairs is 0 exactly for the 4-vertex-condition graphs. In every family the asymmetric
graphs stay away from 0 (the smallest values are 76 to 1,416 depending on the family), and the
graphs below the smallest asymmetric value are few: 14 of 1,614 symmetric graphs in (35,18,9,9)
and 10 of 6,914 in (36,15,6,6). But the size of the defect does not order the graphs by symmetry
(rank correlations with log |Aut| between −0.45 and +0.52 across families). Asymmetry needs a
defect; a larger defect does not mean less symmetry. `results/defect/`.

### The near-symmetry census in the new families

The census of section 2 (O1) asks whether any permutation other than the identity mismatches fewer
pairs than a vertex swap. T3′ says a set swap cannot in (57,24,11,9) or (64,21,8,6). In a Steiner
triple graph there is a second natural trade, the Pasch switch (replace the four triples of a Pasch
configuration by the other four on the same six points). It changes 8(r − 3) pairs, exactly as
many as swapping two triples that meet, so it is no cheaper either; and the anti-Pasch systems have
none.

State on 30 November 2026: one asymmetric Latin square graph of order 8 (main class 200,001 of
McKay's list) and a random sample of 400 asymmetric anti-Pasch block graphs have
been searched completely (every permutation within 46 mismatches). None has a near-symmetry below
the vertex swap, so A(G) = D = 24 for each of them. (`results/census_57-24-11-9.csv`). So far the equality A(G) = D holds in two families that
have nothing to do with switching or two-graphs.

## 10. Necessary conditions for asymmetry

**T11. The spectral window.** An asymmetric strongly regular graph has r ≥ 2 and s ≤ −3, and
therefore

    n ≥ ( √(−rs) + √((r+1)(−s−1)) )² + 1 ≥ 25.

*Proof.* If s = −2, Seidel's classification gives triangular, lattice, Chang, Shrikhande, Petersen,
Clebsch, Schläfli or cocktail-party graphs, all with non-trivial groups; if r ≤ 1 apply this to the
complement; conference graphs with irrational eigenvalues and r < 2 have n ≤ 17 and are unique.
Now put R = −rs and Q = (r+1)(−s−1), l = n − k − 1. From μ = k + rs and k(k−λ−1) = lμ one gets
(k − R)(l − Q) = RQ, so k + l ≥ R + Q + 2√(RQ). With r ≥ 2 and s ≤ −3, R ≥ 6 and Q ≥ 6. ∎

Equality at n = 25 needs R = Q = 6 and k = l = 12, the parameters (25,12,5,6). The next feasible
solution of (k−6)(l−6) = 36 is (26,10,3,4). Asymmetric graphs exist for both. *Asymmetry appears at
the first two orders at which the eigenvalues allow it.* The window is not sufficient:
(50,7,0,1), (56,10,0,2) and (77,16,0,4) lie inside it and their graphs are unique.

**T12. Where level 4 is forced to be blind.** Every strongly regular graph with λ ≤ 1 has δ = 0
(the common neighbourhood of an edge has at most one vertex, and two common neighbours of a
non-edge cannot be adjacent). So does every graph whose parameters make a Krein condition tight
(both subconstituents are then strongly regular: Cameron, Goethals and Seidel 1978), and every
collinearity graph of a generalized quadrangle. An asymmetric graph of one of these kinds would be
invisible at level 4 in both readings. I know of none, and the literature I checked reports none.
(Correction, 30 November: "the known graphs with λ ≤ 1 are all vertex-transitive" is no longer
safe. A 2026 preprint reports new (243,22,1,2) graphs, and Brouwer's table now lists that parameter
set as "not unique". According to the preprint their groups have orders 4320, 3888 and 864, the
first with vertex orbits of sizes 3, 60 and 180, and none is asymmetric. FOUR_VERTEX.md §2 shows
that the whole blind class is the class of partial quadrangles.) The open
cases are famous ones. The Moore
graph of valency 57, if it exists, has at most 375 automorphisms and is not vertex-transitive
(Higman; Mačaj and Širáň 2010), and an automorphism of prime order of a (99,14,1,2) graph can only
have order 2 or 3 (Behbahani and Lam 2011).

**What every asymmetric strongly regular graph has**, sorted by status.

* *Proved, for all of them:* eigenvalues inside the window of T11, hence n ≥ 25; and failure of
  the t-vertex condition for some t ≤ n (otherwise the graph is rank 3).
* *Proved for least eigenvalue −3 or second eigenvalue 2, up to finitely many parameter sets:*
  δ ≠ 0, failure already at t = 4 (section 8).
* *Observed without exception* (310,852 asymmetric graphs; switching, descendants of
  two-graphs, Latin squares, Steiner systems): δ ≠ 0, and the refinement of ε separates all
  vertices. In words: there are pairs of vertices of the same kind whose common neighbourhoods
  carry different numbers of edges, and these numbers are distributed with no repetition at all.
* *Not necessary:* a symmetric parent, a symmetric neighbour under switching, unequal K4 counts at
  the vertices (the 26-vertex graph, the anti-Pasch systems), a varying p-rank (the conference
  graphs on 29 and 37 vertices have no prime for which the rank varies).

**What the mechanisms have in common.** Switching, descent from a two-graph, Latin squares and
Steiner systems produce asymmetric graphs in different ways, but in every case the freedom they
use is the same: the number of edges in a common neighbourhood is not fixed by the parameters.
In a generic graph that freedom is the number of K4s on an edge. In a Steiner or Latin square
graph it is the Pasch configurations or intercalates; when those are absent it moves to the
non-edges (pairs of transversals of two disjoint blocks), where arithmetic (T8, T9) forbids it to
vanish. Asymmetry was found wherever the parameters leave this freedom and never where they
remove it (T12).

## 11. What remains open

1. **Is there an asymmetric strongly regular graph with the 4-vertex condition?** None is in the
   complete classifications (all parameter sets up to 36 vertices, and (40,12,2,4), (45,12,3,3),
   (64,18,2,6)); the smallest group among the known non-rank-3 examples has order 4. A positive
   answer would refute (P) in general; the candidates in T12 would be examples.
2. Is (P+) true for every asymmetric strongly regular graph with δ ≠ 0? Is O7 true in general, or
   does the level needed to recover the orbits grow?
3. For which v is there an asymmetric Steiner triple system in which every block lies in the same
   positive number of Pasch configurations, or an asymmetric Latin square without intercalates?
   Order 8 has three intercalate-free main classes, with groups of order 2, 3 and 4; order 7 has
   two, with groups of order 12 and 1,764.
4. The unique 5-sparse Steiner triple system of order 19 is cyclic. For larger orders, are there
   asymmetric 5-sparse systems, and at which level do their vertex-rooted counts first differ?

### Reproduce (Part II)

    gcc -O2 -march=native -o scripts/levels scripts/levels.c        # kappa, eps, refinements
    gcc -O2 -march=native -o scripts/rooted scripts/rooted.c        # V_4, V_5, V_6
    gcc -O2 -march=native -o scripts/pairlevel scripts/pairlevel.c  # P_4, P_5, P_6 with refinement
    gcc -O2 -march=native -o scripts/defect scripts/defect.c
    gcc -O2 -march=native -o scripts/sts_anneal scripts/sts_anneal.c -lm
    gcc -O2 -o scripts/latin2g6 scripts/latin2g6.c

    scripts/levels < g6/26-10-3-4.g6                                # graph 10: kap_vals = 1, cl_full = 26
    scripts/sts_anneal 19 2000 1 0 > raw.txt                        # 2000 anti-Pasch STS(19)
    python3 scripts/sts_canon.py raw.txt                            # isomorphism classes, block graphs
    scripts/levels < classes.g6                                     # kappa = 232 everywhere
    scripts/latin2g6 < latin_mc8.txt | scripts/levels               # all Latin squares of order 8
    python3 scripts/fourvc_walk.py 4000 both                        # 4-vertex-condition graphs on 63 vertices
    python3 scripts/levels_tables.py                                # the tables above

Sources for Part II: Hestenes and Higman, *Rank 3 groups and strongly regular graphs* (1971);
Higman, *Partial geometries, generalized quadrangles and strongly regular graphs* (1971); Kaski,
Khatirinejad and Östergård, *Steiner triple systems satisfying the 4-vertex condition*, Des. Codes
Cryptogr. 62 (2012); Brouwer, Ihringer and Kantor, *Strongly regular graphs satisfying the 4-vertex
condition*, arXiv 2107.00076; Neumaier, *Strongly regular graphs with smallest eigenvalue −m*
(1979); Cameron, Goethals and Seidel, *Strongly regular graphs having strongly regular
subconstituents* (1978); Colbourn, Forbes, Grannell, Griggs, Kaski, Östergård, Pike and Pottonen,
*Properties of the Steiner triple systems of order 19*, Electron. J. Combin. 17 (2010) R98 (2,591
anti-Pasch systems, exactly one 5-sparse); McKay's Latin square data,
users.cecs.anu.edu.au/~bdm/data/latin.html.
