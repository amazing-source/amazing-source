# Asymmetry in strongly regular graphs

A small computational lab around one question:

> A strongly regular graph (SRG) with a big automorphism group comes with obvious structure
> (orbits, cosets, a geometry). What structure is left when the automorphism group is trivial?

Most of it is computed from Ted Spence's catalogues of strongly regular graphs
(<https://www.maths.gla.ac.uk/~es/srgraphs.php>) with nauty/Traces and short C programs. Later
parts add all Latin squares of order 7 and 8 (B. D. McKay's lists) and Steiner triple systems of
order 19 generated here. Tables are in [`results/summary.md`](results/summary.md).

**[THEORY.md](THEORY.md) is the synthesis**: it argues that the separate findings are one
phenomenon (generic behaviour of the solution set of the SRG equations under the symmetric group),
proves the identities that connect them, and lists what every asymmetric SRG must have.
**[LAWS.md](LAWS.md) holds the findings themselves.** It asks what makes asymmetry possible, what governs
it and what prevents it, without assuming a symmetric parent or a parameter-determined size, and
answers with proved statements about *trades* (rewirings that keep a graph strongly regular),
laws observed on all 43,718 graphs, and the exceptions. Part II of that file takes a reported
counterexample to the "four-vertex law", shows which statement it refutes and which one survives
as a theorem, and states the conditions that every asymmetric strongly regular graph must meet.

## What came out

**1. Asymmetry is the normal case, not the exception.**
The smallest asymmetric SRGs have 25 vertices (two graphs, complements of each other, among the
15 graphs with parameters (25,12,5,6)). In the large families almost everything is asymmetric:
25,634 of the 32,548 graphs with parameters (36,15,6,6), and 6,726 of the 6,760 known (37,18,8,9).

**2. Most asymmetric SRGs are views of a more canonical object, and that object is often symmetric.**
Every graph in the families on 25, 26, 29, 35, 36, 37 and 50 vertices lives inside a *regular
two-graph* (a switching class; equivalently a set of equiangular lines), either as a
*descendant* (delete a point) or as a *section* (a regular member of the class).
The automorphism group of the SRG is the stabiliser of that point or section, so a symmetric
parent can have asymmetric children.

| family | asymmetric SRGs | parent two-graph has symmetry | parent is asymmetric too |
|---|---|---|---|
| (25,12,5,6) | 2 | 2 | 0 |
| (26,10,3,4) | 1 | 1 | 0 |
| (29,14,6,7) | 18 | 18 | 0 |
| (35,18,9,9) | 2,240 | 584 | 1,656 |
| (36,14,4,6) | 28 | 28 | 0 |
| (36,15,6,6) | 25,634 | 11,572 | 14,062 |
| (37,18,8,9) | 6,726 | 152 | 6,574 |

The three smallest asymmetric SRGs (two on 25 vertices, one on 26) all come from the *same*
two-graph on 26 points, whose automorphism group is S3. The pipeline reproduces the known
classification: 4, 6, 227 and 191 two-graphs on 26, 30, 36 and 38 points; 46 of the 227 and 173 of
the 191 have trivial group.

**3. Vertices of an asymmetric SRG can look identical locally.**
All vertices agree on every count involving up to three vertices. In the 25-vertex asymmetric
graphs the 25 vertices see only 15 or 16 different neighbourhood graphs, and some pairs of vertices
have isomorphic neighbourhoods *and* isomorphic non-neighbourhoods although no automorphism
relates them. In larger families the neighbourhood graph usually separates all vertices
(68% of asymmetric (36,15,6,6), 97% of asymmetric (37,18,8,9)).

**4. The smallest asymmetric SRGs are as asymmetric as a graph can be.**
Erdős and Rényi (1963) defined the degree of asymmetry A(G): the least number of edges to delete
or add so that the graph acquires a non-trivial automorphism. They proved

    A(G) <= (n-1)/2  (n odd),      A(G) <= n/2 - 1  (n even),

and wrote (p. 297): *"we do not know whether there exist graphs G_n of even resp. odd order n for
which A[G_n] = n/2 - 1 resp. A[G_n] = (n-1)/2; we can prove that this is impossible if n ≡ 3 mod 4
and we guess that this is impossible for all n."* For odd n, equality forces a conference graph
srg(n,(n-1)/2,(n-5)/4,(n-1)/4).

Computed here, by exhaustive search:

| graph | n | A(G) | bound |
|---|---|---|---|
| asymmetric srg(25,12,5,6), both graphs | 25 | **12** | 12 |
| asymmetric srg(26,10,3,4) | 26 | **12** | 12 |
| asymmetric srg(29,14,6,7), all 18 graphs | 29 | **14** | 14 |

So both bounds are attained. See the next section for how this was checked and how far to trust it.

**Update (30 November 2026): the exact maximum.** Erdős and Rényi's own parity remark lowers their
bound by one when n ≡ 3 (mod 4); call the corrected bound U(n). The largest possible asymmetry
A(n) is now known at every order from 1 to 21, from 23 to 32, and at 37–39, 41–43, 45, 47, 49 and 50
(THEORY.md Parts IV and V):

| n | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A(n) | 1 | 1 | 2 | 2 | 3 | 3 | 4 | 4 | 5 | 6 | 6 | 7 | 8 | 8 | 8 | 9 |
| U(n) | 2 | 2 | 3 | 4 | 4 | 4 | 5 | 6 | 6 | 6 | 7 | 8 | 8 | 8 | 9 | 10 |

| n | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 | 32 | 37 | 38 | 39 | 41 | 42 | 43 | 45 | 47 | 49 | 50 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A(n) = | 10 | 11 | 12 | 12 | 12 | 13 | 14 | 14 | 14 | 14 | 18 | 18 | 18 | 20 | 20 | 20 | 22 | 22 | 24 | 24 |

At 22, 33 and 34 the value is one of two numbers: 9–10, 14–15 and 15–16.

New theorems behind the table:
- **Divisible by 4.** A graph on n ≡ 0 (mod 4) vertices reaches the separation bound only if it is
  a conference graph on n + 1 vertices with one vertex removed. So the maximum is one lower whenever
  n + 1 is not a sum of two squares (20, 32, 56, …), and also at 12 and 16, where the Paley graph
  is the only candidate.
- **Doubling.** For n ≡ 2 (mod 4) the bound can also be reached by doubling a conference graph on
  n/2 vertices, even where no conference matrix of order n exists (n = 34, 58, …).
- **Small orders.** For n ≤ 14 an exhaustive extension method lists every graph at the bound, and
  the values above follow.

For n ≡ 1 (mod 4) the bound needs an asymmetric conference graph. On 41, 45 and 49 vertices
thousands are known (Maksimović–Rukavina, Spence, Mathon), and every one tested attains the bound.
On 53 and 61 vertices only the Paley graph is known. The exact value there is equivalent to an open
existence question about strongly regular graphs.

**5. Asymmetry is visible at pairs of vertices, not at single vertices.**
In a strongly regular graph every count of 4-vertex subgraphs through a *vertex* follows from the
number of K4s on that vertex, and every such count through a *pair* follows from the number of
edges among the pair's common neighbours (LAWS.md, T7). The vertex number can be the same
everywhere in an asymmetric graph. The pair number never is, in anything examined:

| source | asymmetric graphs | identical rooted 4-vertex counts at all vertices | all vertices separated by pair counts |
|---|---|---|---|
| Spence catalogue, 25 to 64 vertices | 34,661 | 1 | 34,661 |
| Latin squares of order 7 | 44 | 0 | 44 |
| Latin squares of order 8, all 283,657 main classes | 270,611 | 0 | 270,611 |
| random Steiner triple systems of order 19 | 3,000 | 0 | 3,000 |
| anti-Pasch Steiner triple systems of order 19 | 2,536 | 2,536 | 2,536 |
| total | 310,852 | 2,537 | 310,852 |

The one catalogue graph in the third column is the asymmetric graph on 26 vertices: it contains no
K4. The anti-Pasch systems are the counterexample that prompted this part: in the block graph of a
Steiner triple system the K4s not forced by the parameters are exactly the Pasch configurations,
so without them every vertex lies in the same number of K4s (232 at order 19). For two disjoint
blocks, though, the number of edges among their common neighbours has mean 19½, so it cannot be
constant. In general the pair counts of a Steiner triple block graph are constant only for
PG(m,2) and AG(2,3) (Higman 1971; Kaski, Khatirinejad and Östergård 2012), and those of a Latin
square graph of order at least 6 only for the group tables of Z₂^m (LAWS.md, T10). By Neumaier's
theorem that covers all strongly regular graphs with least eigenvalue −3 apart from finitely many
parameter sets.

Two further facts from the same computations. Pair counts on 5 vertices recover the full orbit
partition of every one of 333,111 graphs, symmetric ones included. And every asymmetric strongly
regular graph has eigenvalues r ≥ 2 and s ≤ −3, which forces
n ≥ (√(−rs) + √((r+1)(−s−1)))² + 1 ≥ 25; asymmetric graphs exist at the first two orders this
allows, 25 and 26.

**6. Designs cannot be nearly symmetric (THEORY.md V.4).**
Take two different Latin square graphs on the same cells, or two different block graphs of Steiner
triple systems on the same blocks. They differ in at least twice the cost of the cheapest vertex
swap (8(n−2) and 4(v−7) pairs). The intercalate switch, the Pasch switch and the swap itself attain
this. So every asymmetric Latin square graph of order n ≥ 7, and every asymmetric Steiner triple
block graph with v ≥ 19, has A(G) equal to the vertex-swap cost. The same holds for Latin square
graphs from any number of MOLS once the order is large. By Neumaier's theorem this covers all but
finitely many strongly regular graphs with smallest eigenvalue −3.

The 37-vertex census is now complete: all 3,363 asymmetric complementary pairs are swap-tight.

**7. The Arf invariant and the 5-rank are one number (THEORY.md V.3).**
For the 25- and 26-vertex families, the mod-2 quadratic form of the graph has Arf invariant
≡ (5-rank of A + 3I) + 1 (mod 2). The proof goes through the eigenlattice: its determinant is
5^(rank) times a fixed factor, and the 2-adic square class of that determinant is the Arf
invariant.

**8. Does the 4-vertex condition force symmetry? ([FOUR_VERTEX.md](FOUR_VERTEX.md))**
- *No.* A counterexample found in discussion: F(x,y) = h₄¹⁰(x) + h₄¹⁰(y) + x₀(y₀ + y₁) gives an
  asymmetric srg(2²⁰−1, 2¹⁹, 2¹⁸, 2¹⁸) with the condition.
  - Certificate: `scripts/verify_asymmetric_4vc.py`; independent audit:
    `scripts/audit_asymmetric_4vc.py`.
  - It is one of 6216 at that order, and chains of couplings give infinitely many.
  - It needs A² ≡ 0 (mod 2): the coupling keeps the binary code, which is symmetric, and changes
    only a symplectic form on top of it.
  - When A² ≡ A (mod 2), that is k even, λ odd and μ even, the code determines the graph and
    Aut(Γ) = PAut(C). Every rank-two move is then a Siegel transformation of the code.
  - The question stays open there, including partial quadrangles and their complements (which have
    β > 0), such as the 99-graph and the complement of the Moore graph of valency 57.
  - Every primitive graph has a *free prime* dividing r − s, where code and form separate. For
    idempotent graphs these primes are odd.
  - The counterexample is, intrinsically, a two-graph with the condition at every point and a regular
    group. For any descendant, the condition is a three-point function of the two-graph.
  - If the p-ary code determines the graph, Aut(Γ) is the code's permutation group. The 99-graph and
    the Moore graph of valency 57 are determined by their codes at every prime. Thousands of
    asymmetric conference graphs of prime order are too, so rigidity alone does not force symmetry.
    In every rigid family tested, only rank 3 graphs satisfy the condition.
  - [CODE99.md](CODE99.md): the GF(7) code of a putative 99-graph. A self-orthogonal code contains the
    codewords of at most one 99-graph, and its symmetries are graph symmetries. The code is the
    7-glue of the eigenlattices and has even dimension. There is an equivalent partial-ovoid
    problem over GF(7).
    - The code of any 99-graph has dimension at least 26 (Theorem 7.4). The reason: around every
      vertex, the μ = 2 structure forbids exact linear relations among a star's residuals, so each
      star needs 11 dimensions. Twisted ("low-rank") stars cost more, not less.
    - §10: 34 ≤ g ≤ 42.
      - The lower bound comes from exhaustive searches over the two stars on a line, of every transport type,
        plus a filter. A configuration of rank r ≥ m − 1 must make all of its kernel into relations, and then
        some vertex of the μ-skeleton has no admissible pair of neighbours. This gives g ≥ 32 (Theorem 10.2,
        Proposition 10.6, `scripts/code99_two_star_dfs_all.c`, `scripts/code99_pair_forced.py`).
      - g ≥ 34 runs the same search over all 2 977 359 configurations of rank ≤ 18 (Corollary 10.3,
        `results/code99/rung32/`).
      - The configurations the filter leaves, the Hamming configuration among them, fall to *rigidity*
        (Theorem 10.8). When a pair's rank equals the residual dimension, every other residual is fixed by its
        adjacencies, and the norm and product conditions over-determine them. Rigidity alone also excludes all
        2 972 776 configurations of rank 17 and 18. It decided in under a second the m = 20 configurations
        CP-SAT could not.
      - g ≤ 42 comes from Milgram's formula, since at g = 44 the 7-part of the discriminant would be trivial
        (Theorem 10.1).
      - Relations among the residuals of two stars are dual codewords. Their equations and the joint μ-skeleton
        are explicit, checked on srg(243,22,1,2) (Lemmas 10.4, 10.5), and the pair Gram matrix has a closed form
        (Proposition 10.7).
      - g = 34 is a finite computation of order 10³ CPU-hours with these tools. At g ≥ 36 every pair is rigid, but
        there are too many configurations; that needs a uniform argument.
      - Sixteen levers for g ≥ 36 were tested in parallel ("Levers tested", `results/code99/explore2/`). None
        reaches it.
        - No divisibility-against-size argument can work. Every integer built from the spectrum has a size that does
          not see g, and those whose 7-part grows with g would need integral eigenvectors far shorter than μ ≤ 2
          allows.
        - New exact facts: the local eigenlattices have determinants 2²¹·7^(g−14) and 3⁸·5⁶·7^(g−14).
        - An eigenvector of any induced subgraph extends to the whole graph. So a line plus one star must carry an
          extra exact eigenvector, and two lines must carry ten.
        - At g ≥ 38 deciding even one line defeats exhaustive search.
        - Symmetric lines fail exactly like random ones at g = 36.
    - The Golay/BvLS mechanism (flat cover plus perfect code) cannot produce a 99-graph. Its twisted
      generalisation, a uniform group rule, collapses except for one geometry found here: G₁₄₇, a
      Cayley graph of F₇² ⋊ C₃ on a parabola. G₁₄₇ looks exactly like a 99-graph up to radius 2 but closes at
      147 vertices. A 99-graph would need an inhomogeneous twist (§7–§8).
  - [TWIST99.md](TWIST99.md): how twisted a 99-graph must be.
    - Every 3×3 grid in a 99-graph is a perfect dominating set, so no 99-graph is flat (elementary proof;
      it repairs a gap in CODE99.md Proposition 7.1).
    - Linear counting of induced subgraphs up to order 8 cannot bound the twist. A finite-n flag-algebra SDP
      at order 8 can: every srg(99,14,1,2) has at least 909 twisted quadrilaterals (21.9% of the transport
      slots). The bound has an exact certificate with seven density terms and two semidefinite cuts. The
      same computation allows zero twist for the existing 243-vertex graph.
    - Spectral flag algebras: Gram matrices in the −4 eigenspace enter the SDP. In that 44-dimensional space,
      lines through a point are orthogonal and grids sum to zero (only for N ∈ {2, 7}). The 231 line
      vectors form a tight frame, and Delsarte's cubic inequality gives n₃ ≥ 693 in three lines. The spectral
      SDP raises the certified bound to n₃ ≥ 943, checked by an independent exact verifier.
    - Order 9 adds exactly 48 parameters and no linear constraint (exact multimodular rank 5263 of 5311).
      Yet nonnegativity of the order-9 frequencies alone, with no SDP, gives n₃ ≥ 20790/13. So every
      99-graph has at least 1600 twisted quadrilaterals: at least 5/13 of the transport slots twist. This is
      verified rigorously, in exact integer arithmetic, and the same computation allows zero twist for the
      243-vertex graph.
    - Order 10 (42 430 more frequencies, 244 306 identities, solved with a first-order LP method and
      polished to 10⁻¹⁵) changes neither end. The upper end, a 99-graph with no induced prism, survives every
      count of configurations on at most 10 vertices.
    - Prior work: the order-9 bound (as P ≤ 11088/13), the order-9 blocks, the projected Gegenbauer bounds and
      the exact order-10 program were all in the owner's earlier record before these notes (see the note at
      the top of TWIST99.md). Here, order 10 adds only an independent floating-point cross-check.
  - [SYMMETRY99.md](SYMMETRY99.md): where the symmetry of (1,2)-geometries comes from.
    - G₁₄₇ is the q = 7 member of a family T(q), one for every odd prime power q. Every twist gives the
      same graph, and the transport at every edge is multiplication by 4 on the parabola parameter.
    - Rigidity theorem: any third layer attached to the two-layer core of T(q) gives T(q), so a twist
      cannot vary from point to point. The forcing step is Segre's theorem: the local axioms make each
      neighbourhood an arc, the arc is a conic, and the conic's symmetry passes to the whole geometry.
    - A 99-graph cannot use this mechanism: it is not 3-colourable.
    - Every (1,2)-geometry found, including a complete census for two and three lines per point, is
      vertex-transitive and centrally symmetric at every vertex. *Corrected 8 December:* six of the eight
      known srg(243, 22, 1, 2) (the owner's earlier work) are not vertex-transitive (THREE_AND_SEVEN.md).
    - A 99-graph can be neither, and its code characterises automorphisms (π(C) ⊆ C^⊥) without producing
      any.
- *Where it is blind.* On partial quadrangles the condition holds automatically. These include
  generalized quadrangles and all graphs with λ ≤ 1 or μ = 1. So a "yes" would settle open
  rigidity problems: every finite generalized quadrangle would have a non-trivial collineation, a
  99-graph would have a group of order 2 or 3, and a Moore graph of valency 57 would have a
  non-trivial automorphism.
- *Where it sees.* An integrality identity forces the Veblen–Pasch closure:
  - for Steiner systems of any block size, the design is then PG(n,q), outside finitely many
    parameter sets for each block size;
  - for nets of any degree, the net is then covered by subplanes.

  Combined with Neumaier's theorem, an asymmetric example would need both eigenvalues large.
- *In between.* Switching keeps the pointwise stabiliser of the switched set. On 255 vertices, all
  531 graphs with the condition that we reached by iterated switching have groups of order ≥ 32.
- *Beyond closure.* Any strongly regular graph is determined by the local structure at one vertex
  (local graph and μ-sets) together with one subspace of ker N. A local symmetry extends exactly
  when it preserves that subspace (Lemma 9, pure linear algebra from A²). In particular,
  non-neighbours that pair up with equal μ-sets always give an involution. The integrality step
  also works for any graph with long cliques, not only partial geometries.

**9. Partial quadrangles: why the open cases resist**
- [PARTIAL_QUADRANGLES.md](PARTIAL_QUADRANGLES.md): families with fixed (λ, μ), whose integrality constants
  N(λ, μ) leave finitely many members (63 for the 99-graph's family). The "template rule": every known one
  with lines of ≥ 3 points is a generalized quadrangle, comes from one, or is a linear representation.
- [CAMERON_PQ_1975.md](CAMERON_PQ_1975.md): Cameron's founding paper, read in full. Every proof checks.
  His self-dual question is not settled by parameters (smallest candidate srg(7645,156,11,3)).
- [PQ_NONEXISTENCE.md](PQ_NONEXISTENCE.md): the successful nonexistence proofs (Wilbrink–Brouwer,
  Milošević, Bondarenko–Radchenko, Mohammadian–Tayfeh-Rezaie) and Calderbank's classification.
  - Every proof rests on an equality. The cleanest is a *hidden dimension* of zero: one vertex's
    neighbourhood determines the graph, a local symmetry is forced to extend, and arithmetic finishes.
  - Calderbank's case (5) is exactly the family of graphs whose valency equals a multiplicity. Cameron's
    classification problem for linear representations is solved at the level of parameters, with one open
    case, a 430-cap in PG(6,4). The linear (1,2)-graphs are exactly 9 and 243.
  - The 99-graph is the opposite extreme. Its local structure has 645 120 symmetries, and it hides a
    40-dimensional subspace. Since a 99-graph has at most 3 automorphisms, that subspace breaks all but at
    most 3 of them. There is almost no symmetry to force.
  - The most tractable open cases by hidden dimension are srg(196,39,2,9) (9) and srg(505,84,3,16) (16).
  - [SRG196_OBJECT.md](SRG196_OBJECT.md): inventory of what the parameters force for the diamond-free srg(196,39,2,9).
  - [SRG196_LEADS.md](SRG196_LEADS.md): the leads worth keeping (rank condition, multipoint bounds, Pauli form, automorphisms including the order-21 exclusion, the cover), and the result of reading all 130,340 arXiv papers from September to December 2026.
  - [corpus/](corpus/README.md): the tools that fetch and search that arXiv window.
  - For the diamond-free srg(196,39,2,9): two disjoint lines are never joined by exactly one edge, and the
    problem splits globally. Either two lines are joined by a perfect matching, or the graph is the block graph
    of a quasi-symmetric 2-(49,13,13) design with intersections 1 and 4. In the design case, the ternary block
    code has dimension 25 and the even lattice (Z^196_0, 3I − A) has determinant 49.
- [THREE_AND_SEVEN.md](THREE_AND_SEVEN.md): why the λ = 1, μ = 2 members on 9 and 243 vertices exist while 99,
  6273 and 494019 are open.
  - A member is open exactly when 7 divides the valency. 7 never divides v, and 9 always does.
  - Mod-7 selection rule: an equitable partition of an open member into sub-members can only use 3 × 3 grids. A
    grid partition of 6273 would give srg(697,108,9,18), which is open in Brouwer's table.
  - The eight known srg(243,22,1,2) are mostly twisted, non-linear and inhomogeneous. This corrects
    PARTIAL_QUADRANGLES.md §3 and §7 and SYMMETRY99.md §3.
  - A (1,2)-geometry with m lines per point has at most 3^m points, with equality only for the ternary cube.
    The bound and its Lean proof for m = 7 are from the owner's earlier work. Here: an exact check of the
    recursion for every m ≤ 60 and m = 100, 200, 497, and the equality case.
  - The triangle-and-square complex of a 243-graph has fundamental group Z₃⁶, Z₃ or 1, exactly according to
    whether it is BvLS, another graph with a regular spread, or one without. A regular spread forces a triple
    cover. Both are from the earlier work, re-verified here. New: the 729-point covers are products Γ′ × K₃, with
    Γ′ a simply connected geometry with 10 lines per point.
  - Every member is a perfect 2-error-correcting code in each of its covers (earlier work). By sphere packing,
    this is why a member covered by the ternary cube exists only at 9 and 243 (the Golay code).
- [MOD7_CODE.md](MOD7_CODE.md): the 7-adic side of the three open members (99, 6273, 494019).
  - For 99, existence is a congruence modulo 49. Any Seidel matrix of order 99 with S² ≡ 0 (mod 49) comes from a
    99-graph, with no assumption on valencies. Equivalently, a 99-graph exists exactly when some two-graph on 99
    points has every pair in 24 or 73 triples. The proof is elementary.
  - Modulo 7 alone this fails. An explicit Seidel matrix of order 99, built from the Paley graph on 49 points, has
    S² ≡ 0 (mod 7) and λ ≡ 1, μ ≡ 2 (mod 7) after switching, but no regular graph in its switching class.
  - For all three open members, a 2m-regular graph is a member exactly when S² ≡ 0 (mod 7); the core of this is
    Theorem 4.5 of Greaves–Iverson–Jasper–Mixon. The local structure and the fractional reconstruction theorem of
    CODE99.md hold with 2m in place of 14.
  - At 3 the bordered Seidel matrix squares to zero mod 9; at 7 the matrix itself does, mod 49. The smallest member
    of each world (the 3 × 3 grid, the 99-graph) is rigid under its congruence.
- [TWO_PHENOMENA.md](TWO_PHENOMENA.md): the 3-world and the 7-world side by side, digit by digit.
  - One congruence for both: S² ≡ (49/32)J (mod p²). Because 7² + 2⁵ = 3⁴ it is S² ≡ 0 at 7 and S² ≡ −J at 3, so
    the 7-world's frame is the member itself and the 3-world's is the member plus an isolated point.
  - The congruence pins every entry only at n = p² + 1 and n = 2p² + 1. The 9-graph sits in the first slot at 3,
    the 99-graph in the second at 7; 243, 6273 and 494019 in neither (the eight 243-graphs have codes of seven
    dimensions).
  - At order 10 the first digit already forces the conference matrix, because over F₃ every nonzero number is ±1:
    the frame must be the elliptic quadric. At 7 the conference matrix of order 50 is that quadric's Gram matrix
    cubed entrywise (rank 16, not 4).
  - The mod-7 non-member on 99 points is, after switching, srg(50,28,15,16) beside Paley(49) with no edges between:
    two graphs with the 99-graph's local eigenvalues 3 and −4. Its square is 49(I + J) on each block and −7J across.
    The same construction gives T(5) beside the 3 × 3 grid on 19 points. These are the only such two-piece unions
    in the pinned slots.
- [FREY_SEARCH.md](FREY_SEARCH.md): is there a "Frey object" for the 99-graph, an arithmetic object that a
  classification theorem would force into an empty space? None was found.
  - Inventory: the mod-7 code, the self-dual Z/49 code, the lattice (1/7)(SZ⁹⁹ + 49Z⁹⁹), the eigenlattices and
    their theta series, and the Hecke data at 7. Each is either the same for every graph (the lattice is always
    A₉₉^[10], MOD7_CODE.md Remark 3.7), or lives in a space with no usable classification.
  - New reformulations: Z⁹⁹ and A₉₉^[10] are Kneser neighbours at 7 of index 7^g, and a 99-graph is a 7-frame in
    A₉₉^[10] with a symmetric 0/±1 pattern against a star.
  - The one purely arithmetic test, a regular simplex in Z⁹⁹ with squared edge 98, passes. Theorem 4.3 builds
    one explicitly from Paley(49): V = [[0, 5·1ᵀ, 5·1ᵀ], [1, 4I + A, A − 3I], [1, A − 3I, 4I + A]] has
    VᵀV = 49(I + J). The 2026 simplex literature had left this case open. The same formula works in dimension
    2p² + 1 whenever p² + 1 = 2β² (p = 7, 41, 239, …).
  - Theorem 4.4: any solution with entries in {0, ±1} is a 99-graph, with symmetry and zero diagonal forced (a
    parity argument). So the 99-graph problem is exactly: shrink the entries of such a simplex from 5 to 1.
  - Proposition 4.6: the symmetries of a 99-graph's simplex are exactly its automorphisms, while the construction
    has at least 2⁴⁹·4704 (49 twin swaps, Aut(Paley(49)), and a map exchanging two vertices). Remark 4.7: with the
    owner's asymmetry theorem, Conjecture S at (99, 14, 1, 2) is equivalent to non-existence.
  - None of the 32 solutions of this 1 + 49 + 49 ansatz is a Seidel matrix. None is invariant under a regular
    group of order 99 (exact Fourier classification). Squared edge 50 exists (Paley II); 2 does not.
  - Correction: the first version reported this ansatz as empty, because its search missed half-integral
    combinations of I, J, Q.
  - A scan of 130,340 arXiv records (Sep–Dec 2026) found no theorem that applies.
- [WHY_SYMMETRIC.md](WHY_SYMMETRIC.md): why every construction comes out symmetric, and what that means for an
  asymmetric 99-graph.
  - Collapse: Aut(Paley(49)) turns 4950 equations in 9801 unknowns into 12 equations in 17. The solution set
    drops from dimension 4851 to 5.
  - Symmetry begets symmetry: the 1 + q + q ansatz has exactly 32 solutions at p = 7 and at p = 41, and all of them
    carry 2^q twin swaps that were never imposed. At 7 this is because 49 is a sum of two squares only trivially.
    At 41 the extra option 41² = 9² + 40² is pushed by integrality into blocks symmetric under all of S₁₆₈₁, and
    it fails.
  - The bulk is asymmetric: integral reflections (line pairs of AG(2, 7), via a degree-5 polynomial argument)
    take Theorem 4.3 to an integer simplex certified to have no symmetry, in 9 steps.
  - Proposition 5.1: no integral reflection takes a 99-graph's simplex to a graph simplex (from CODE99.md
    Corollary 2.2). With the owner's theorem, a 99-graph is out of reach of both the collapse mechanism and the
    deformation mechanism. This is the picture behind Conjecture S.
- [DESCENT.md](DESCENT.md): the last step of a walk down integer simplices onto a 99-graph.
  - Theorem 2.1: no norm-7 reflection reaches a graph. A norm-14 reflection reaches the graph Γ exactly through
    a "door", an induced copy of either the incidence graph of the complement of the Fano plane (eigenvalue −4) or
    two copies of a 7-vertex graph G₇ joined at their hubs (eigenvalue 3).
  - The simplex one step above a graph keeps the hub and has excess exactly 84. A 99-graph without a door has no
    reflection neighbour at all.
  - The proof is local: spectral cosets mod 7, a local reduction for eigenvectors, and path counting. It is checked
    three ways (counting, brute force, CP-SAT). Remark: the shortest vectors of the reflection lattice are the 3 × 3
    grids (norm 9).
  - Part 2 calibrates the walk in the 50-world (VᵀV = 49I, from 7I down to the Paley conference matrix, where the
    answer is known). Lemma 6.1: every move changes the 7-rank of V by exactly one, down exactly when r mod 7 lies
    in the column code (also in the 99-world). The Paley code lattice has minimum norm 42, so every path from 7I
    to the Paley matrix has at least 18 steps. A spinor parity shows that C itself is out of reach: only its
    signed copies DCP with det D · det P = −1 can be reached. Blind excess walks stall at excess 500 to 720.
    Verdict: the code, not the excess, is the coordinate a search for the 99-graph has to steer.
  - Part 3, the frozen row: at any simplex whose row 0 is (0, 5, …, 5), every move has norm 14 and r₀ = 0 (a
    count mod 7, Theorem 10.1). So that row never changes. The start (FREY_SEARCH.md Theorem 4.3) has it, and no
    walk of moves from it reaches a 99-graph, even with relabelling and re-basing. Nor does a walk by any integral
    reflections: there the only ones are signed permutations, moves, re-basings and column swaps (Proposition
    10.3). An exhaustive search at the start, through the Paley conference code, confirms this there
    independently. The start still has 3 211 264 moves that change the hub, from pairs of lines of AG(2, 7), but
    they keep row 0. Lemma 11.3: up-moves only remove moves. Next step for the descent: a start with no frozen row.
  - Part 4, wider steps: the 7-neighbour steps between integer simplices (a Kneser neighbour of Z⁹⁹ that is again
    Z⁹⁹) come in 13 types, and five of them are not reflections (Theorem 14.2). None changes the frozen row at the
    start (Theorem 15.3): up to weight 9, the Paley code has only lines and circles. The circles give new steps
    there, which keep row 0. At deeper simplices, four of the new types are not ruled out by the count.
  - Part 5, the first step of every kind: the frozen row is the condition t ≡ ±e_j (mod 5) on the hub, and a
    7-neighbour step either keeps it in place or removes it. Every move at the start is an up-move, so after one
    move no step changes row 0. The start has a second kind of new step, pair steps (0; d; −d). With the pair steps
    and the circle steps the list of non-reflection steps there is complete: up to weight 10 the Paley code has
    only line and circle words (a search of all 62 891 499 sets of seven more points). Steps of index 49, through
    lattices such as Z⁹¹ ⊕ E₈, are described by the two rulings of a hyperbolic quadric. In one family of them,
    none returns to Z⁹⁹. The second step: after a pair step or a circle step no 7-neighbour step changes row 0
    either, so no walk of two such steps from the start does (Theorem 21.3). The proof is a pull-back criterion,
    the observation that each new row of a step table adds to the block sum of one point only, and a count of
    residue classes.
  - Part 6, walks of any length:
    - Every 7-neighbour step changes the 7-rank by exactly one, so a walk has a direction (a short argument in the
      plane (L + L′)/(L ∩ L′)).
    - Along a walk that only goes up, the start keeps a "home structure": every coordinate belongs to a point of
      AG(2, 7), two per point, and the home sums satisfy the start's equation. So no step anywhere along such a walk
      changes row 0 (Theorem 25.3).
    - Walks of pair steps keep it in both directions, because the 49 vectors behind the equation lie in the
      lattice itself (Theorem 26.3).
    - The Paley code mod 7 has minimum weight exactly 25. The proof uses curves of bidegree (3, 3) on the
      elliptic quadric, and an exact enumeration of 5 409 045 696 words confirms it. So near the start, every
      down-step comes from the start's kernel.
    - Long walks that mix every kind of step never broke the structure, also in the steps the theorems do not
      cover. Conjecture 27.1: it holds on the whole 7-step component of the start.
  - Part 7, the shadow of the start:
    - The home structure says that the code of V mod 7 contains a fixed 16-dimensional code: the start's code,
      written onto the homes (Lemma 30.1).
    - While the start lies below, the map V̄y ↦ V̄₀y sends the code onto the start's. A stronger property (S), that it
      sends each home vector to the start's, survives every up-step. Then the code splits as B ⊕ G_h: the kernel B
      of that map, which the walk builds, and the home code (Theorem 31.4).
    - A down-step keeps the start below exactly when its word lies in B, and keeps the structure exactly when 49
      numbers vanish. For a reflection they are the values of one functional on the home code. So Conjecture 27.1
      reduces to two linear conditions on each down-step (Corollary 32.3).
    - 920 more simplices on mixed walks, and walks aimed at breaking it, all have (S) (Conjecture 33.1).
  - Part 8, distance from the start:
    - Two frames are 7^d apart when [L : L ∩ L_R] = 7^d, and d is at least the change of the 7-rank (Lemma 36.1).
    - The start stays below along a walk exactly when the frame stays at distance r − 16 from the start, the least
      the 7-rank allows. Up-steps move one step away; a down-step keeps the start below exactly when it moves one
      step closer (Theorem 37.1).
    - Then 7L₀ ⊆ L, the kernel B is the image of 7L₀, the start's frame can be rebuilt from V, and (S) is a
      congruence between the homes and the start's homes on L ∩ L₀ (Corollary 37.2). In the start's frame the walk
      builds a totally isotropic code I, and a down-step keeps the start below exactly when its word lies in I
      (Proposition 37.4).
    - The identity d = r − 16 holds at all 780 simplices of the walks tried, up to distance 12 from the start.
  - Part 9, starts without a frozen row:
    - At every simplex the hub t = V𝟏/10 is odd, and every integral reflection has norm 1, 2, 14 or 98 and keeps
      t mod 10 up to sign and order (Theorem 41.2). So a reflection walk reaches a graph, whose hub is ±7·𝟏, only
      from a start with every hub entry ≡ ±3 (mod 10). The frozen row is one way to fail this.
    - The construction of the start belongs to a family built from the parallel classes of AG(2, 7). Two thirds of
      it has no frozen row, for example V₁ with hub (35; 5·𝟏; 7·𝟏). But every 1 + 49 + 49 start with a regular group
      of order 49 has at least 50 hub entries ≡ 5 (mod 10) (Theorem 42.1).
    - In the ±3 class every symmetry fixes one more vertex than coordinates (Lemma 43.1). No group of order 99 acts
      regularly on the coordinates of any simplex (Proposition 43.2, by character sums over Z[ζ₉₉]).
    - A ±3 start is a 100 × 100 integer matrix P with PᵀP = 4900 I, P ≡ 3J (mod 10) and a column −7·𝟏, and a graph
      gives a symmetric one (Proposition 43.3). At V₁ a decoder finds no non-reflection step of weight at most 10,
      and reflection walks from V₁ stall near excess 2250.
  - Part 10, a start with the hub of a graph:
    - A simplex with a symmetry of order 11 and nine orbits of coordinates is a pair (D, X) glued over F₁₁:
      D = −E(I + J) with EEᵀ = 49I, and X over Z[ζ₁₁] with X*X = 49I. The hub is −E𝟏 on each orbit (Lemmas 47.1,
      47.2).
    - If X is Hermitian, E(I + J) is symmetric mod 11, and orthogonal vectors of norm 14 or 7 over Z[ζ₁₁] whose
      residues are a basis of one of its eigenspaces give X. The trace form makes the search finite, and one
      reflection is never enough (Theorem 48.1, Proposition 48.4).
    - E = 7I − vvᵀ with v = (0, −1, 0, 1, 1, −3, 1, 1, 0) and two such vectors give the first start with every hub
      entry ≡ ±3 (mod 10): a symmetric V with V𝟏 = −70·𝟏, so hub classes (0, 99, 0) as for a graph, excess 2596
      and 7-rank 21 (§49, `scripts/descent_start11.py`, exact checks D11).
    - One E gives hundreds of such starts, with excess from 2420 to 2772. Reflection walks keep the hub of a graph;
      the first ones reach excess 2420 and 2228 before the quick moves run out (§50).
  - Part 11, the cone above the start:
    - The moves had not run out. At the simplex of 7-rank 24 where the first walk stopped, a complete enumeration
      finds 2 203 365 reflections, and the best lowers the excess by 72 (§53).
    - Along up-steps every earlier step comes back as a down-move that keeps the start below (Lemma 54.1). While the
      start lies below, every move is a move at the start. In the start's frame the simplex is the totally isotropic
      code C_{V₀} ⊕ I: the moves are the vectors of norm 14 orthogonal to it mod 7, the down-moves are those in it,
      and the down-moves that keep the start below are those in I (Lemma 54.2, Proposition 54.3).
    - On six walks and an exact beam search the start lies below every simplex, with exactly r − 21 down-moves. A
      walk reaches excess 1832 from 2288. The beam search from 2596 reaches 1952, and its up-moves give out at
      7-rank 34 to 35 (§55, `scripts/descent_cone11.py`, exact checks D12). CP-SAT finds a start of excess 2288,
      and no lift of the pair has excess below 1716 (§56).
    - If the start stays below (Conjecture 54.4, false by Part 13), a reachable 99-graph has the start's code, of
      dimension 21, inside its own (Corollary 54.5). A count of isotropic codes makes this very unlikely for a start
      not built from a graph. Every simplex has 7-rank at least 2 (Proposition 57.1), and the count tolerates starts
      of 7-rank 2, or 3 when g ≥ 36 (§57).
  - Part 12, no start of 7-rank 2 or 3:
    - The rows of a simplex that agree mod 7 up to sign form classes, and so do its vertices. Through the roots of
      A₉₉, classes of size at least 2 on the two sides are matched. Inside a class the rows differ by ±7 in two
      columns, and each class obeys two exact equations (Lemma 59.1). These have 208 solutions, and a class has at
      most 6 rows (Lemma 59.2). Every row of every simplex puts at least 80 of the 100 vertices on two residues mod 7
      (Lemma 59.3, an exact linear program).
    - So no simplex has 7-rank 2 or 3, and every simplex has 7-rank at least 4 (Theorems 60.1 and 60.2,
      `scripts/descent_rank.py`, exact checks D13). The count of §57 then tolerates no start. Under the ratchet
      (Conjecture 54.4), a reflection walk from a start not built from a graph reaches one only with heuristic
      probability below 7^−25, so a descent has to break the ratchet.
  - Part 13, the ratchet breaks, and what stops the walks:
    - Two orthogonal moves of the start whose sum is a code vector of norm 28 give an up-step and then a down-step
      that loses the start (Proposition 63.1). At the start of §49 the result is a simplex of 7-rank 21 and excess
      2592 with a different code (`scripts/descent_rotation.py`, exact checks D14). So Conjecture 54.4 is false,
      and rotations move the code freely at constant 7-rank.
    - E ≥ 2·#(entries ≡ ±2 mod 7) + 6·#(entries ≡ ±3 mod 7) (Proposition 64.1). This residue-forced part is about
      90% of the excess at the best simplices reached (best excess 1812). It rose at every up-step of every recorded
      walk. At the stalled simplex of §53, no up-move lowers it.
    - The same stall appears in the 26- and 50-worlds. In the 50-world the plateau (excess 550) is entirely
      residue-forced. The obstruction the walks meet is the code: a graph's simplex is ternary mod 7.
    - In the 50-world the basin of the target is wide in moves but narrow in code. Kicks of up to 45 random moves
      still descend back, as long as the state keeps about 13 of the target's 16 code dimensions. The plateau keeps 0.
      So a start has to carry most of a graph's code, and the descent can only be the last step of a code search.

## The asymmetry computation

For a permutation π put mism(π) = |E(G) Δ π(E(G))|, the number of vertex pairs {i,j} with
A(i,j) ≠ A(πi,πj).

* If flipping a set F of pairs produces a graph with automorphism π, then E Δ πE ⊆ F ∪ πF, so
  |F| ≥ mism(π)/2. Hence A(G) ≥ min over π ≠ id of mism(π)/2.
* The exact cost of making π an automorphism is c(π) = Σ over orbits O of ⟨π⟩ on pairs of
  min(#edges in O, #non-edges in O), and A(G) = min over π ≠ id of c(π).
* A transposition (u v) has c = mism/2 = number of vertices adjacent to exactly one of u, v.
  In both parameter sets above this number is 12 for every pair u, v.

`scripts/nearsym.c` enumerates **all** permutations with mism(π) ≤ T and at most MAXFIX fixed
points by branch and bound (lower bound: mismatches already forced, plus row/column minima of the
mismatch each remaining assignment would add, plus a degree term for unassigned pairs).

Results (4 cores, 40 s to 5 min per run):

| graph | run | outcome |
|---|---|---|
| srg25 A | T=22, all π ≠ id | none |
| srg25 A | T=24, all π ≠ id | exactly 300 = the transpositions |
| srg25 B (complement of A) | T=22, π with ≤ 12 fixed points | none |
| srg26 | T=22, all π ≠ id | exactly 2 (mutually inverse, order 6, mism 16, c = 24) |
| srg26 | T=24, all π ≠ id | 377 = 325 transpositions + 2 + 50 with mism 24 and c ≥ 36 |

For srg25: every π ≠ id has mism ≥ 24, so A ≥ 12, and a transposition gives 12.
For srg26: apart from two permutations whose exact cost is 24, every π ≠ id has mism ≥ 24;
so again A = 12.

A lemma that makes the "≤ 12 fixed points" run sufficient: if every pair u ≠ v is distinguished
by exactly d other vertices and π moves m ≥ 2 points, then counting pairs (moved, fixed) gives
mism(π) ≥ m(d + 2 − m). With d = 12 this is ≥ 24 for 2 ≤ m ≤ 12.

The two special permutations of srg26 are a hidden near-symmetry: applying one of them changes
the graph only on the 16 pairs between two 4-sets (a K4,4 is complemented). The graph is
isomorphic to itself after that local switch.

**Checks on the search.** `scripts/validate_nearsym.py`:
counts agree with brute-force enumeration over all permutations for the Petersen graph and
random 9-vertex graphs (32 parameter settings); with T = 0 the search reproduces |Aut| for all 15
srg(25,12,5,6); after 3 random edge flips in each symmetric one it still finds every surviving
automorphism as a near-symmetry.

**Second, independent method.** `scripts/anchor3.c` shares no code or bounds with `nearsym.c`.
It rests on a parity observation. For a permutation π let δ(v) be the number of w with
A(v,w) ≠ A(πv,πw); then Σ δ(v) = 2·mism(π), and in a regular graph every δ(v) is even. So a
permutation with mism ≤ T is *exact* (δ = 0) at no fewer than n − T vertices. For T ≤ n − 3 the
program enumerates every triple of exact "anchor" vertices and every image triple; exactness
forces each other vertex into one of eight adjacency classes, and a plain depth-first search with
the single rule "mismatches so far ≤ T" finishes the job. Results
(`results/er_asymmetry_anchor.log`):

| graph | T | permutations π ≠ id with mism ≤ T |
|---|---|---|
| srg25 A and B | 22 | none |
| srg26 | 22 | the same two as found by `nearsym` |
| all 18 asymmetric srg(29,14,6,7) | 26 | none |

It also reproduces |Aut| for all 15 srg(25,12,5,6). For n = 29 every π ≠ id therefore has
mism ≥ 28, so A(G) = 14 for all 18 graphs. `nearsym` (via `scripts/run_er29.sh`) agrees on every
graph it has finished.

**Status.** Two independent programs agree, but both were written here. The result should still
be replicated by someone else before being relied on.

## Literature check (29 November 2026)

I found no proof and no disproof of the Erdős–Rényi guess for A(G) itself. Searched: the works
citing the 1963 paper in OpenAlex (485), OpenCitations (261), Semantic Scholar (59) and zbMATH
(174); arXiv abstracts; MathOverflow and Math StackExchange; the Erdős Problems database
(the problem is not listed there); Wikipedia. Not searchable from here: Google Scholar,
MathSciNet, paywalled full texts, unpublished theses.

What exists and is close:

* **Spencer 1976**, Maximal asymmetry of graphs. Works with B(G) = min over π ≠ id of |E Δ πE|
  (called mism above) and v(G) = min over pairs of the number of distinguishing vertices.
  Proves 2v(n) − O(1) ≤ B(n) ≤ 2v(n), with constant 400, for large n. Asymptotic, not exact.
  His Case II is the small-support counting used in the lemma above. Only the first two pages
  were readable here.
* **Satake, Sawa, Jimbo 2016**: no graph attaining the bound is known; Paulus's asymmetric
  conference graphs leave the possibility open.
* **Jajcayová and Pastorek 2025** (talk abstracts; manuscript "Maximal asymmetric depth of
  graphs" listed as under review, not public). A vertex analogue: asymmetric depth
  d(G) = n − (largest rank of a nontrivial partial automorphism). Same bound ⌊(n−1)/2⌋, equality
  again forces a conference graph, and they report an asymmetric conference graph on 37 vertices
  attaining it, with 37 the smallest such order. That is a different measure: for the edge
  measure A(G) the bound is already attained at 25 vertices. The two are consistent, since a
  large partial automorphism does not give a cheap symmetrization.
* **MathOverflow 488771** (March 2025) asks for lists of asymmetric conference graphs; the
  answer points to Spence's catalogue.

## The asymmetry census (in progress)

Question: is every asymmetric strongly regular graph as asymmetric as its parameters allow?

Swapping two vertices u, v costs one edge change for each vertex adjacent to exactly one of them:
2(k−λ−1) changes if u ~ v and 2(k−μ) if not. So A(G) ≤ D := min(2(k−λ−1), 2(k−μ)) for every SRG;
the Erdős–Rényi bound is the case where D is as large as possible. Call G **swap-tight** when no
permutation other than the identity mismatches fewer pairs than a swap does (fewer than 2D); then
A(G) = D exactly. A graph that is not swap-tight has a *hidden near-symmetry*, and its A(G) is
computed from the exact cost of each one.

`scripts/census_run.py FAMILY` runs this for every asymmetric graph of a family, using
`scripts/census.c` (reference engine) or `scripts/census2.c` (optimised; set `CENSUS_BIN=census2`).
Both use the anchor method of `anchor3.c` plus a lower bound from class degree vectors, and were
checked against `anchor3` and `nearsym` on graphs with and without symmetry. One row per graph is
written to `results/census_FAMILY.csv`; hidden near-symmetries go to `results/census_near_FAMILY.txt`.

State on 30 November 2026 ((37,18,8,9) is running; the last two rows are outside Spence's catalogue,
see LAWS.md section 9):

| family | asymmetric graphs | checked | swap-tight | with hidden near-symmetries | swap cost D | A(G) | Erdős–Rényi bound | attains it |
|---|---|---|---|---|---|---|---|---|
| (25,12,5,6) | 2 | 2 | 2 | 0 | 12 | 12 | 12 | yes |
| (26,10,3,4) | 1 | 1 | 0 | 1 | 12 | 12 | 12 | yes |
| (29,14,6,7) | 18 | 18 | 18 | 0 | 14 | 14 | 14 | yes |
| (35,18,9,9) | 2,240 | 2,240 | 2,240 | 0 | 16 | 16 | 17 | no, parameters cap it at 16 |
| (36,14,4,6) | 28 | 28 | 28 | 0 | 16 | 16 | 17 | no, parameters cap it at 16 |
| (36,15,6,6) | 25,634 | 25,634 | 25,634 | 0 | 16 | 16 | 17 | no, parameters cap it at 16 |
| (37,18,8,9) | 6,726 | 0 | | | 18 | | 18 | |
| (40,12,2,4) | 1 | 1 | 1 | 0 | 16 | 16 | 19 | no, parameters cap it at 16 |
| (45,12,3,3) | 8 | 8 | 8 | 0 | 16 | 16 | 22 | no, parameters cap it at 16 |
| (50,21,8,9) | 2 | 2 | 2 | 0 | 24 | 24 | 24 | yes |
| (64,18,2,6) | 1 | 1 | 1 | 0 | 24 | 24 | 31 | no, parameters cap it at 24 |
| (57,24,11,9), anti-Pasch Steiner triple systems | 2,536 | 400 | 400 | 0 | 24 | 24 | 28 | no, parameters cap it at 24 |
| (64,21,8,6), Latin squares of order 8 | 270,611 | 1 | 1 | 0 | 24 | 24 | 31 | no, parameters cap it at 24 |

Checked 27,935 of 34,661 asymmetric catalogue graphs; 27,934 are swap-tight. Outside the catalogue a random sample of 400 anti-Pasch block graphs and one Latin square graph of
order 8 were checked; all are swap-tight.

So far the only asymmetric graph with a hidden near-symmetry is the one on 26 vertices, and even
there A(G) = D. The two asymmetric srg(50,21,8,9) attain the Erdős–Rényi bound for even n
(A = 24 = n/2 − 1), as the graph on 26 vertices does.

## Reproduce

    apt-get install nauty        # dreadnaut, nauty-labelg, nauty-countg
    pip install numpy networkx
    scripts/fetch.sh             # downloads ~60 MB of catalogues into data/, writes g6/
    gcc -O3 -march=native -fopenmp -o scripts/nearsym scripts/nearsym.c
    gcc -O3 -march=native -fopenmp -o scripts/anchor3 scripts/anchor3.c
    python3 scripts/twograph.py  # results/twograph_parents.csv, results/twographs.csv  (~3 min)
    python3 scripts/local.py     # results/local_types.csv                              (~5 min)
    python3 scripts/summarize.py # the tables in results/summary.md
    python3 scripts/validate_nearsym.py
    gcc -O3 -march=native -fopenmp -o scripts/census scripts/census.c
    gcc -O3 -march=native -fopenmp -o scripts/census2 scripts/census2.c
    python3 scripts/census_run.py 29-14-6-7 4 all        # asymmetry census of one family
    python3 scripts/census_summary.py
    scripts/nearsym 22 23 3 < graphs/srg25_asymmetric_A.txt   # T, MAXFIX, split depth
    scripts/anchor3 22 < graphs/srg25_asymmetric_A.txt | sort -u   # independent check

    # Part II of LAWS.md: 4-vertex counts at vertices and at pairs
    for p in levels rooted pairlevel defect; do gcc -O2 -march=native -o scripts/$p scripts/$p.c; done
    gcc -O2 -march=native -o scripts/sts_anneal scripts/sts_anneal.c -lm
    scripts/levels < g6/26-10-3-4.g6                    # graph 10: one K4 count, 26 classes from pairs
    scripts/levels < g6/ls8.g6 > levels_ls8.csv         # all Latin squares of order 8 (10 min)
    scripts/sts_anneal 19 2000 1 0 > raw.txt            # 2000 anti-Pasch Steiner triple systems (2 min)
    python3 scripts/sts_canon.py raw.txt                # classes.g6: block graphs up to isomorphism
    scripts/levels < classes.g6                         # kap_vals = 1 (232 everywhere), cl_full = 57
    scripts/rooted 5 < classes.g6                       # vertex-rooted 5-vertex counts
    scripts/pairlevel 5 < g6/36-14-4-6.g6               # pair-rooted 5-vertex counts with refinement
    python3 scripts/fourvc_walk.py 4000 both            # 4-vertex-condition graphs on 63 vertices
    python3 scripts/levels_tables.py                    # the tables of LAWS.md section 9
    python3 scripts/pq_tightness.py book.txt            # PQ_NONEXISTENCE §6: hidden dimensions (book.txt = BvM text)
    python3 scripts/nls_family_count.py 10 30           # PQ_NONEXISTENCE §4: counting over the g = k family
    python3 scripts/hidden_dim_check.py                 # hidden dimensions checked on the 81- and 243-vertex graphs
    python3 scripts/srg196_design_branch.py             # PQ_NONEXISTENCE §8.1: line-pair moments, design, Krein
    python3 scripts/srg196_linesum_formula.py           # PQ_NONEXISTENCE §8.1: residual line sums from U-sets
    gcc -O2 -o bb scripts/srg196_base_blocks.c && ./bb 0 && ./bb 1   # PQ_NONEXISTENCE §8.1: no point-regular group

Files: `graphs/` holds the three graphs as 0/1 adjacency matrices; `results/aut_group_sizes.txt`
the distribution of |Aut| per family; `results/*.csv.gz` one row per graph;
`results/srg26_near_symmetries_T24.txt` the 377 permutations; `results/laws_*.csv` the group-free
invariants of every graph (ranks over GF(p), 4-vertex counts, even 4-sets); `results/pairswaps_*.csv`
the set swaps; `results/trades_*.csv` the complete trade spectra of the families on 25, 26 and 29
vertices; `results/census_sym_*.csv` the same search run on symmetric graphs.
For Part II: `results/levels/` (K4 counts, pair counts and refinements for every catalogue graph),
`results/rooted/` (vertex-rooted counts on 5 and 6 vertices), `results/defect/` (size of the
4-vertex defect, 2-ranks), `results/latin/` (the same for Latin squares of order 7 and 8, with
group orders), `results/sts19/` (the 2,582 anti-Pasch and 3,000 random Steiner triple systems of
order 19 with their invariants; the systems themselves as lists of triples),
`results/level5_unresolved.csv` (the symmetric graphs that need 5-vertex pair counts) and
`results/fourvc63.csv` (22 graphs on 63 vertices with constant pair counts).

## Sources

* E. Spence, strongly regular graphs on at most 64 vertices: <https://www.maths.gla.ac.uk/~es/srgraphs.php>
* P. Erdős, A. Rényi, Asymmetric graphs, Acta Math. Acad. Sci. Hungar. 14 (1963) 295–315: <https://users.renyi.hu/~p_erdos/1963-04.pdf>
* S. Satake, M. Sawa, M. Jimbo, survey in RIMS Kôkyûroku 1986 (2016) 130–137: <https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1986-13.pdf>
* G. A. Jones, Paley and the Paley graphs, arXiv:1702.00285: <https://arxiv.org/abs/1702.00285>
* L. Babai, On the automorphism groups of strongly regular graphs I (ITCS 2014) and II (J. Algebra 421 (2015)): <https://real.mtak.hu/33570/>
* A. E. Brouwer, Paulus–Rozenfeld graphs: <https://aeb.win.tue.nl/graphs/Paulus.html>
* J. Spencer, Maximal asymmetry of graphs, Acta Math. Acad. Sci. Hungar. 27 (1976) 47–53: <https://link.springer.com/article/10.1007/bf01896755>
* T. Jajcayová, Asymmetric depth of graphs (abstract, 10th Cracow Conference on Graph Theory): <https://www.10ccgt.agh.edu.pl/wp-content/uploads/abstract/Jajcayova.pdf>
* J. Pastorek, Maximal Asymmetric Depth and Conference Graphs (seminar abstract, 23 Oct 2025): <https://janpastorek.com/output>
* V. Cingel, T. Jajcayová, J. Pastorek, Partial automorphisms and level of symmetry of asymmetric graphs, ITAT 2024: <https://ceur-ws.org/Vol-3792/paper20.pdf>
* J. Pastorek, Extremal asymmetric depth of planar graphs, arXiv:2609.02585: <https://arxiv.org/abs/2609.02585>
* MathOverflow question 488771: <https://mathoverflow.net/questions/488771/asymmetric-strongly-regular-graphs-with-parameters-n-1-2-n-5-4-n-1-4>
* Erdős Problems database: <https://www.erdosproblems.com/>
* A. E. Brouwer, F. Ihringer, W. M. Kantor, Strongly regular graphs satisfying the 4-vertex condition, arXiv:2107.00076: <https://arxiv.org/abs/2107.00076>
* P. Kaski, M. Khatirinejad, P. R. J. Östergård, Steiner triple systems satisfying the 4-vertex condition, Des. Codes Cryptogr. 62 (2012) 323–330: <https://link.springer.com/article/10.1007/s10623-011-9520-2>
* C. J. Colbourn et al., Properties of the Steiner triple systems of order 19, Electron. J. Combin. 17 (2010) R98: <https://doi.org/10.37236/370>
* P. Kaski, P. R. J. Östergård, The Steiner triple systems of order 19, Math. Comp. 73 (2004) 2075–2092: <https://www.ams.org/journals/mcom/2004-73-248/S0025-5718-04-01626-6>
* B. D. McKay, Latin squares (main class representatives of order 7 and 8): <https://users.cecs.anu.edu.au/~bdm/data/latin.html>
* F. Ihringer, Switching for small strongly regular graphs, arXiv:2012.08390: <https://arxiv.org/abs/2012.08390>
* M. Mačaj, J. Širáň, Search for properties of the missing Moore graph, Linear Algebra Appl. 432 (2010); cited via <https://ajc.maths.uq.edu.au/pdf/77/ajc_v77_p373.pdf>
* M. Behbahani, C. Lam, Strongly regular graphs with non-trivial automorphisms, Discrete Math. 311 (2011) 132–144; cited via <https://arxiv.org/abs/2308.02978>
