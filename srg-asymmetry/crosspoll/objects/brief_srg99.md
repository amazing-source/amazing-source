# The object: a strongly regular graph srg(99,14,1,2) (Conway's 99-graph problem; existence open)

Exact facts. Use them to test whether a theorem applies and what it says.

- **Graph.** 99 vertices, 14-regular, 693 edges. Adjacent vertices have exactly 1 common neighbour (every edge lies in
  exactly one triangle: "locally linear"); non-adjacent vertices have exactly 2. Diameter 2, girth 3, clique number 3,
  no K4, no diamond (K4 minus an edge), contains 4-cycles (2079 of them) and claws. 231 triangles.
  Local graph (neighbourhood of a vertex) = 7 disjoint edges (7K2). Second subconstituent: 84 vertices, 12-regular.
  Complement: srg(99,84,71,72).
- **Identity.** A^2 + A - 12I = 2J (A adjacency, J all-ones).
- **Spectra.** Adjacency 14^1, 3^54, (-4)^44. Seidel S = J - I - 2A: 70^1, (-7)^54, 7^44, and S^2 = 49(I + J).
  Laplacian 0^1, 11^54, 18^44. Random walk A/14: 1, 3/14, -2/7. Ramanujan (|3|, |-4| <= 2 sqrt 13).
  Energy 352. Wiener index 9009. Spanning trees = critical (sandpile) group order = 2^44 3^86 11^53.
- **Bounds.** Independence number <= 22 (Hoffman = Lovasz theta = 22), chromatic number >= 5. Krein conditions and
  absolute bound hold (not tight).
- **Point sets.** Eigenspace E_3: 99 unit vectors in R^54 with cosines 3/14 (adjacent), -1/21 (non-adjacent).
  Eigenspace E_-4: 99 unit vectors in R^44 with cosines -2/7, 1/28. Both are two-distance sets and spherical
  2-designs, not 3-designs.
- **Lattices.** E_-4 vectors scaled: even integral lattice of rank 44, Gram 27I - 9A + J (norm 28, products -8
  adjacent, 1 non-adjacent). E_3: rank 54, Gram 44I + 11A - 2J (norm 42, products 9, -2).
  Exactly 27I - 9A + J = 63 E_-4 and 44I + 11A - 2J = 77 E_3 (E = primitive idempotents). So the lattices are
  sqrt(63) and sqrt(77) times the projections of Z^99, and their discriminant groups have exponent dividing 63 and
  77 respectively.
- **Projected Gegenbauer positivity** (first rung of the multipoint method of arXiv:2609.37901 and 2610.20259):
  passes exactly at every reference configuration whose counts the parameters fix (point, edge, line, non-edge),
  in both eigenspaces, degrees 1 to 60 (`kpoint_fixed.py`). Second rung: all four 3-vertex reference types, degrees
  0 to 12, both eigenspaces, passes exactly (`kpoint3.py`); the parameters fix every 5-vertex induced-subgraph count.
  Third rung, all 4-vertex references, one SDP over both eigenspaces (`kpoint4.py`): feasible. The only 6-vertex
  count the parameters leave free is the number of induced triangular prisms (= 1386 - n3/3, n3 = total twist of
  TWIST99.md); this rung alone allows every value from 0 to 1,386, weaker than the known n3 >= 1600 (<= 852 prisms).
  Added to the repo's local-counting programs (`scripts/gegen_blocks.py`; roots of up to 6 vertices at order 8, up
  to 7 at order 9, degrees 1 to 6, both eigenspaces): no change. n3 stays in [942.21, 4158] at order 8 and in
  [1599.23, 4158] at order 9. Line-vector Delsarte bounds (all degrees, with or without the point vectors) give at
  most n3 >= 704.75 (`line_delsarte.py`). The order-10 linear program (all 42,430 ten-vertex counts nonnegative,
  `scripts/order10_pdlp.py`) leaves [1599.23, 4158] unchanged; the prism-free end is feasible there with every
  allowed count strictly positive. All of this bullet repeats the owner's earlier record (index of
  27 November: S034-74, S034-96, S008-65, C6). That record closes relaxations of every kind as a class
  (counting, LP, SDP, Gegenbauer, Delsarte, Lasserre, theta, genus): a fractional or lattice witness passes
  them all. Search that index before running another.
- **Geometry.** Partial quadrangle PQ(2,6,2): 99 points, 231 lines of 3 points, 7 lines per point; no triangle of
  lines; a point off a line is collinear with at most one of its points; two non-collinear points have exactly
  2 common neighbours. As a hypergraph: 3-uniform, linear, 7-regular, triangle-free ((6,3)-free).
- **Symmetry.** Every automorphism of prime order has order 2 or 3 (Behbahani-Lam 2011). Hence not vertex-transitive,
  not edge-transitive, not a Cayley graph.
- **Codes.** Primes dividing eigenvalue differences (7, 11, 18): 2, 3, 7, 11; p-ranks of A + cI are the open
  quantities.
- **Quantum.** Graph state on 99 qubits, stabilizer generators X_v Z_{N(v)} of weight 15.
- **Incidence (Levi) graph** of the partial quadrangle: bipartite, 99 points of degree 7 + 231 lines of degree 3,
  girth 8 (no 4- or 6-cycles), spectrum ±sqrt21, ±sqrt10 (x54), ±sqrt3 (x44), 0 (x132). Its incidence matrix N
  (99 x 231) has N N^T = A + 7I: a column-weight-3, row-weight-7 LDPC parity-check matrix with Tanner graph of girth 8.
- **Line-intersection graph** (lines adjacent when they meet): 231 vertices, 18-regular, spectrum 18, 7^54, 0^44,
  (-3)^132; the 7 lines through a point form Delsarte cliques (1 + 18/3 = 7).
- **Neighbourhood design**: 99 blocks N(x) of size 14; two points lie together in 1 block (adjacent) or 2 blocks
  (non-adjacent): a two-class partially balanced incomplete block design.
- **Symbolic dynamics**: vertex shift of A, entropy log 14, zeta function 1/det(I - tA), |det(I - A)| = 13 2^54 5^44.
- **Unknown (what a theorem could constrain):** existence; the automorphism group; independence and chromatic
  numbers; p-ranks; critical group structure; counts of induced subgraphs not fixed by the parameters.
