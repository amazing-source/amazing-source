# Reading notes: P. J. Cameron, *Partial quadrangles*, Quart. J. Math. Oxford (2) 26 (1975) 61–73

Received 4 October 1973; written at Merton College, Oxford. Read in full from the ISTEX copy, 1 December 2026.
Every proof below was checked line by line. Computations: `scripts/cameron_pq_checks.py` and
`scripts/pq_landscape.py`.

**Notation.** Cameron writes PQ(r, k, t): r lines per point, k points per line, t common neighbours of two
non-collinear points (r, k ≥ 2, t ≥ 1). In modern notation this is PQ(s, t′, μ) = (k − 1, r − 1, t). The point
graph is srg(v, r(k − 1), k − 2, t) with v = 1 + r(k − 1) + r(r − 1)(k − 1)²/t.
- The 99-graph is PQ(7, 3, 2).
- The Moore graphs are PQ(r, 2, 1).
- Generalized quadrangles are exactly the case t = r.

## Section by section

**§1. Definition and remarks.** The axioms are: (i) r lines per point and k points per line; (ii a) two points
lie on at most one line; (ii b) three pairwise collinear points are collinear; (iii) two non-collinear points
have exactly t common neighbours.
- *Remark 2* defines *partial 2n-gons*: no ordinary m-gon for 2 ≤ m ≤ 2n − 1, and two points at distance n are
  joined by exactly t paths of length n. Generalized 2n-gons are the case r = t, and Moore graphs of diameter n
  are the case k = 2, t = 1.
- Citing Feit–Higman, Bannai–Ito, Damerell and Hoffman–Singleton, Cameron suggests that for large n the only
  partial 2n-gons may be the ordinary 2n-gon and (2n + 1)-gon.

**Theorem 1 (inequality).** Fix two non-collinear points p, q. Let p₁, …, p_α be the points collinear with
neither, and let xᵢ be the number of points collinear with p, q and pᵢ. Counting gives
- Σ1 = α = r(r − 1)(k − 1)²/t − 1 − r(k − 1) + t,
- Σxᵢ = β = t(k − 1)(r − 2),
- Σxᵢ(xᵢ − 1) = t(t − 1)(t − 2).

Cauchy–Schwarz (β² ≤ αγ, with γ = Σxᵢ²) gives the inequality. Equality holds iff every triple of pairwise
non-collinear points has the same number of common neighbours, and then that number is
1 + (t − 1)(t − 2)/((k − 1)(r − 2)).
- *Check.* Every count is right. Two facts carry it: a common neighbour z of p and q has exactly (r − 2)(k − 1)
  neighbours collinear with neither p nor q, by axiom (ii b); and two common neighbours of p and q are
  non-collinear, with t − 2 further common neighbours that are pᵢ's.
- *Corollary (r = t).* Higman's inequality r − 1 ≤ (k − 1)² (that is, t′ ≤ s²) holds for generalized
  quadrangles, with equality iff triples of pairwise non-collinear points have exactly k common neighbours.
  The examples are GQ(q, q²) on the elliptic quadric Q⁻(5, q). Deleting a point together with its collinear
  points leaves a PQ(r, k − 1, r − k): this is the point-perp deletion construction.
- Cameron proposes an extra "transversal" axiom for the equality case. In the added note, Thas shows it forces
  r − 1 to be a prime power and the quadrangle to be unique, and Cameron verifies the axiom for r = 4, k = 10.

**Theorem 2.** The point graph of a PQ is strongly regular and contains no induced K₄ minus an edge (no
"diamond"). Conversely, every diamond-free strongly regular graph with μ > 0 is a PQ, with the cliques as lines;
every strongly regular graph with λ ≤ 1 is one. The eigenvalue equation is written down, but the multiplicity
conditions "will not be done here".

**Theorem 3 (Fisher-type).** A PQ that is not a generalized quadrangle has at least as many lines as points, with
equality iff its dual is also a PQ.
- *Check.* MMᵀ = rI + A. Fewer lines than points would make −r an eigenvalue of A, which forces (r − 1)(r − t) = 0.
- In the equality case B = MᵀM − kI has the spectrum of A and the same quadratic equation, so it is strongly
  regular. The dual is diamond-free because three pairwise meeting lines must be concurrent, by (ii b). Correct.
- *Corollary.* The dual of a PQ is a PQ iff r = t or r = k.
- Cameron: "An example of a PQ whose dual is also a PQ but which is not a generalised quadrangle is provided by the
  ordinary pentagon. I do not know any other examples."

**§3, Theorem 4 (triangle-free, k = 2, with 2 ≠ r ≠ t).**
- The statement: r = st + s² + t for an integer s ≥ 1, with t | s²(s² − 1), (t + 2s) | s(s + 1)(s + 2)(s + 3)
  and t ≤ s(s + 1). Hence r ≥ ½(3t + 1 + (t − 1)√(4t + 1)).
- *Check.* f₁ − f₂ = ±r(r + t − 3)/√(t² − 4t + 4r) with t² − 4t + 4r = (t + 2s)². Substituting t ≡ −2s modulo
  t + 2s gives the second divisibility; t | r(r − 1) gives the first. The bound follows from Theorem 1 by putting
  t = u(u + 1), which gives (s − u)(u² + 2u + s) ≥ 0.
- For t = 1 this is Hoffman–Singleton: 2s + 1 | 15.
- *Typo.* The proof says "the second divisibility condition comes from … f₁ − f₂ … the second from … r(r − 1)/t";
  the latter should be "the first". The parity condition f₁ − f₂ ≡ f₁ + f₂ (mod 2) is stated but not written out.

**Theorem 5 (equality for k = 2).** For a PQ(r, 2, t) with 2 < t < r and a point p, the following are equivalent:
(i) the design D(Γ, p) of neighbours against non-neighbours is a 3-design; (ii) it is quasi-symmetric; (iii) the
second subconstituent is strongly regular; (iv) r = ½(3t + 1 + (t − 1)√(4t + 1)).
- Then r = s(s² + 3s + 1) and t = s(s + 1). The second subconstituent, and its part outside an adjacent point's
  neighbourhood, are again PQs, with parameters (s²(s + 2), 2, s²) and (s(s² + s − 1), 2, s(s − 1)).
- *Check.* (i) ⟺ (ii) is a design-theory result. (i) means D(Γ, p) extends a symmetric design, and Cameron's own
  classification of extendable symmetric designs leaves four cases. The Hadamard case, (111, 11, 1) and
  (495, 39, 3) are excluded by the form r = st + s² + t (no integral s). The remaining equivalences are correct.
- Members: s = 1 gives (16, 5, 0, 2), the folded 5-cube, with Petersen as second subconstituent. s = 2 gives
  Higman–Sims (100, 22, 0, 6), with the M22 graph (77) and Gewirtz (56) inside. s = 3 is (324, 57, 0, 12), later
  proved not to exist (Gavrilyuk–Makhnev; Kaski–Östergård). s = 4 is (784, 116, 0, 20), which is still open:
  Makhnev's proof is flagged as wrong in Brouwer–Van Maldeghem.
- Noda's characterisation is strengthened, and there is a corollary on extending duals of symmetric designs.
- In later language this is the λ = 0 member of the g = k family: the negative eigenvalue has multiplicity equal
  to the valency (PQ_NONEXISTENCE §5). Its λ = 1 and λ = 2 analogues were settled by Bondarenko–Radchenko and
  Mohammadian–Tayfeh-Rezaie. For λ = 0 there are no lines of size ≥ 3, so there is no local reflection to
  extend, and their method has nothing to work with.

**§4, Theorem 6 (linear representations).**
- (i) A set S ⊆ PG(d − 1, q) represents a PQ(r, q, t) iff S is an r-cap and every point outside S lies on r − t
  tangents, equivalently on t/2 secants.
- (ii) The representation is a generalized quadrangle iff d = 2 with |S| = 2, or d = 3 with q even and S a
  hyperoval, or q = 2 with S the complement of a hyperplane.
- *Check.* Each secant through an outside direction gives exactly two common neighbours. The d = 4 case dies on
  (q + 2) | (q² + q + 2). Correct.
- Examples are Hill's caps: the elliptic quadric in PG(3, q); the 11-cap in PG(4, 3), with group M₁₁, which gives
  the 243-vertex graph; and the 56-cap in PG(5, 3), with group PSL(3, 4), which gives the 729-vertex graph.

**Problems stated at the end.**
- (a) Classify linear representations along Hill's lines, using Delsarte's duality for graphs with a transitive
  abelian group; Cameron calls this "feasible".
- (b) "Another problem which remains unsolved is that of finding an intrinsic characterisation of partial
  quadrangles which have linear representations."

**Errors found.** No mathematical errors; one typo (Theorem 4's proof). The paper is correct throughout.

## Where each thread stands, and what we added

1. **The multiplicity conditions for general k**, left undone in §2. They are now done: for fixed
   (λ, μ) = (k − 2, t), r − s′ must divide a constant N(λ, μ) (PARTIAL_QUADRANGLES.md §2). This generalises
   Theorem 4, which is the case λ = 0. The values include N(0, 1) = 15 (Theorem 4 with t = 1), N(1, 2) = 63
   (the 99-graph family) and N(1, 4) = 91. N = 0 marks the infinite families.
2. **Theorem 1 against the Krein conditions.**
   - Over 47 880 real parameter triples it coincides with the second Krein condition, except for 49 non-integral
     triples where it is stronger.
   - On all 1598 feasible non-generalized-quadrangle parameter sets with r < 400 and k < 60 it excludes nothing
     that integrality, Krein and the absolute bound allow.
   - So its lasting content is the equality case: triple regularity on 3-cocliques. That became the theory of
     vanishing Krein parameters (Cameron–Goethals–Seidel 1978).
   - For the 99-graph, PQ(7, 3, 2): (t − 1)(t − 2) = 0, so three pairwise non-adjacent vertices have at most one
     common neighbour. The average is 20/71, far from the equality case.
3. **Cameron's question after Theorem 3** (PQs with r = k other than the pentagon).
   - This is still open as far as we know, and parameter conditions do not settle it. Besides the pentagon,
     these r = k ≤ 3000 pass integrality, Krein and the absolute bound: (13, 13, 3), (121, 121, 4),
     (157, 157, 27), (235, 235, 40), (301, 301, 126), (666, 666, 210), (715, 715, 120), (745, 745, 360) and
     (2961, 2961, 75).
   - The smallest open candidate is srg(7645, 156, 11, 3), a PQ with a square incidence matrix.
   - Det(kI + A) is a perfect square there, so the next filter is a Bruck–Ryser–Chowla condition: rational
     equivalence of kI + A with the identity form.
4. **Classification of linear representations** (problem a). Solved at the level of parameters (PQ_NONEXISTENCE
   §5, from Calderbank–Kantor's account).
   - Calderbank (1982) reduced it to y² = 4q^{a/2} + 4q + 1, and Tzanakis–Wolfskill (1987) solved that equation.
   - Besides grids, hyperoval GQs and the ovoid graphs on q⁴ points, the list is: the 11-cap and 56-cap over F₃
     (243 and 729 points), the 78-cap over F₄ (4096), and possibly a 430-cap in PG(6,4). The 430-cap is the
     one open case.
5. **Intrinsic characterisation of linear representations** (problem b). Open in general. It is solved in one
   family: the partial quadrangles whose valency equals a multiplicity (g = k), which is exactly Calderbank's
   case (5).
   - Bondarenko–Radchenko (2013) prove that every such graph with λ = 1 is linear.
   - Mohammadian–Tayfeh-Rezaie do λ = 2 under an extra hypothesis.
   - The intrinsic property is that local reflections (or rotations) at each point are automorphisms
     (PQ_NONEXISTENCE §3–§5).
   - Necessary conditions: v = qⁿ, and r − s′ is a power of the characteristic (Delsarte).
   - The template rule in PARTIAL_QUADRANGLES.md §4 is the empirical answer in range. Every known PQ with lines of
     ≥ 3 points is a generalized quadrangle, derived from one, or a linear representation, and every open
     parameter set in range is none of these.
   - A structural characterisation would need a parallelism or closure axiom, which is exactly the mechanism of
     FOUR_VERTEX §3.
6. **Partial 2n-gons** (Remark 2). Later work on Moore geometries (Fuglister; Damerell–Georgiacodis) addresses
   part of this; its current status is not checked here.

## Consequences for the 99-graph in Cameron's framework

- **No linear representation.** It is PQ(7, 3, 2), and a linear representation would need v = 99 = 3^d. More
  sharply, r − s′ = 7 would have to be a power of 3.
- **Not self-dual.** r = 7 ≠ k = 3 and t = 2 ≠ r, so by Theorem 3 it has 231 > 99 lines, and its dual is not a
  PQ.
- **Theorem 1 is far from equality,** so the triple-regularity mechanism of Theorem 5 does not apply.
