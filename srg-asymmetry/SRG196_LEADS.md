# srg(196,39,2,9) diamond-free: leads worth keeping

Status as of 2026-12-07. Background and proofs are in [SRG196_OBJECT.md](SRG196_OBJECT.md) and
[PQ_NONEXISTENCE.md](PQ_NONEXISTENCE.md) §8.1.

Each lead says what is proved, what is computed, and what is still open.

## 0. The rank condition (native to this graph; proved)

At a vertex x, give each non-neighbour u its incidence vector t_u ∈ F₄¹³: the support is the 9 lines through x it
meets, and the entry says which point. Let D_uw count the lines where u and w see different points.

- **Statement.** The residual Gram matrix M has rank 9 and M ≡ J − C − L (mod 4), so rank₂[1 + D_uw] ≤ 9. Since
  [1 + D] = J + S with S alternating and rank(J + S) ∈ {rank S, rank S + 1}, this is equivalent to the F₂-span of
  the t_u having symplectic rank ≤ 8, and dimension ≤ 17.
- **Pauli form.** Label the three points of each line X, Y, Z. Then the 156 weight-9 Paulis on 13 qubits generate a
  group with at most 4 gauge qubits.
- **Strength.** Computed: three exact local structures (all counts correct, found by integer programming) have
  rank₂[1 + D] = 27, so the condition excludes them.
- **Open.** Does any local structure satisfy it? The F₄ quadratic-residue code [13,7] has rank 3, but an integer
  program for a GDD inside it timed out at 25 minutes, and no shift × scalar invariant one exists.

## 1. Multipoint spherical semidefinite bounds (best new test)

- **Papers.** Liao–Yu, arXiv:2609.37901, and Liao–Wang–Yu–Cai, arXiv:2610.20259 (public code:
  github.com/SelenaJXWANG/srg-gegenbauer-counting). Gegenbauer positivity at reference configurations, plus SRG
  counting identities, give an SDP whose dual is rounded to an exact rational certificate. It has excluded 10 SRG
  parameter sets with least eigenvalue −3.
- **Fact (checked numerically).** In E₋₁₀ (dimension 48, cosines 3/52 and −10/39), 196 is exactly the 2-point
  linear-programming bound. So any multipoint bound below 196 excludes every srg(196,39,2,9), not just the
  diamond-free ones.
- **3-point level.** Two independent exact computations, degrees up to 40, give no bound below 196.
- **4-point level.** This is the first level that can bite. For the diamond-free case every 4-vertex count is
  fixed, so it is a finite PSD check with no free parameters. At 5–6 points, forbidding the diamond pattern brings
  in the line structure.
- **Caveat.** Their successes had v/d ≥ 10; here v/d ≈ 4.1. The residual configuration at a vertex has 156 points
  in dimension 9, so v/d ≈ 17, and is a possible second target.

## 2. Quantum-code translation of the local structure

Under the trace-Hermitian ↔ symplectic dictionary, the local incidence is a set of 13-qubit Paulis with fixed
2-qubit statistics:

- each a⊗b with a, b ∈ {X, Y, Z} occurs 8 times on any two lines;
- a⊗I occurs 12 times, and I⊗I occurs 12 times.

The tools that apply:
- **Geometric model.** Ball–Günay–Simoens–Vilar, arXiv:2611.05489: 13 lines in PG(m−1, 2) with m ≤ 17, and lead 0
  becomes a rank bound on the sum of their Plücker vectors.
- **Cyclic additive codes** (arXiv:2610.36700, 2611.30654).
- **Certified SAT classification** (arXiv:2610.26465, with DRAT proofs and Lean checks).

Target: classify every local structure satisfying lead 0, then test each against the remaining local equations
(SRG196_OBJECT.md §7).

## 3. Automorphisms: only orders 2, 3 and fixed-point-free 7 survive (proved)

- **Result.** Every automorphism of prime order p has p ∈ {2, 3, 7}, and those of order 7 fix no vertex. Proof
  in PQ_NONEXISTENCE.md §8.1 item 9; checks in `scripts/srg196_automorphisms.py`.
- **How it was found.** The rank condition (lead 0) reduced order 13 to 5 cyclic codes, and one integer program
  came back feasible. But its solution repeated a block, which the residual lattice forbids.
  - Pushing the lattice further settled the case outright. The residual Gram M at a fixed vertex is a rank-9
    rational module of the stabiliser, so an element of order 13 acts trivially on it.
  - Then M = 3 along each orbit, which contradicts pigeonhole.
  - The same Gram matrix, through orbit sums χ_Oᵀ M χ_O ≥ 0 and divisibility of 156, excludes 5, 11 and
    order 7 with a fixed point.
- **New: no group of order 21 of Frobenius type (proved; `scripts/srg196_f21.py`).** No element of order 3
  normalises an element g of order 7 while acting on it as g ↦ g².
  - *Where the idea came from.* The symmetric conference matrix of order 86 (arXiv:2610.08893) was built by
    imposing a group of order 21 with 7×7 circulant blocks. That is exactly the symmetry our theorem leaves open.
  - *An exact solver run (CP-SAT, 882 edge variables) did not finish,* but the structure settles the question
    instead:
    - The 28 orbit sums of g are integer vectors in a 6-dimensional space: norms 16 and 30, all products
      ≡ 2 (mod 7), a tight frame.
    - The element of order 3 rotates this space. In every case either a square-class argument kills it, or three
      vectors are forced into a plane, or the Eisenstein-integer shape of the products fixes everything and an
      exhaustive search of the remaining 4-dimensional part finds nothing.
- **What is left.**
  - *Order 7 without fixed points*, with no normalising element of order 3 acting as g ↦ g². That covers g alone,
    the dihedral group D₇ and cyclic Z₂₁. There are 21 heptagon orbits, 7 coclique orbits and orbit-matrix
    spectrum 39¹ 3²¹ (−10)⁶. The orbit sums give the same 6-dimensional integral tight frame (28 vectors) as
    above. Classifying that frame is the next step.
  - *Orders 2 and 3.* There, points on a fixed line can move, so the counting needs more cases.
- **Why it matters.** Any construction must be nearly asymmetric (a {2,3,7}-group). Nonexistence must be proved
  without symmetry assumptions, by global or lattice arguments.

## 4. The design branch is an antipodal distance-regular cover (proved)

Without prisms (n₄ = 0), the line graph is an antipodal distance-regular 13-cover of K₄₉:
- intersection array {48,36,1;1,3,48};
- spectrum 48¹ 12¹⁴⁷ (−1)⁴⁸ (−4)⁴⁴¹;
- the antipodal fibres are the 49 U-set classes, and the 196 points are Delsarte 13-cliques.

Conversely, a distance-regular line graph forces n₄ = 0.

- **Krein parameters.** Checked: none vanish except those forced by antipodality.
- **Open.** The status of the (49,13,3)-cover in the literature is not established. A citation to a 2026 paper
  on covers could not be verified.

## The September–December 2026 arXiv reading (all 130,340 papers)

- **Method** (tools in [corpus/](corpus/README.md)).
  - Every paper from 1 September to 7 December 2026 was downloaded with its abstract.
  - All 23,730 titles in the relevant categories were read.
  - Every abstract was searched for 60 notions native to this graph or to a method that could act on it. 927
    papers match one notion and 99 match two or more (`corpus/reading_list.tsv`).
  - About 50 of the closest abstracts were read in full. An embedding map of all papers (600 topics, 45 probes)
    was used as a cross-check.
- **Result.** No paper in the window treats srg(196,39,2,9), PQ(3,12,9) or partial quadrangles with these
  parameters. Nothing found settles the problem.
- **The one lead acted on.** arXiv:2610.08893 (conference matrix of order 86 from a group of order 21) led to the
  Frobenius order-21 theorem in §3.
- **Worth knowing, not directly usable:**
  - arXiv:2610.21724: graphs with three eigenvalues built from group divisible designs, with a 156-vertex example
    from a generalised quadrangle. Our local structure is a GDD, but their constructions are different.
  - arXiv:2611.17855: signing a biplane is written as an affine system over F₂, then settled exhaustively for
    4 ≤ s ≤ 14. This is the same style as the rank condition (§0).
  - arXiv:2609.36725: discriminant groups and Gauss sums rule out tight spherical 5-designs. Same family as the
    lattice-completion tools below; applies to Λ_Γ (even, rank 48).
  - arXiv:2610.05420, 2611.07407: double covers of strongly regular graphs through 4-class schemes. Our design
    branch is a cover of K₄₉, not of an SRG.
  - arXiv:2611.41200, 2612.00830, 2612.03094: LP bounds and classifications for spherical designs. Not applicable
    at our sizes; the residual configuration (156 points in S⁸) is far from tight.

## Other tools seen in the September–December 2026 arXiv skim

- **Lattice completion with an undetermined discriminant:**
  - Höhn's saturation argument (arXiv:2609.25086), and Siegel–Weil coefficient saturation (arXiv:2609.27550).
  - Kubischta's 13-elementary gluing (arXiv:2611.07138).
- **Design branch codes.** Harada's integer-lift method (arXiv:2611.17678) excludes low-weight 0/1 words in the
  ternary code. Then use the ternary self-dual [52,26] code with Gleason's theorem.
- **Determinant congruences** (arXiv:2610.30809). No 9 blocks of the GDD differ pairwise in an odd number of
  lines. This is derived, not yet checked.
