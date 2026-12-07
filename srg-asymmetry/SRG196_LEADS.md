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

## 3. Automorphisms of order 13 reduce to 5 codes (proved reduction; computation running)

- **Why the reduction holds.** Since 196 ≡ 1 (mod 13), an automorphism of order 13 fixes a vertex x and cycles the
  13 lines through x, so x is its only fixed vertex. The local code is then shift-invariant, and
  F₂[x]/(x¹³ − 1) = F₂ × F₄₀₉₆. Lead 0 forces the span into L ⊕ constants, where L is one of 65 totally isotropic
  F₄₀₉₆-lines.
- **Cases.** Up to equivalence these form 5 classes, whose codes have 5070, 5070, 715, 5304 and 5408 weight-9 words.
- **The test.** Each class is an integer program: choose 12 shift-orbits of weight-9 words with the GDD counts (36
  per point; 8 per pair of points on different lines). If all 5 are infeasible, no diamond-free srg(196,39,2,9)
  has an automorphism of order 13. A feasible class would give a symmetric local structure.
- **Script.** `scripts/srg196_order13.py` (to be added with the result).

## 4. The design branch is an antipodal distance-regular cover (proved)

Without prisms (n₄ = 0), the line graph is an antipodal distance-regular 13-cover of K₄₉:
- intersection array {48,36,1;1,3,48};
- spectrum 48¹ 12¹⁴⁷ (−1)⁴⁸ (−4)⁴⁴¹;
- the antipodal fibres are the 49 U-set classes, and the 196 points are Delsarte 13-cliques.

Conversely, a distance-regular line graph forces n₄ = 0.

- **Krein parameters.** Checked: none vanish except those forced by antipodality.
- **Open.** The status of the (49,13,3)-cover in the literature is not established. A citation to a 2026 paper
  on covers could not be verified.

## Other tools seen in the September–December 2026 arXiv skim

- **Lattice completion with an undetermined discriminant:**
  - Höhn's saturation argument (arXiv:2609.25086), and Siegel–Weil coefficient saturation (arXiv:2609.27550).
  - Kubischta's 13-elementary gluing (arXiv:2611.07138).
- **Design branch codes.** Harada's integer-lift method (arXiv:2611.17678) excludes low-weight 0/1 words in the
  ternary code. Then use the ternary self-dual [52,26] code with Gleason's theorem.
- **Determinant congruences** (arXiv:2610.30809). No 9 blocks of the GDD differ pairwise in an odd number of
  lines. This is derived, not yet checked.
