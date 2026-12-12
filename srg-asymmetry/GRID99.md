# Can a Conway 99-graph contain an induced 3×3 grid?

Working note, started 12 December 2026. The goal is to settle the single-grid question (map `OPEN.md` O2;
`state/round1/grid.md`), either by proof or by a complete search. It builds on the record's round-1 grid
explorer:
- **R1:** the reformulation as a 90-point completion;
- **R2:** the 2-factors of each class;
- **R4:** the pair-level Gram test;
- **T:** no closed layer.

## 1. Setting (all forced, record R1–R2)

Fix a grid S with points s = (row, col).
- **Classes.** C_s is the 10 outside neighbours of s. Every one of the 90 outside points touches S exactly
  once (S is a perfect code). C_s splits into 5 **mate pairs**: the transverse triangles {s, a, a′}.
- **Rook-adjacent classes** (s, t in the same row or column) are joined by a perfect matching P_st.
- **Non-adjacent classes** are joined by a 2-regular bipartite graph that meets each mate pair at most once.
- **Inside a class** the only edges are the mate edges.
- **Common neighbours** among the 90 points: 1 for adjacent pairs, 2 for non-adjacent pairs. The grid
  supplies one common neighbour exactly when both points lie in the same class.

## 2. New, by hand

**Lemma A (a pair carried around a grid line comes back unflipped and closes a grid).**
- **Hypothesis.** Let (s, t, u) be a grid line and {a, a′} a pair at s. Suppose P_st maps it onto a pair
  {b, b′}, P_tu maps that onto a pair {c, c′}, and P_su maps {a, a′} onto {c, c′}.
- **The flipped case is impossible.** If P_tu(P_st(a)) = c but P_su(a) = c′, then a and b′ are non-adjacent
  with three common neighbours a′, b and c′. This breaks μ = 2.
- **So the trip is unflipped,** and the 9 points ℓ ∪ {a, b, c} ∪ {a′, b′, c′} induce a 3×3 grid sharing ℓ
  with S.
- **Consequence.** The extra grids on a grid line ℓ correspond one-to-one to the pairs carried around ℓ as
  pairs. d(ℓ) = 6 means all 5 pairs make the trip, and a row and a column of S can't both do that (six-grid
  lines are disjoint, by the grid note).

This generalises step 1 of the record's closed-layer proof T, which was stated only inside a closed layer.

**Lemma B (a matching that maps a pair to a pair is a prism).** For rook-adjacent s, t, P_st maps {a, a′}
onto a pair {b, b′} exactly when {s, a, a′} and {t, b, b′} form a prism with rungs st, ab and a′b′. The
square a–b–b′–a′ has opposite tips s and t, and those are adjacent.

**Covering picture.**
- The 180 matching edges make the 90 outside points a **10-sheeted covering graph of the 3×3 rook graph**:
  each point has exactly one partner in each of the 4 rook-adjacent classes.
- In the regime Q2, where every matching maps pairs to pairs, the mate involution commutes with the cover.
  The 45 pairs then form a 5-sheeted cover.
- By T, that cover has no 1-sheeted component. So it is connected, or splits into pieces of 3 and 2 sheets.
- Q2 forces at least 90 prisms beyond the grid's own 6 (Lemma B), well within the cap of 852.

**A negative check.** For a 2-sheeted component D, apply the identity ‖Hv‖² + vᵀHv = 12‖v‖² to
v = 3χ_D − 2χ_{D^c}. It holds with equality at the tight-set extreme, so linear algebra alone cannot kill
it. That needs a common-neighbour argument, as in T.

## 3. Complete search (`scripts/grid/gridsat.py`)

**Model.** It encodes exactly the structure of Section 1:
- 3,600 edge variables between classes;
- the degree pattern 1/1/2 and the mate-pair restriction;
- the common-neighbour rule for all 4,005 pairs of outside points, via product variables and exact unary
  counters.

That is 1,725,115 variables and 5,171,398 clauses.

**Symmetry breaking.** Every class except the root is labelled canonically along a spanning tree of
rook-adjacent classes: the first point of the parent that hits a new pair hits that pair's even point, and
pairs are hit in order. This is sound, because a solution can be relabelled top-down and relabelling a
class preserves its pairs. What remains is the root class's group of order 3,840 and the grid's group of
order 72.

**Sanity checks.**
- With only the degrees encoded: SAT.
- With the degrees plus the same-class rule (R2): SAT in 4 s. The extracted structure passes a direct check:
  every outside point has 14 neighbours, and there are 0 violations of the same-class rule.

A SAT answer on the full model is self-certifying: the 99-vertex graph is rebuilt and checked against
A² + A − 12I = 2J. An UNSAT answer would need a proof certificate and an encoding audit before being
believed.

**Runs** (cap 4 hours each, launched 01:47 UTC, 12 Dec 2026):

| Run | Question | Solver |
|---|---|---|
| full | can a grid exist at all? | CaDiCaL 3.0.0 and Kissat 4.0.4 |
| q2 | can all 18 matchings map pairs to pairs? (record Q2) | CaDiCaL 3.0.0 |
| line2 | can two grids share a line? (pair 0 at (0,0) carried around row 0) | CaDiCaL 3.0.0 |
| line2b | line2 plus the forced two-grid structure of §4 (cells, Z-counts) | CaDiCaL 3.0.0 |
| anchor | full model with the star at grid point 0 fixed to a given 2-factorization | CaDiCaL 3.0.0 |

Payoff of line2 alone: if no two grids share a line, the 6 lines of each grid are private to it, so
6G ≤ 231 and G ≤ 38.

**Incident.** In the first attempt the solvers ignored the time cap: PySAT's CaDiCaL does not support
`interrupt()`. Those runs were stopped. The runs above use conflict budgets of 2·10⁶ per chunk and log
after each chunk.

## 4. More structure, by hand (12 Dec, second session)

**Far structure = 6 transversals, with a duality.**
- The 18 non-adjacent pairs of grid points split into the 6 transversals {s, t, u} (pairwise non-adjacent
  triples, one per permutation). Each far 2-regular graph B_st belongs to exactly one transversal.
- For far s, t: the points y of C_t correspond to the edges e_y of the 2-factor F_{s,t} on C_s (record R2).
  Then F_{t,s} is the line graph of F_{s,t} under y ↦ e_y. The mate pairs of C_t are pairs of *disjoint*
  F_{s,t}-edges: mates sharing a neighbour a in C_s would put the edge between them in two triangles.

**Two grids S, S′ sharing a line ℓ (continuing §2).**
- The partition {ℓ, S∖ℓ, S′∖ℓ, Z, far} is equitable. Its quotient, with S∖ℓ and S′∖ℓ merged, has rows
  ℓ (2, 4, 8, 0), S∪S′∖ℓ (1, 3, 0, 10), Z (1, 0, 3, 10), far (0, 2, 4, 8).
- It carries two integral eigenvectors:
  - g = χ_{S∖ℓ} − χ_{S′∖ℓ}, eigenvalue 3;
  - ψ = 4 on ℓ, −2 on (S Δ S′) ∪ Z, 1 on the far points, eigenvalue −4.
- Applied to ψ, the identity ‖Nᵀψ‖² = 3‖ψ‖² (N is the point-line incidence matrix) only reproduces the
  edge counts. No contradiction.

**Three grids on one line.** No far point is adjacent to the column-j points of all three grids: it would
have three common neighbours with p_j. Hence exactly 24 of the 60 far points see three different columns.
No contradiction.

**Q2 (every rook matching maps pairs to pairs).**
- *Square bound.* Let O be an orbit of length k of the pair holonomy around a grid square. Testing
  f = χ_O − (k/5)χ_X on the four classes X of the square gives ⟨f,Hf⟩ ≤ 3‖f‖². So O has at most 8k²/5 edges
  across the two diagonals. A fixed pair (k = 1) has total diagonal contact ≤ 1.
- *Split 3 + 2.* Let D be the 2-sheeted part and D′ the 3-sheeted part. Let k_x be the number of far
  neighbours of x ∈ D inside D, and m_y the number of far neighbours of y ∈ D′ inside D. The function
  φ = 2 − k_x on D, 4 − m_y on D′, 0 on S, is a (−4)-eigenvector of A: it is 7/5 times the (−4)-part of
  3χ_D − 2χ_{D′}. It vanishes exactly when S ∪ D is tight (36 far edges inside D). So the 3 + 2 split
  leaves only two cases: a tight 45-set, which needs a T-type argument, or an integral (−4)-eigenvector of
  this shape. Neither was closed.

## 5. Results of the searches

**Full model.** No verdict.
- All four runs (full on CaDiCaL and Kissat, q2, line2) ran at about 830 conflicts/s, with about
  6,600 propagations per conflict.
- After about an hour, a container restart killed them, as it did the first attempt.
- The two-grid run with the §4 helper constraints (line2b) was no faster.

**Split by the star at one grid point.** Every grid fixes, at each grid point s, a 2-factorization of CP(5)
on C_s into the four far classes (R2). Counted exactly (`scripts/grid/cnt.cpp`):
- 89,000 2-factors of CP(5);
- 1,962,347,616 unordered 2-factorizations;
- so at least 511,028 cases up to the 3,840 relabellings of C_s (Burnside lower bound), before the factor 3
  for which pairs of factors are diagonal.

One case, fixed in the model (`gridsat.py anchor`), ran at about 600 conflicts/s and was unresolved after
7 minutes. The split is not feasible here.

**Transversal spectral test.**
- *The test.* H restricted to the three classes of a transversal is 5-regular on 30 points. On functions with
  zero sum on each class, its eigenvalues must lie in [−4, 3], because this is a compression of H on U.
- *Measurement* (`scripts/grid/transv2.py`): 60 locally valid random transversals were generated, meaning
  they satisfy the pair rule, have no 4-cycles, and respect the common-neighbour bounds inside the 30
  points.
  - 19 of the 60 pass.
  - The top eigenvalue has median 3.05 and range [2.78, 3.26].
- The local rules alone already push the spectrum to the boundary. The test is passable, so it is not a
  pruning tool.

**Verdict.** The single-grid question is not settled.
- *Hand side.* Every linear, spectral and tight-set identity tried is consistent (R1–R5, §2, §4). Only
  sub-configurations were killed: the flipped return (Lemma A), closed layers (T), and pure regime (R5).
- *Search side.* Any complete search must get past the record's ≥ 1.4·10⁸ inequivalent frames around one
  grid line (M1). None of the cuts available prunes them strongly:
  - pair-level Gram (R4);
  - the transversal test;
  - tightness of sub-configurations.
- At the measured rates this is months of CPU time, not hours.

What would reopen the question: a lemma that kills most frames of a grid line, or a forced tight set
containing the grid, to which the closed-layer argument T applies.
