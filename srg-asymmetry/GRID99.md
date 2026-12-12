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

Payoff of line2 alone: if no two grids share a line, the 6 lines of each grid are private to it, so
6G ≤ 231 and G ≤ 38.

**Incident.** In the first attempt the solvers ignored the time cap: PySAT's CaDiCaL does not support
`interrupt()`. Those runs were stopped. The runs above use conflict budgets of 2·10⁶ per chunk and log
after each chunk.

## 4. Results

Pending.
