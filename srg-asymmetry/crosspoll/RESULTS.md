# Round 1 results (7 December 2026)

## What went through the engine

| Stage | Count |
|---|---|
| Papers reduced from full text (Sep to Nov 2026; larger files still downloading) | 83,696 at the time of the run |
| Object types found in the corpus (`heads.py`) | 3,491 |
| Statements about a type the graph can be (`marks.tsv`) | 15,411 |
| Set aside: garbled 5,100; known quantities only 6,527; assumption fails 486; asymptotic 641 | |
| Kept and ranked (`pull.py`) | 2,698 |
| Statements screened by hand-checked batches (`SCREEN.md`) | 584 |
| Nonexistence results about finite objects, any field (`routes.py`) | 521, all screened for transfer |

## Statement screening

| Batch | Statements | HOLDS (automatic) | NEW | CONTRA |
|---|---|---|---|---|
| pilot | 85 | 7 | 1 weak conditional (2609.37219: a property of the independence complex passes to G minus a closed neighbourhood) | 0 |
| b02 | 131 | 6 | 0 | 0 |
| b10 | 123 | 6 | 0 | 0 |
| b11 | 123 | 1 | 0 | 0 |
| b12 | 122 | 4 | 0 | 0 |
| total | 584 | 24 | 1 weak | 0 |

Theorems that hold automatically say nothing new: the parameters already force them. Statements checked by hand
and closed:

- 2610.22082: the Lefschetz formula on the independence complex only gives a congruence between unknown numbers.
- 2611.22993: lifting to an abelian cover says nothing about the graph itself.
- The quantum weight-enumerator family: the graph state has distance at most 15, far below the linear-programming
  bound of about 34 for 99 qubits, so those bounds cannot bite.

## Route screening (521 nonexistence results)

512 do not transfer: they need a symmetric design, a difference set, a group action or a field size the graph
lacks, or they repeat a test already known to pass. 9 were marked "maybe"; my verdicts:

| Paper | Technique | Verdict |
|---|---|---|
| **2609.37901** (multipoint spherical SDP bounds; rules out srg(351,140,73,44), (550,162,75,36), (703,182,81,35), (1344,221,88,26)) | project the eigenspace two-distance set onto the orthogonal complement of 2 to 6 reference vertices; Gegenbauer kernels give PSD matrices; exact rational dual certificates | **transfers**. Only least eigenvalue -3 cases were treated; the 99-graph (least eigenvalue -4) was not |
| **2610.20259** (Gegenbauer positivity and SRG counting; rules out ten more parameter sets including (405,132,63,33)) | the same kernels, made linear in labelled induced-subgraph counts, plus the srg extension equations; SDP infeasibility certificate | **transfers**; same remark. Certificates and checker are public (repository named in the paper) |
| 2610.05420 | antipodal double covers | no: a cover that cannot exist says nothing about the graph |
| 2610.37894 | shadow and MacWilliams identities for graph-state codes | no: closed above (distance 15, bound 34) |
| 2611.24322 | finite-field lifting of Butson Hadamard projections | no: its link runs from Butson matrices to graphs. The lattice idea it suggests is the discriminant-group fact recorded in the brief |
| 2611.19255 | integer SDP on sporadic matrices | no concrete transfer |
| 2609.08319 | local structure to quasi-symmetric design | no: the local graph is 7K2, and the second subconstituent is in bijection with the 84 non-adjacent pairs of neighbours; no quasi-symmetric design is forced |
| 2611.17855 | regular antipodal planes, signed biplanes | no: those are (s+1)-regular bipartite graphs; the Levi graph of PQ(2,6,2) has degrees 7 and 3 |
| 2611.05489 | qudit graph-state codes | no: not a nonexistence argument for graphs |

## Prior work (checked 8 December 2026)

The owner's index of the earlier work (27 November) already holds route 1 and the order-10 program.
- The transferred method was reimplemented on the 99-graph on 19 October (item S034-74, "projected Gegenbauer
  positivity, Liao-Wang-Yu-Cai reimplemented"). References of 1 to 4 vertices, in both eigenspaces, up to
  degree 40, give no constraint on the prism count P. Vertices plus lines give only P ≤ 1151, which matches
  n3 ≥ 704.75, the line-Delsarte value found below. Order-9 flag blocks change nothing (S034-96).
- The order-10 program was solved exactly on 26–27 November (C6, P8: 42,430 types, 549 parameters, maximum
  P = 852.9231). The floating-point failure on the 243-vertex control was found on 19 October (S034-98: row
  scales up to 7e21).

So the sections from here to the end of the order-10 section repeat the record. They add only a second,
floating-point program for the order-10 maximum and an explicit statement that the prism-free face is
feasible at order 10. The route screen checked the arXiv corpus but not the project's own record. It must
check both.

## First rung of the transferred method, run exactly (`kpoint_fixed.py`)

For reference configurations where the parameters fix every pair count, the matrices of the method are exact
rational matrices, and one that is not positive semidefinite would prove nonexistence. For lambda = 1, mu = 2 there are four such
configurations, all derived by hand and checked against the edge total (693): a point; an edge; a line (its 3 points);
a non-edge pair. The non-edge pair also comes in a split version, with the one free count (0, 1 or 2) tried at every value.

- Checked on the two graphs of the family that exist, srg(9,4,1,2) and srg(243,22,1,2): both pass, as they must.
  (For the 9-vertex graph the split version rejects the count values 0 and 1, which that graph cannot have; its
  actual value 2 passes.)
- **srg(99,14,1,2) passes every configuration, in both eigenspaces (R^54 and R^44), for Gegenbauer degrees 1 to 60.**
  The two open members 6273 and 494019 pass too (degrees 1 to 24). So this rung does not rule the graph out.

## Second rung: every 3-vertex reference (`kpoint3.py`)

Reference sets of 3 vertices (all four types: triangle, path, edge plus a point, three independent points). Each
pair of outside vertices gives a 5-vertex configuration, with 8 adjacency profiles per outside vertex. The counts of 5-vertex
configurations come from the srg extension equations, solved exactly. **For lambda = 1, mu = 2 those equations
fix every 5-vertex count.** So this rung is also exact: one rational 8 x 8 matrix per reference type and degree,
decided by its principal minors.

- Control: srg(243,22,1,2) passes all 52 blocks (degrees 0 to 12, both eigenspaces), as it must.
- **srg(99,14,1,2) passes all 52 blocks in both eigenspaces.** Degrees 0 to 2 are singular, for structural reasons
  (the profile counts satisfy linear identities, and the point sets are 2-designs); degrees 3 and up are strictly
  positive. The margin at a 3-point independent reference is about 0.1% of the block scale at degrees 4 to 6, the
  thinnest of the four types.
- A first floating-point attempt put this through an SDP solver and reported the existing 243-vertex graph as
  infeasible. Cancellation in the entries caused that, and the control caught it; the exact version replaces it.

## Third rung: every 4-vertex reference (`kpoint4.py`)

Reference sets of 4 vertices (all nine allowed types), two outside vertices: 6-vertex configurations, 16 x 16
blocks. The extension equations leave **exactly one 6-vertex count free: the number of induced triangular prisms**
(two disjoint lines joined by a perfect matching). Everything else up to 6 vertices is fixed by the parameters.
Block entries are formed exactly, then scaled, and both eigenspaces go into one SDP (the same counts must satisfy
both).

- Control srg(243,22,1,2): feasible, as it must be.
- **srg(99,14,1,2): feasible.** 162 blocks (degrees 0 to 8, both eigenspaces), margin 0 within solver precision
  (SCS and Clarabel agree). Under this rung's conditions alone, the prism count can take its whole combinatorial
  range, 0 to 1,386 prisms (12 per line, the most the structure allows).
- This free count is not new to the repo: prisms = 1386 - n3/3, where n3 is the total twist of `TWIST99.md`. The
  counting work there is stronger than this rung: flag and spectral SDPs on 8-vertex counts give n3 >= 943, and
  nonnegativity of the 9-vertex counts gives n3 >= 1600, i.e. at most 852 prisms. Its upper end, n3 = 4158 (no prisms
  at all), has never been cut. So the right test of the transferred method is to add its blocks to that machinery
  (`scripts/gegen_blocks.py`).
- The method of 2609.37901 stops at this level (six points), so that paper's level of the method does not rule the
  graph out either. 2610.20259 goes one level further (counts through order 7).

## The method inside the repo's counting SDP (`scripts/gegen_blocks.py`)

The rungs above use only what the method itself supplies. The fair test adds its blocks to the strongest existing
machinery, the local-counting SDPs of `TWIST99.md`. For every root of 1 to M - 2 vertices, both eigenspaces and
degrees 1 to 6, `gegen_blocks.py` builds the projected Gegenbauer block over one-vertex extensions. Its entries are
fixed combinations of M-vertex counts, so the free counts of the existing parametrization become the SDP variables.
This contains the next rungs of the method (references of 5, 6 and, at order 9, 7 vertices).

Checks:
- Projection formulas against real eigenvectors of the 3x3 grid: maximum difference 9e-16 (`gegen_blocks.py check 2`).
- End to end (`test_gegen_blocks.py`): every block computed directly from the grid's eigenvectors (sum over
  labelled roots and pairs of outside vertices) equals the count-based block at the grid's true densities.
  66 blocks at order 8, relative difference 7e-15. Every configuration the code declares impossible (1198 types)
  is absent from the grid.

Results (total twist n3; prisms = 1386 - n3/3):

| graph | constraints | without Gegenbauer | with Gegenbauer |
|---|---|---|---|
| srg(99,14,1,2) | order 8: flag + spectral blocks; 1188 Gegenbauer blocks | 942.21 .. 4158 | 942.21 .. 4158 |
| srg(9,4,1,2), exists | same | 0 .. 0 | 0 .. 0 |
| srg(243,22,1,2), exists | same | 0 .. 26730 | 0 .. 26730 |
| srg(99,14,1,2) | order 9: all counts >= 0 + order-8 blocks; 3684 Gegenbauer blocks (roots up to 7 vertices) | 1599.23 .. 4158 | 1599.23 .. 4158 |
| srg(9,4,1,2) | same | 0 .. 0 | 0 .. 0 |
| srg(243,22,1,2) | same | 0 .. 26730 | 0 .. 26730 |

Nothing moves, at order 8 or at order 9. At order 8 a diagnostic confirms the blocks really were in the program
(1184 of 1188 not identically zero) and that at both optima of the SDP without them every block is already
positive semidefinite (smallest eigenvalue 0 up to rounding): they are satisfied automatically. At order 9 the
lower end is the exact value 20790/13 of `TWIST99.md` Theorem 4, which comes from positivity of the counts alone;
an earlier run with the order-9 standard and spectral blocks also gave [1599.23, 4158]. So for the 99-graph the
transferred method, at every level up to references of 7 vertices, is implied by what the counting machinery
already had. This fits the regime noted above: the method's successes (351, 405, ... vertices) sit close to the
absolute bound of their eigenspace, and the 99-graph sits far from it (99 points in dimension 44, bound 1034).

Two cheaper relatives were also checked, exactly, at every degree up to 80. The 231 line vectors (sum of the three
point vectors of a line) form a spherical code whose angle distribution is fixed by the prism count. In the -4
eigenspace (cosines 1/4, 0, -1/4, -1/2) only degree 3 bites: n3 >= 693, the known bound. Adding the point
vectors (a 2 x 2 positivity condition per degree) gives n3 >= 704.75. The 3-eigenspace gives nothing. Neither
touches the prism-free end n3 = 4158.

## One level up: the order-10 linear program (`scripts/order10_pdlp.py`, `TWIST99.md` §7)

Since the transferred method adds nothing the counting machinery lacks, the remaining question at this scale was
whether the machinery itself, one level up, cuts the prism-free end. Order 10 adds the 42,430 counts of 10-vertex
configurations and 244,306 identities among them. The answer is no:

| graph | order 9 | order 10 |
|---|---|---|
| srg(99,14,1,2) | 1599.23 .. 4158 | 1599.23 .. 4158 |
| srg(243,22,1,2), exists | 0 .. 26730 | 0 .. 26730 |

With every configuration that contains an induced prism set to zero, the 99-graph program is feasible, and every
count not forced to zero is strictly positive (each 10-vertex count at least 2.4e-5 of its upper bound). After a least-squares polish
every identity holds to about 1e-13. The repo's earlier order-10 scripts had reported the program infeasible even
for the 243-vertex graph, which exists. That was numerical: HiGHS drops matrix entries below 1e-9, and their
entries spanned 21 orders of magnitude. So nothing built from counts of configurations on at most 10 vertices,
with positivity, excludes a prism-free 99-graph. What remains needs a non-local ingredient.

## Round 2 of the route search

The download finished at 124,118 reduced papers. `routes.py` on the full corpus finds 584 papers with a
nonexistence result about a finite object, 63 of them new. All 63 were read. Most are stray "there is no ..."
sentences in physics, computer science and biology papers. The few about mathematical objects concern infinite tilings (no l2
eigenfunctions), a mapping-class complex, the known nonexistence of the AME(4,2) and AME(7,2) quantum states, and
side remarks in numerical analysis, optimization, probability, dynamics and tiling papers. None transfers.

## Method mining (8 December 2026)

Thirty-three papers from outside combinatorics that settle a finite question by a certified reduction were read down
to the method. The verdict is in `methods/VERDICT.md`, and one card per paper is in `methods/cards_*.md`.

- **Survives (one trick).** Non-existence certificates written as polynomial identities modulo a prime above 101. These
  are exact, and they are complete: a certificate exists if and only if the graph does not. This is route (d) of the
  owner's record, which had never been run.
- **Test run the same day (`methods/ns/RESULTS.md`).** The 99-graph has no such certificate at degree 3 modulo 11,
  certified by an explicit solution of all 65,145 equations. It has none modulo 101 either, the prime at which a
  refutation would have been a proof (certified the same way).
  - The controls behave. The 9-vertex graph is never refuted, and the impossible 19-vertex case is refuted at degree 3
    with a checked identity.
  - The impossible 33-vertex case is not refuted at degree 3, so degree 3 is blind even to an eigenvalue obstruction.
  - Route (d) is dead at degree 3. Degree 4 is priced: 18 million unknowns at 99 vertices. The deciding step is
    degree 4 on the 33-vertex case, with 645,000 unknowns.
- **Killed.** Every other trick, each with its reason in the verdict.
