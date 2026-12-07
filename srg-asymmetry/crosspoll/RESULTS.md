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

## Next rung

Free counts appear only with 4-vertex references (6-point configurations, matrices of order up to 16). That is the
level at which 2609.37901 found its certificates. The 6-vertex counts become SDP variables tied together by
the extension equations, and an exact dual certificate would show infeasibility. The 99-graph suits this better than
most parameter sets: no K4, no diamond, every edge in exactly one triangle and every non-adjacent pair with exactly
two common neighbours leave far fewer types than the general case (the -3 papers needed 1,252 types up to order 7).
Plan: extend `kpoint3.py` to level 6 (it already solves the extension equations at any level), build the 16 x 16
kernel blocks for the 4-vertex reference types, compute the entries exactly, scale them before handing them to the solver, and run
every step on the 243-vertex control first.
