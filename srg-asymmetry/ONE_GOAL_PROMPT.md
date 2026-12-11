# One goal: Conway's 99-graph

*Paste this whole file into a fresh session. It assumes no earlier context.*

---

## THE GOAL (the only task)

**Decide whether a strongly regular graph with parameters (99, 14, 1, 2) exists.**

There are two ways to succeed:
- **Exhibit one:** 693 edges on 99 vertices whose adjacency matrix satisfies A² + A − 12I = 2J.
- **Prove that none exists:** every case split must come with a proof that it covers every possible graph, and every computer step must come with a certificate someone else can check.

Everything below is context, so you don't spend the owner's time and budget repeating what already failed. Earlier rounds burned large amounts of compute and of the owner's weekly usage on routes the record had already marked dead. The owner is tired of routes that look attainable and then hit the same wall under a new name. Be honest early.

---

## 1. Hard rules (budget and method)

1. **No fan-out.** Don't spawn subagents, workflows or cloud sessions unless the owner asks for one in their own words. Do the thinking yourself. Heavy computation goes into compiled code (C/C++) that runs in the background and that you check rarely. No distributed or cloud compute runs without the owner's explicit OK.
2. **Search the record before starting anything.** Search the map (Section 3) for the route:
   - under every name it might have;
   - in English and in French;
   - in both rank conventions (Section 2.4).

   Report the hits in at most five lines. If the route is there, don't restart it unless you can name the specific new ingredient that removes its recorded stopping point.
3. **No rank-by-rank plans.** The owner's decision of 2026-11-27, in their words: *"idrc about ranks, because okay lets say u somehow get 39 and 41, 43 is still methodless, 37 costs 60k cpu hours"*. That rules out all of these:
   - rank-37 production;
   - norm-16/18/20 worlds;
   - rank-43 S0;
   - theta work;
   - any "g = 36, then 38, then 40, then 42" ladder.
4. **The owner wants routes that are neither "pay for compute" nor "prove a conjecture with no way in".**
   - The first kind is a finite reduction whose total cost is unaffordable or unknown.
   - The second kind is "it would suffice to prove law X" with no mechanism for proving X.
5. **Cost means total cost.** T_total = T_enumerate + Σ_(all cases) T_decide + T_verify, with the hardest cases measured rather than extrapolated from generic samples. None of these is a cost: a median time, a reduction factor on one sub-family, or "1,000 of 1,000 samples died".
6. **Hardest cases first.** In every local route so far, the hardest instances were the most symmetric or degenerate local configurations.
   - They satisfy extra relations automatically, so they have about ten times more options per label.
   - They are exactly where a real graph could hide.
   - Generic samples die fast and give false hope.

   Run every kill test on the hardest instances first, with a hard cap of 2 hours wall time.
7. **Controls.** srg(9,4,1,2) and srg(243,22,1,2) exist.
   - An obstruction that uses nothing specific to 99 must not also "exclude" 243 or 9. Test it there.
   - A solver or search method must find a planted or known solution before its UNKNOWN, or its "no solution found", means anything.
8. **No rediscoveries presented as new.** If the record has it, cite the record's id.
9. **Stopping is allowed.** If no route passes the gate in Section 8, say so in at most 300 words, naming the strongest candidate and exactly where it fails, and stop. A precise negative is worth more than a week of compute.
10. **Plain reporting.**
    - Keep messages short and give every number with its source.
    - Label every claim as proved, computed with certificate, computed without certificate, sampled, or conjectured.
    - When the owner asks "are you sure?", re-check against the mathematics and stand by what is correct. Don't invent errors to look humble, and don't defend errors to look confident.

---

## 2. The problem and the facts you can use

### 2.1 Statement

The question is whether there is a simple graph G with:
- 99 vertices;
- every vertex of degree 14;
- exactly 1 common neighbour for every two adjacent vertices;
- exactly 2 common neighbours for every two non-adjacent vertices.

Equivalently: A is symmetric, has 0/1 entries and zero diagonal, and A² = 12I − A + 2J. This is Conway's 99-graph problem, one of his five $1,000 problems. It is open.

### 2.2 Elementary structure (proved)

- **Spectrum:** eigenvalues 14 (×1), 3 (×54) and −4 (×44). P = (27I − 9A + J)/63 is the projector onto the −4 eigenspace.
- **Edges and triangles:**
  - 693 edges, each in exactly one triangle.
  - 231 triangles ("lines"), with 7 lines through each vertex.
  - The neighbourhood of every vertex is 7 disjoint edges.
- **Squares:**
  - The two common neighbours of a non-adjacent pair are themselves non-adjacent.
  - Hence each of the 4,158 non-edges is a diagonal of exactly one induced 4-cycle, and there are 2,079 induced 4-cycles ("squares").
  - Each vertex has 84 vertices at distance 2, each with exactly 2 neighbours in N(v).
- **The family:** srg's with λ = 1 and μ = 2 have n = 1 + 2N² and k = 2N, where N is the number of lines per point.

  | N | n | status |
  |---|---|---|
  | 2 | 9 | exists: the 3×3 rook graph |
  | 7 | 99 | open |
  | 11 | 243 | exists: the Berlekamp–van Lint–Seidel graph |
  | 56 | 6,273 | open |
  | 497 | 494,019 | open |

  The two that exist are coset graphs of perfect ternary codes, since their n is a power of 3. For 99 no perfect code or coset construction exists, because 99 does not divide 3^7.
- **The 4-vertex condition** holds trivially, because the common neighbours of any pair are pairwise non-adjacent.

### 2.3 Symmetry: the open case is the asymmetric one

From the map's `state/MAP.md` §1, with the status the record gives:

| Case | Status in the record |
|---|---|
| Order 3 | No automorphism of order 3: hand proof plus Lean, no human referee (S020-80). |
| Order 2 (C2) | Closed by the owner, with one recheck pending (the "transfer" recertification). Don't reopen it. If your argument uses C2, say that it inherits that pending recheck. |
| Order 7 | The record's own computer-free case analysis, not refereed (S009-536). |
| Order 11 | Literature only (Wilbrink 1984), still to be confirmed. |
| Any automorphism | Any non-trivial automorphism moves at least 81 vertices (Wilbrink 1984). |

- The record treats the remaining case as Aut(G) = 1. The full |Aut| statement is a listed debt (MAP §3.6).
- The frozen statement (`state/STATEMENT.md`) says that no argument may assume a symmetry of G.

### 2.4 The mod-7 code, and the two rank conventions

- **The code:** let S = J − I − 2A. Then S² = 49(I + J), so S² ≡ 0 (mod 7). Its row space C over GF(7) is a self-orthogonal code of dimension g = rank₇ S.
- **Conventions:** the map uses r = rank₇(A + 4I). Mod 7, S ≡ −2(A + 4I) + J, and the all-ones vector lies in ker S but not in ker(A + 4I). Hence **r = g + 1**.

  | Map (r) | December work (g) |
  |---|---|
  | rank 37 | g = 36 |
  | rank 39 | g = 38 |
  | rank 41 | g = 40 |
  | rank 43 | g = 42 |

  These are the same four cases.
- **Proved in `srg-asymmetry/CODE99.md`:**
  - g is even (Milgram; Thm 3.2);
  - g ≤ 42, since Milgram excludes g = 44 (Thm 10.1);
  - g ≥ 32 (Thm 10.2: pairs of stars of rank ≤ 16);
  - g ≥ 34 (Cor 10.3, Thm 10.8: about 3·10⁶ configurations of rank ≤ 18, by a filter plus rigidity, with coverage checks).
- **The map's window** is r ∈ {37, 39, 41, 43}, i.e. g ∈ {36, 38, 40, 42}. Its evidence: r ≤ 31 by Farkas, 33 and 35 by integer identities, 45 impossible. The record labels this "mixed E/P, not audited".
- **Eigenlattices:**
  - disc L_s ≅ Z/9 ⊕ (Z/7)^g and disc L_r ≅ Z/11 ⊕ (Z/7)^g;
  - C is the intersection of their reductions mod 7;
  - the quadratic space carrying the code is elliptic.
- **Fractional reconstruction (CODE99 §2):** a self-orthogonal code contains the codewords of at most one 99-graph, and every coordinate permutation preserving the code is an automorphism. This gives uniqueness, not existence.
- **Equivalent finite geometry (CODE99 §4):** 99 isotropic points of an elliptic orthogonal space over GF(7), with pairwise products ±1 and vanishing frame operator. It is the original problem in other clothes.
- **The code would be of a new kind:** not an ideal of any group algebra, and not duadic (CODE99 §5).
- **The MacWilliams weight-enumerator LP** is feasible for every even g from 34 to 42.

### 2.5 Other facts in the record (MAP §1; check status before relying on them)

- **Prisms and grids.** P is the number of prisms and G the number of induced 3×3 grids; both are defined in the record.
  - P ≤ 852 (exactly 11088/13) and 3P + 4G ≤ 2772, by an exact certificate.
  - P − 3G ≤ 693, so P ≥ 694 forces a grid. This uses lemma N9.
- **Lemmas N9, kk5, kk6.** N9 says there is no 9-set with exactly 17 edges. The DRAT proof files for kk6 were not archived.
- **Lines.** Some line has c ≤ 3, where c(L) is a per-line invariant of the earlier notes. This comes from solver verdicts, without a portable certificate.
- **Grids through a vertex:** at most 17; 20 configurations survive at exactly 17.
- **Excluded structures:**
  - no regular spread, no two-graph descendant, no one-class Godsil–McKay switching;
  - no induced cube H(3,3) and no induced twisted cube (both in Lean).
- **Unfolding.** A cyclic unfolding has prime order p ≤ 17; p = 19 is excluded by certified arithmetic, not refereed.
- **Grids** (`state/OWNER_NOTES.md`). A single induced grid forces a perfect-code structure (9 classes of 10) and passes every cheap test. What remains is H² + H = 12I + 2J − K on the 90 outside vertices: the same kind of problem as the original.

---

## 3. Where the record lives

### The map: GitHub `amazing-source/conway99-map`

If the map isn't in your container, attach it (`add_repo`) and clone it. Read it with grep; don't load whole shards into context.

| File | What it holds |
|---|---|
| `state/STATEMENT.md` | The frozen question, and what counts as an answer, a partial result or a useful negative. |
| `state/OWNER_NOTES.md` | The owner's decisions. They override anything inferred from older notes. |
| `state/MAP.md` | Closed, open and promising routes, with ids. §2 closed; §3 open; §4 "nothing has a visible path"; §5 near-misses; §6 contradictions in the record. |
| `state/DEAD_ENDS.md`, `state/OPEN.md`, `state/CLAIMS.md`, `state/round1..3/` | Line-by-line lists and evidence levels. |
| `state/earlier/HOW_TO_USE.md` | How to search the index. |
| `state/earlier/CATALOGUE.tsv` | 19,341 indexed items. An id like S031-86 is item 86 of portion 31; the full text is in `state/earlier/full/shard_031.md`. |
| `state/earlier/joined/` | `ALL_CLOSED.tsv` (1,666), `ALL_OPEN.tsv` (2,360), `ALL_RESULTS.tsv` (7,335), `ALL_CORRECTIONS.tsv`. |
| `state/earlier/themes/` | Twelve digests. |
| `lean/Conway99/` | Lean (`IsConway`, `adj_sq`, `no_cube`, `no_twisted_cube`, …). |
| `verify.py` | The checker for a candidate graph (see STATEMENT.md). |

Much of the earlier material is in French, so search both languages:

| French | English |
|---|---|
| droite | line (triangle) |
| étoile | star |
| rang | rank |
| réseau | lattice |
| gabarit | template |
| grille | grid |
| prisme | prism |
| carré | square |
| sommet | vertex |
| voisinage | neighbourhood |
| jumeaux | twins |
| recensement | census |
| heures-cœur | core-hours |

### The December work: GitHub `amazing-source/amazing-source`

- **Location:** branch `claude/zen-euler-e0caw2`, directory `srg-asymmetry/`. It is **not on main**.
- **How to read it:** from a read-only worktree. Run `git fetch origin claude/zen-euler-e0caw2`, then `git worktree add <scratch>/euler FETCH_HEAD`.
- **Key files:**
  - `CODE99.md`: the mod-7 code; §10 is the pair-of-stars ladder.
  - `DESCENT.md`: 13 parts of simplex and code descent.
  - `FREY_SEARCH.md`, `WHY_SYMMETRIC.md`, `SYMMETRY99.md`.
  - `FOUR_VERTEX.md`: Conjecture S, §9.13.
  - `TWIST99.md`, `THREE_AND_SEVEN.md`, `MOD7_CODE.md`, `LAWS.md`, `PARTIAL_QUADRANGLES.md`, `PQ_NONEXISTENCE.md`, `TWO_PHENOMENA.md`, `THEORY.md`.
  - `scripts/g36/`: the g = 36 pipeline (see 4.C).

### The family study

Same repo, branch `claude/amazing-carson-2ko2jk`, directory `srg-1-2-family/`: a family-level study of SRG(v,k,1,2), "the factor-seven question" (2026-12-01).

### How far to trust it

- MAP.md says which portions were checked line by line (2–20, 22–28, 30, 32, 33, 35–37, 40) and which were read only once.
- "Closed" has four meanings in the map:
  - **dead:** the tool can't see the obstruction, because a witness passes it;
  - **cost:** finite but out of reach;
  - **refuted:** the statement is false;
  - **withdrawn:** the result was wrong.
- The numbers below are as recorded. Check the source before you build on one.

---

## 4. Where everything failed

The routes are grouped by mechanism. Ids S###-### are items in the map's index. S1–S19, C1–C14, V1–V10, G1–G11 and F1–F4 are items of the map's own project (`state/DEAD_ENDS.md`).

### A. Direct solvers and blind search: cost, or "UNKNOWN says nothing"

| Route | Where it stopped | Ids |
|---|---|---|
| Full model in SAT, CP-SAT or MILP (kissat, CaDiCaL), with or without symmetry breaking | 7 × 8 h UNKNOWN. A planted-solution test showed that UNKNOWN carries no information. | S006-5, S008-48, S017-43 |
| Annealing, DFS, RRR / divide-and-concur | Plateau near 1550. Doesn't recover a real srg; fails even on Paley 25. | S006-6, S001-30, S082-144; S1 |
| Staging, cubes, first-row splits | 10⁴–10⁵ cases, each undecided. | S006-17, S050-161 |
| Complete collective SAT model of 21–24 Oct (817,278 variables) | 0 of 8 random cases solved at 30 s. | S082-140, S082-141 |
| Incremental CEGAR | Produces local contradictions, with no control on how many are needed; one iteration done. | S008-60 |
| Learning solver on the records; static lex rule; tree-size estimators | No gain; the estimators under-estimate. | S5–S7 |

Common failure: splitting the integer feasibility problem does not reduce its total difficulty.

### B. Rooted finite covers: each finite, each out of reach

| Route | Where it stopped | Ids |
|---|---|---|
| Route Omega (triangle balls and columns) | ≥ 1.7·10¹⁰ CPU-hours. | S050-185 |
| Branch 18 | About 8.4·10⁹ first-level configurations, about 2.3·10⁶ CPU-hours. | — |
| R8 (four exact stars plus 8 labels) by plain CDCL | 5·10⁷ to 10¹² core-hours. | S008-45, S034-24 |
| Five stars without a base | 18 of 34 cases timed out at 90 min. | S037-21 |
| Fifth star with M4 and M0 fixed | About 35,000 cubes, with no completion bound. | — |
| One line with c = 1 | About 1.5·10¹¹ classes; more than 5 min × 12 threads for a single line. | S034-43 |
| The whole near–far system without rank information | ≥ 10⁶ CPU-years for m = 1. | S026-172 |
| The c-branch | Detailed below the table. | S030-8, S026-5, S008-44 |
| Complete-star method for c ≥ 3 | 77/100 pilot closures; about 6,500 CPU-hours for that campaign alone. | — |
| Special-line decomposable bases; H3″ (three-star relation decomposition) | 10⁸–10⁹ bases, conditional on a forcing law that is unproved. | COND-L10-43 |
| Makhnev twisted motif | 373 classes reduced to 174 candidates; no method to complete them. | — |
| Exact catalogue of one exterior row | 56,011,010 labelled rows reduced to 8,105 types; assembling the rows together is unsolved. | — |
| Co-Heawood anchor without a rank hypothesis | About 3·10²² second rows per base; 1.5·10²¹ designs at the root. | S040-45; S13 |
| Hoffman 22-coclique cubes | 2,141 classes, over 700 CPU-hours, paused. SAT would give a graph; UNSAT only gives α ≤ 21. | S051-95, S024-538 |
| Low-prism dossier records (1,382,947) | Median tree 10^15.6 per record. With the twin rule, 6 of 48 were decided in 200 s. | S3, S4 |
| 39-point frames (163,448), three different engines | About 10¹² nodes per frame; 0 frames refuted. | S8–S11, S16 |
| A grid or a co-Heawood as search anchor | Unfinished at 2.5·10⁶ and 1.2·10⁶ nodes. | S13, S14 |
| Eight-neighbour exact cover (`nbhd_filter.py`) | Removed 0 of 788 candidates. Separation, neighbourhood and Gram tests on frames bite only on small domains. | S12; S10–S12 |
| The 21 rectangles around a root, taken together (owner's instruction, S082-162) | The fractional witness Γ₀ = (2J − CᵀC)/10 passes every linear and PSD condition. The 126 corners are satisfiable, the anchored LP is exactly feasible, and the full SAT model is UNKNOWN. | S082-164, S082-151, S082-149, S082-140 |
| The November hand loop (3–6 Nov) | Conditional on two maximal incident triangles and a "uniform α" that nothing forces. About 300 retractions in four days; 14 ≤ S ≤ 16 still open. | MAP §2.10 |

**The c-branch in detail.**
- "c ≥ 4 for every line" is impossible.
- The c = 3 register was closed family by family: K3U (2,742,342 boundaries), 2K2, (2,3), 5602, P3NB, K2BC, 2K2N.
- It leads into c ≤ 2, which has "no finite method in sight". For c = 1 alone there are 2,302,537 classes, plus branch (II).

**The trade-off behind every row.** When the anchor family is small, its completion problem is huge. When completions are cheap, the anchor family is enormous.

### C. Rank-dependent routes (ruled out by the owner; listed so you recognise them)

| Route | Where it stopped | Ids |
|---|---|---|
| Rank 37 (= g 36) by reduction theorem 6.1 on lines with t ≤ 7 | Detailed below the table. | S031-86..92; S008-58, S008-59; `NOTE_ENUM37.md` |
| Rank 37, second routes | Norm-14 worlds closed but not audited. Norm-16: 71,351 worlds survive. Norm-18: 2,317,413 sets pass. Norm-20: uncontrolled. Counting: gap 8.6 %. Grid-free twins: τ ≤ 693 (346 with K24), need < 535. | S040-*, S014-* |
| Ranks 39 and 41 | The rank-39 star died 5/5 at 40 min–2 h per line; no reduction theorem. | S008-58 |
| Rank 43, branch S0 | Needs ≤ 2288 configurations; pair positivity allows about 855,789; fails at partners of inner product 15. "S0 excluded" was withdrawn. | `round2/rank43.md`, S012-122, S055-90 |
| Bounding r from above | Seven attempts, each stops. | S031-44 |
| The December g-ladder (`srg-asymmetry/CODE99.md` §10) | Detailed below the table. | — |

**Rank 37 by reduction theorem 6.1.**
- The enumerator was validated: 1.47·10¹¹ admissible classes. There are 187,381,435,694 configurations modulo full triangle symmetry, by two Burnside formulas.
- `line37_fast` takes about 3.5 ms per line, with AVX-512 and cycle-type enumeration.
- 1.1·10⁵ lines were tested, all UNSAT.
- Cost: 5–6.5·10⁴ core-hours. Engines are missing for some types, and no certificates are produced.

**The December g-ladder.**
- **g = 32** was excluded exhaustively, so g ≥ 34.
- **g = 34** (pair rank ≤ 20, about 3·10⁹ configurations) was tested by rigidity plus a discriminant filter on samples. This route did not close it exhaustively.
- **g = 36** (= map rank 37) got a full production pipeline in `scripts/g36/`:
  - an exact enumerator validated by brute force, at 52.6 ns per leaf, giving about 1.52·10¹¹ sign-valid classes under the full triangle group;
  - a rank-22 engine at 0.79 ms per searched configuration;
  - rank-21 and rank-20 engines at 0.87 and 12.6 ms.
- **Bulk cost:** about 2.1·10⁴ CPU-hours, estimated from measured per-configuration costs and a half-finished exact tally. That is a 2.5–3× constant-factor improvement on the October campaign, not a new route.
- **The tail that local methods don't decide:**
  - about 16,000 symmetric rank-19 configurations escalate;
  - so do about 2,800 at rank 18, most of the 1,257 at rank 17, and all 120 at ranks ≤ 16.
- **Two rank-19 configurations in one orbit stayed undecided:**
  - one surviving radical case has 2,400–4,000 options per label;
  - single-star subproblems have about 10¹⁰ solutions;
  - a full 60-label search was undecided at 4·10⁸ nodes.
- Even if all of this were paid for, g = 38, 40 and 42 have no affordable method. **Do not resume.**

### D. Relaxations: dead as a class, because an explicit witness passes them

| Route | Where it stopped | Ids |
|---|---|---|
| Census of orders 7 to 10 | Order 10 gives 852.92 again (exact). P = 0 passes in integers at order 9. | S034-96, S021-149; C6 |
| Floating order-10 LP "P ≤ 692" | **Withdrawn:** it would exclude a real srg(243). | S026-182 |
| Congruences of the census | None among 48,920 types. | S041-23 |
| Positivity at orders 11 and 12; flags; SOS; Delsarte; Gegenbauer; Schoenberg; Krein | Only P ≤ 1151, or nothing. | S023-184, S038-114, S034-74 |
| Moments, Shor, Sherali–Adams, Lasserre (level 3 too) | Feasible. | S006-16, S034-111 |
| Continuous PSD on the 84 labels | Γ₀ always passes. | S021-167, S082-164 |
| Fan-rooted moment SDP; order-8/9 twist SDPs with Gegenbauer blocks | Feasible. | `srg-asymmetry` |
| Two- and three-triangle positivity | Average prism count ≤ 9.97; no lower bound. | C1, C2 |
| Forbidden subgraphs by counting | Counting doesn't even see N9. | C7 |
| Rank inequality on frames; projector identity | True but automatic. | C9, C10 |
| Excluding a grid or a co-Heawood by local counting | Everything is consistent. | C11, C12 |
| Torsion ceiling "P ≥ 1152" | Impossible as stated; "P ≥ 853" has no method. | S014-10 |
| Twin and collision budgets at rank 37 | 185.2 M certified against < 3.84 M needed (a factor of 34.6). | S014-47 |
| Seeds and collision masses | 20–35 times too large. | S023-89, S008-52 |

### E. Lattices, codes and theta: every local and global condition is satisfied

| Route | Where it stopped | Ids |
|---|---|---|
| Genus, discriminant, Hasse, 2/3/7/11-adic conditions | "All coherent"; an explicit Golay counter-model exists for the genus alone. The rank-48 genus mass is about 1.5·10¹²¹, with no small classified universe like the one that closed C2. | S046-126, S017-173 |
| Minkowski / Hermite / Blichfeldt short vectors (rank-54 and rank-44 lattices) | Forced vectors exist but can't be classified; the Petersen pair of norm 20 passes. | S046-101, note 110 |
| Akiyama on the line lattice; line codes mod p; L_Y; Nikulin; equiangular lines | No purchase. | S046-103, S046-104, S001-56 |
| Level-7 theta beyond the window; quartic, cubic and degree-2 harmonic; Jacobi; θ_π | 64/64 corners feasible, margins 10¹²–10¹⁶. The record says "do not retry". | S008-51, S038-84, S055-59, S042-77 |
| Caps on b₁ (88 → 78 → 44 → 24) | None closes a rank. | S038-45, S016-259 |
| Contradictions by dimensions, forms or signs for ρ ≥ 2 | None. | S031-56, S031-57 |
| Level-21 filter for 22-cocliques | All 271 designs pass. | S038-130, S024-120 |
| Spherical-code bounds on the 329 vectors of norm 26 | 44 dimensions leave far too much room. | V3, C14 |
| p-ranks at 2, 3, 11; Smith forms of polynomials in A | Forced by the parameters. | C4, F1 |
| Glue (class-level) information | "Not used by any programme"; first-pass only, and specific to rank 43. | S038-41 |
| December code work (`srg-asymmetry`) | Detailed below the table. | — |

**December code work.**
- The MacWilliams LP is feasible for all even g in 34..42.
- Local determinant identities and Milgram/Gauss sums reproduce the known class conditions.
- The rank-22 discriminant filter removes about half of the generic configurations, not the family.
- Classifying self-orthogonal [99, g] codes directly: no tractable method.
- The orthogonal-geometry formulation is equivalent to the original problem.

### F. Frey objects and descent (`srg-asymmetry/FREY_SEARCH.md`, `DESCENT.md`)

- **Frey search.** An inventory of the arithmetic objects attached to a 99-graph, each tested with controls for a forced empty space. None was found.
- **Objects that exist.** The self-dual Z/49 code, the canonical lattice A₉₉^[10], orthogonal 7-frames, and a regular integral simplex of squared edge 98 all exist. The unknown simply moves into the embedding, the frame, or the ternary coordinate pattern.
- **Ansätze.** The 1 + 49 + 49 Paley ansatz has 32 solutions, none of them a Seidel matrix. "Regular group of order 99" excludes only that ansatz.
- **Reflection walks.** Integral reflection walks from the Paley simplex keep a frozen coordinate row. Seven-neighbour, index-49 and pair steps, and monotone up-walks, all preserve the home structure and its code.
- **Descent from better starts:**
  - unfrozen starts, and starts with the correct hub −7·1, were tried;
  - beam search lowers the excess from 2,596 to 1,952;
  - the best minimum-excess lift reaches 1,716, against a target of 0;
  - starts of rank 2 and rank 3 are excluded;
  - the ratchet conjecture is false, but a residue floor dominates.
- DESCENT §66: "the start is essentially the code of a graph". Descent needs the answer as its input.

### G. Geometry and symmetry

- **Constructions:**
  - flat Hamming geometry is excluded;
  - a perfect ternary code is impossible;
  - uniform twisted group presentations collapse;
  - the twisted G₁₄₇ construction has the right local axioms but the wrong size and diameter, and its radius-2 ball has no suitable closure (`srg-asymmetry/TWIST99.md`, CODE99 §8).
- **Grids:**
  - Weave of 11 grids: pure regimes are closed, mixed regimes are open (S028-318).
  - Grid contact matrices pass the real Gram tests.
  - Closed grid layers are excluded in Lean, but only as one specific 27-vertex structure.
  - Whether a single induced 3×3 grid can exist is open. The question isn't a counting one, and the remainder is the original problem on 90 vertices.
- **Unfolding:**
  - p = 19 is excluded and smaller primes survive;
  - the converse of the spread statement is unproved;
  - no classification of simply connected (1,2)-geometries is available;
  - no asymmetric member of the family is known (MAP §3.5).
- **Symmetry claims:**
  - The symmetry ansatz over about 25 groups excludes only those ansätze (S006-57).
  - "Hoffman coclique ⇒ symmetry" and "λ = 1, μ = 2 forces a local stabiliser" are false (S024-528, S066-40).
  - Deforming a symmetric Conway graph fails because none exists, and cousin recipes produce symmetry (S008-55; G7).
- **Conjecture S3** (every srg with λ = 1 has an order-3 automorphism): no mechanism (S013-36).
- **Conjecture S** (`srg-asymmetry/FOUR_VERTEX.md` §9.13): a strongly regular graph that satisfies the 4-vertex condition and is rigid at every prime has a non-trivial automorphism.
  - For the 99-graph this is the partial-quadrangle case. Together with the automorphism exclusions it would close the problem.
  - It is unproved. It is a "conjecture with no way in" unless you bring the way in.
- **Nothing transfers from analogies:**
  - no cousin can sit inside a 99-graph (G9);
  - purely local quantities can't separate 99 from H(7,3) (G8);
  - nothing transfers from Gewirtz, Doob, 3-ovoids, Hodge/Garland, holonomy or BvLS-style reconstruction (MAP §2.8).

### H. Local laws guessed from data: refuted, or unproved

- **Refuted by exact witnesses:** (A), (A4), (H3), (H4), (N9 b), NOGRID, LOW, R5, R6, R7, R10, ODD9 universal, SUM14, universal KER-SYM, "wall 13", "barrier at the 7th label", (L) at l = 5, P1 and P2 (S002-55, S008-54, S035-80..86, S059-89, S035-62).
- **Why they failed:** every one of those laws came from a single symmetric family of about 1.14 M structures that aren't even blocks of a Conway graph. **Rule:** no law read on the 243-vertex graphs, or on samples like that, counts as evidence.
- **Sufficient but unproved:**
  - ODD-PURE: with two companions, it implies nonexistence given P ≤ 852 and the closure of c ≥ 4.
  - NG7, T15, T8, N9-NG, NG5, H-MATCH, (B″).
  - None of these has a proof route. Their supporting data were withdrawn, the margins are 1, and nobody has sampled blocks that could really occur (S008-58, S009-227, S036-184).
- **The owner's own correction:** piling up "it would suffice that every Conway graph forces X" is not progress (S082-159).

### I. Six quick ideas: "whole-number, global, no symmetry, no rank" (checked 27 Nov; none survived)

The integer matrix is automatically the graph; one arithmetic number only; Lorentzian / neighbour-lattice packaging; 99 equiangular lines in 45 dimensions; classes as 2-factors of K₁₀; permutation-sign invariants (`state/OWNER_NOTES.md`).

### J. Withdrawn: never reuse (MAP §2.12)

- Everything that went through the OR-Tools 9.15 product-domain bug of 18 Oct: 162 c3 pilot verdicts, AWS c3star v1, LAB "model without Gram", and the partial prefixes for c ≤ 2.
- Floating-point results: P ≤ 692, "P ≤ 178", order-7 infeasibility, max P = 1.363, and the floating census LP.
- These claims: "all-twisted excluded", "S0 excluded", "|Aut| ∈ {1,2,7,11,77}", "no combination can ever exclude Conway".
- The 11 Oct claim that the C2 transfer check was complete.
- Stale numbers: 968, 7 templates, ≤ 7920 co-Heawood, P ≤ 853.

---

## 5. Rediscovery traps: these look new and are not

| Looks new | Already in the record as |
|---|---|
| Quotienting line configurations by the full triangle symmetry; the count 187,381,435,694 | S031-86..92, Oct |
| AVX-512/SIMD compatibility checks, cycle-type enumeration, allocation-free domains | `line37_fast`, Oct |
| Combining real and modular filters on lines | The October rank-37 campaign |
| Three-star relations forcing a decomposable configuration | H3″, COND-L10-43 |
| An eight-neighbour exact-cover test | S12: 0 of 788 removed |
| Rank-by-rank correction extensions | S016-229, and the December g-ladder |
| The forced short eigenvector for eigenvalue 3 | Note 110, 25 Sep |
| The 14 + 70 + 15 structure around a norm-14 vector | Already in the record |
| "P ≥ 694 forces a grid" | R1-36 |
| Prisms as profile A | Note 194 |
| Theta-based rank exclusion | Many attempts, Sep–Oct |
| A grid as the projection anchor | The grid world, round 1 |
| Fusing several finite routes into one | Tried on the owner's instruction, 19–20 Oct (S031-107) |
| Any law read off the 243-vertex graphs | Refuted family; see 4.H |

---

## 6. The diagnosis

**The map's verdict (MAP §4).** Nothing in the record has a visible path to the answer. Every route was one of three kinds:
1. **Relaxations.** Dead as a class: a fractional or lattice witness passes them.
2. **Finite covers.** Too large by six orders of magnitude or more, except under a rank hypothesis. Without rank information the cost is ≥ 10⁶ CPU-years; with r = 37 it is 5·10⁴ core-hours.
3. **Sufficient local laws.** Clean statements, with no proof route.

**The five obligations.** Underneath, every route re-encodes the same five obligations:
1. **Unavoidable structural restriction:** force every graph into a much smaller family, without assuming symmetry or exceptional local structure.
2. **Collective 0/1 completion:** use simultaneous integrality, not conditions that each partial object satisfies on its own.
3. **Arithmetic realization:** classify or exclude the actual codes, frames and vector configurations, not just their genera.
4. **Global forcing:** turn local rigidity into a global implication.
5. **Coverage and cost:** every case covered, and the total work bounded.

**The circularity.** Obligations 1 and 2 are circular. To classify configurations affordably you need stronger collective consistency; to test collective consistency affordably you need a smaller family.

**The wall never went away; it moved.** It has sat in each of these places in turn:
- the number of starting configurations;
- the completions per configuration;
- the hard symmetric tail;
- the missing theorem that would make a restricted family unavoidable;
- the unclassified arithmetic object left after a reformulation.

**What a real reduction looked like once in this record** (verify the ids before relying on them):
- T20 Route A cost about 1,000 CPU-hours per program.
- Route B cost about 7 CPU-hours for both programs, because it put N(p) in the base. That made the exact support–neighbour restrictions apply throughout the family (S011-369, S019-348).
- The new representation changed which constraints were effective everywhere; it didn't just shrink one branch. That is the kind of move that breaks the circularity.

**What is special about 99.** A nonexistence argument must use something from this list, or it will also kill 243 or 9:
- 99 is not a power of 3, so no perfect-code or coset construction exists;
- N = 7 equals the free prime of the mod-7 code, and 99 is the only member of the family with that coincidence;
- the eigenvalues 3 and −4 coincide mod 7;
- the code is self-orthogonal of dimension g ∈ [34, 42], and is neither a group-algebra ideal nor duadic;
- the graph has no automorphism.

---

## 7. What counts as done

**Existence.** 693 edges that pass `verify.py` and an independent computation of A² + A − 12I = 2J.

**Nonexistence.** All of these must hold:
- every case split has a written coverage argument;
- every computational leaf has a certificate: DRAT/LRAT for SAT, exact rational certificates for LP/SDP, and exact arithmetic everywhere, with no floating point in any exclusion;
- the same machinery, run on srg(243,22,1,2) (and srg(9,4,1,2) where it makes sense), does not exclude it, unless the argument uses 99-specific arithmetic, which you name;
- the reasoning can be checked by a human or in Lean.

**Anything less** is a partial result or a useful negative in the sense of `state/STATEMENT.md` (b) and (c), and must be labelled that way.

---

## 8. How to work: the gate

**Step 0: read, within limits.** Grep; don't read whole shards. Read `STATEMENT.md`, `OWNER_NOTES.md` and `MAP.md`, then the summary and §§2, 4, 9 and 10 of `CODE99.md`. Don't re-derive what Section 2 already gives you.

**Step 1: write a route card.** Post it in chat before any computation longer than 10 minutes. It must contain:
- **Mechanism:** one sentence. Say which of the five obligations it discharges and where the exponential goes. If you can't say where it goes, it hasn't gone.
- **Novelty:** the search terms (English and French, r and g), the hits, and why each hit's recorded stopping point doesn't apply.
- **Coverage:** the statement that maps every asymmetric 99-graph into the route's family, either proved or with the exact gap.
- **Controls:** what the route does on 243 and 9.
- **Cost:** T_total, with the hardest instances identified.
- **Kill test:** the cheapest experiment that could falsify the route, run on the hardest instances, at most 2 h wall time, with the decision rule written down before you run it.

**Step 2: run the kill test.** Run it locally, in the background, in compiled code. Run only one kill test at a time.

**Step 3: report in at most 200 words.** Say passed, failed or inconclusive, with numbers.
- **If it failed:** add one line to a file in your working branch (for example `ROUTES_TRIED.md`), with the route, where it stopped and the numbers, so nobody repeats it. Commit it.
- **If it passed:** state the next step and its total cost, and wait for the owner's go before anything bigger than the kill test.

Write at most three route cards in a session before checking in with the owner. If none passes, stop and say so (rule 9).

---

## THE GOAL, again

**Decide whether a strongly regular graph with parameters (99, 14, 1, 2) exists.**
