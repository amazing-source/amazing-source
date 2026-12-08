# Outside-field method mining: verdict (8 December 2026)

**Question.** Is there a proof technique from outside combinatorics that turns the 99-graph problem into a finite,
machine-checkable route? The route must be neither "pay for compute" nor "prove a conjecture with no way in".

**What was read.**
- **Selection.** The sources were 130,340 abstracts and 124,118 full-text reductions. `mine.py` and `mine2.py` picked the
  papers outside math.CO and cs.DM that settle a finite question by a certified reduction.
- **Reading.** The 33 best were read down to the method, from the full PDFs (`fetch.py`).
- **Cards.** `cards_1.md` to `cards_4.md` hold one card per paper. Each card gives the reduction, the hook it needs and its
  certificate.

**Test applied to each trick.**
- Does the 99-graph have the hook the trick needs?
- Before any effort, each candidate was searched in the owner's index of the earlier work.

## Killed

| Trick (paper) | Hook it needs | Why it dies on the 99-graph |
|---|---|---|
| Enumerate a skeleton up to isomorphism, then make one small SAT call per skeleton, all Lean-checked (Kochen–Specker, 2611.35799) | A sparse skeleton whose completion is small | Every edge lies in exactly one line, so the line skeleton is the whole graph and nothing is left for SAT. The natural vertex-star skeleton is 1 + 14 + 84, with the 84 labelled by the non-collinear pairs of neighbours. That is the record's frame cover, already costed out of reach (about 10^12 completions per frame). |
| Connected moduli space plus a certified ball cover (MUBs in dimension 6, 2611.06917) | A continuous, connected parameter space | The problem is 0/1. The eigenspace embeddings are fixed by the graph; they are not free parameters. |
| Prime-order symmetry confines the solutions to a linear space (APN functions, 2611.18358); other symmetry ansätze | A large automorphism | Only orders 2 and 3 are possible (Behbahani–Lam), and the graph is expected to be asymmetric. These methods only prove that a symmetric graph does not exist. |
| Random construction plus a deterministic criterion (Kaplansky, 2611.04599) | An existence statement to prove | It is constructive, so it cannot prove non-existence. |
| Convex-hull cases plus DRAT with a Lean RUP checker (VC dimension, 2611.31760); deleting free lines to reach a finite box (Numberlink, 2610.37691) | Geometric or planar monotonicity | The graph has none. |
| Discharging and closure certificates (several papers) | A list of reducible local configurations | The census LP is the dual of discharging, and the record closes it. This route comes back only with a new forbidden local shape, and no paper supplies one. |
| Batches 1–3 (25 papers) | — | No transfer (cards 1–3). |

## The one survivor: algebraic certificates modulo a prime

The paper on mutually unbiased bases in dimension 10 (2611.21188) proves non-existence with 910 polynomial
identities modulo the prime 1073741741, on 91 charts. Each identity is checked by plain arithmetic.

**The hook on the 99-graph.**
- **The system.** Write the graph as 4,851 unknowns x_ij with x^2 = x. Every degree sum equals 14, and every
  common-neighbour count equals 2 − x_ij.
- **Exactness mod p.** Over a field of characteristic p ≥ 101, x^2 = x forces 0/1 values, and every count is below p.
  So the system has a solution exactly when the graph exists.
- **Completeness.** By the Nullstellensatz, the graph does not exist if and only if 1 lies in the ideal mod p. A
  certificate therefore exists precisely in the non-existence case.
- **Checkability.** The certificate is exact, finite algebra, so a proof assistant can check it line by line.

**Why this is not one of the closed relaxations (corrected the same day, before the test).**
- **Over Q.** Low-degree polynomial calculus is dominated by sum-of-squares: degree d by degree 2d (Berkholz, STACS 2018).
  The record closes sum-of-squares as a class.
- **Correction: a large prime is not an escape.** At a fixed degree, a certificate modulo p exists exactly when one
  exists over Q, for all but finitely many primes. The rank of an integer matrix drops only at primes dividing its
  minors. The MUB10 prime was only a device for computing over Q.
- **Second correction (after the test).** This bullet first said the large-prime case was predetermined at degrees
  2 and 3 by the record's moment relaxation (S006-16, 24 September: degree 2 and 3 "with triangles", symmetrised
  under W(B7), feasible at m = 7). It is not.
  - The record does not show that relaxation contains every degree-3 product of the frame axioms, and its source
    note is not in the recovered text.
  - At degree 3 it refutes m = 3 and m = 4, while the Nullstellensatz refutes only m = 3. So it has constraints this
    system lacks, but not necessarily all of this system's products.
  - The large-prime case was therefore run as well (`ns/RESULTS.md`).
- **Only small primes differ from Q.**
  - There the system becomes counts modulo p: weaker, but still sound.
  - The record says three things about parity: the only mechanism that ever killed a family was a parity argument
    (allsib by H^1(M_7; Z_2) = 0, and the star lemma); sum-of-squares is blind to parity (N19, N20); and SAT solvers
    are exponentially bad at it.
  - But p = 2, 3, 5, 7 divide |W(B7)| = 2^11·3^2·5·7, so at those primes the frame symmetry cannot be averaged away.
  - p = 11 is the one special prime where it can be: 11 divides v = 99 and k − r, and it appears in the denominator
    of the eigenspace projector E_3.

**Status in the record.** This is route (d) of the owner's record (item S034-57). It is marked open and has never been
run. The unknown is the degree a certificate needs.

## The test (run 8 December 2026)

Full results, certificates, costs and commands are in `ns/RESULTS.md`.

- **What was run.** The degree-d Nullstellensatz on the frame-fixed system: the vertex star is fixed, and the unknowns
  are the edges among the far vertices. It was solved exactly mod p after averaging over the frame group, which is
  valid when p does not divide its order. Both answers are certificates. A refutation is expanded over the group and
  checked to equal 1. A non-refutation is an explicit pseudo-solution, checked on every equation after rebuilding the
  system from scratch.
- **Controls, from the same family srg(2m^2+1, 2m, 1, 2).**
  - The 9-vertex graph (m = 2) exists, and it is never refuted.
  - The impossible 19-vertex case (m = 3) is refuted at degree 3 at every prime tried, with a checked certificate.
  - The impossible 33-vertex case (m = 4) is **not** refuted at degree 3 (five primes, certified). Degree 3 does not
    see an eigenvalue obstruction.
  - The impossible 51- and 73-vertex cases (m = 5, 6) are not refuted at degree 3 either (p = 11, certified).
- **The 99-graph (m = 7).**
  - No refutation at degrees 1 and 2.
  - At degree 3, no refutation modulo 11, certified by a pseudo-solution that satisfies all 65,145 equations exactly.
  - At degree 3, no refutation modulo 101 either, certified the same way. At this prime a refutation would have been
    a proof of non-existence.
- **Verdict.**
  - Route (d) is dead at degree 3.
  - Degree 4 at m = 7 has 18,024,897 orbit unknowns, and degree 5 has 8.9 × 10^9.
  - The deciding experiment is degree 4 on the 33-vertex case, with 644,741 unknowns. If it fails there, the route is
    dead at every affordable degree. If it succeeds, the 99-graph at degree 4 is a compute job.
