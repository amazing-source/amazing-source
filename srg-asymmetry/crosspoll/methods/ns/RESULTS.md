# Route (d) run: symmetric Nullstellensatz modulo p on the frame (8 December 2026)

**Question.** Is there a polynomial identity of degree d, modulo a prime p, proving that the 99-graph cannot exist?
At a fixed degree this is a finite linear-algebra question, and either answer comes with a certificate.

## The system

The family is srg(2m^2+1, 2m, 1, 2); m = 7 is the 99-graph.

- **Frame.** Fix a vertex v. Its 2m neighbours form m lines {v, (i,0), (i,1)}. Each of the 2m(m−1) far vertices
  is labelled by its two neighbours in the star, a pair of points on different lines. This is without loss of
  generality.
- **Unknowns.** x_uw ∈ {0,1} for each pair of far vertices: 3,486 at m = 7.
- **Axiom (L).** For a far vertex w and a star point d: Σ_{u ∋ d, u ≠ w} x_uw = c(w,d). Here c = 1 if d lies in w or
  is the line-mate of a point of w, and c = 2 otherwise.
- **Axiom (Q).** For far vertices u ≠ w: Σ_t x_ut x_tw + x_uw + |u ∩ w| − 2 = 0. This is the common-neighbour count.
- **Booleanity.** x^2 = x, built in by working with multilinear monomials.

**Refutation of degree d.** Polynomials t_j with Σ_j t_j f_j = 1 (mod p, multilinear), where every f_j is an axiom
and deg t_j + deg f_j ≤ d. One exists exactly when 1 lies in a known finite span, which is a linear system mod p. For
p ≥ 101 the 0/1 solutions mod p are exactly the graphs, so a refutation mod p proves non-existence.

**Symmetry.** The frame group B_m = 2≀S_m, of order 2^m m!, acts on the system.
- If p does not divide 2^m m!, averaging shows that a refutation exists if and only if a B_m-invariant one does.
- The unknowns are then the B_m-orbits of monomials. At m = 7 and d = 3 that is 47,226 orbits instead of about
  7.06 × 10^9 monomials.
- The orbit counts agree exactly with an independent Burnside count (`burnside.py`) for every system built.

**Both answers are certificates.**
- **Refutation.** The symmetric multipliers are unfolded over all of B_m, and the expanded sum is checked to equal
  exactly 1 (`cert.py`).
- **No refutation.** An explicit B_m-invariant linear functional L with L(1) = 1 that vanishes on every row of the
  system. The values are in `certs/`. `check_pseudo.py` rebuilds the system from scratch and checks every row with
  exact integer arithmetic.

## Results

All arithmetic is exact mod p. "No refutation" at degree d also holds at every lower degree, and a refutation at
degree d also holds at every higher degree.

| m | Graph | Exists? | Degree 2 | Degree 3 | Degree 4 |
|---|---|---|---|---|---|
| 2 | srg(9,4,1,2) | yes (3×3 rook's graph) | no refutation | no refutation | no refutation (p = 5, 7, 11, 101) |
| 3 | srg(19,6,1,2) | no: irrational eigenvalues | no refutation (full system, p = 2, 3, 5, 7, 11, 13, 101) | **refuted** (p = 5, 7, 11, 13, 101) | refuted |
| 4 | srg(33,8,1,2) | no: multiplicity 88/5 | no refutation | **no refutation** (p = 5, 7, 11, 13, 101), certified at 11 and 101 | not run |
| 5 | srg(51,10,1,2) | no: irrational eigenvalues | no refutation (p = 7, 11, 13, 101, 10^6+3) | **no refutation** (p = 11, certified) | not run |
| 6 | srg(73,12,1,2) | no: irrational eigenvalues | — | **no refutation** (p = 11, certified) | not run |
| 7 | srg(99,14,1,2) | **open** | no refutation (p = 11, 13, 101, 10^6+3; rank 194 of 270 at every p) | **no refutation mod 11 and mod 101, certified** | not run |

**The 99-graph at degree 3, mod 11.**
- **System.** 65,145 rows and 47,226 orbit unknowns.
- **Solve.** Structured elimination removed 13,608 unknowns. The dense core was 51,537 × 33,615 with rank 23,497,
  done in 2,899 s.
- **Certificate.** The pseudo-solution has 16,465 nonzero orbit values and kills every row. It was checked three
  times: by the solver, by reloading, and by `check_pseudo.py` from a fresh rebuild.
- **Why 11.** It is the smallest prime not dividing |B_7| = 645,120 = 2^11·3^2·5·7. It is also the one prime with
  special structure for these parameters: 11 divides v = 99 and k − r = 11, and it divides the denominator 77 of the
  eigenspace projector E_3.

**The 99-graph at degree 3, mod 101.**
- **Solve.** The same 13,608 unknowns were removed by structured elimination. The dense core, 51,537 × 33,615, has
  rank 23,497, the same as mod 11. It took 2,816 s.
- **Certificate.** `certs/pseudo_m7_d3_p101.json.gz` has 17,791 nonzero orbit values, with L(1) = 1. It kills all
  65,145 rows. It was checked by the solver and by `check_pseudo.py` from a fresh rebuild.
- **Why 101.** It is the smallest prime at which the 0/1 solutions mod p are exactly the graphs. A refutation here
  would have proved that the 99-graph does not exist, and there is none at degree 3.
- **Over Q.** A refutation over Q would reduce to one mod p at every prime where the rank of the system does not
  drop. The ranks agree at 11 and 101. That is consistent with no refutation over Q either, but does not prove it.

**Controls.**
- **The 9-vertex graph exists.** It is never refuted, so the code does not produce false proofs.
- **19 vertices: real proofs are found.** A degree-3 certificate exists at every prime tried. At p = 11 and p = 101
  it was unfolded over B_3 and the expanded identity checked to be exactly 1. The full system without symmetry
  reduction (163,686 rows, 47,972 unknowns) is refuted too at p = 5, a check independent of the averaging argument.
- **33 vertices: degree 3 is blind to a one-line eigenvalue obstruction.** This graph is excluded because its
  multiplicity would be 88/5, yet at degree 3 it passes at five primes, with an explicit certificate. The 99-graph
  passes every eigenvalue condition, so degree 3 was never likely to see an obstruction there.
- **51 and 73 vertices: the same blindness.** srg(51,10,1,2) and srg(73,12,1,2) are excluded by their irrational
  eigenvalues, and neither is refuted at degree 3 mod 11. Both certificates were checked by `check_pseudo.py`:
  - m = 5: 46,900 rows; `certs/pseudo_m5_d3_p11.json.gz`, 22,087 nonzero values;
  - m = 6: 60,947 rows, core rank 21,333, 2,229 s; `certs/pseudo_m6_d3_p11.json.gz`, 14,717 nonzero values.

  So degree 3 refutes only m = 3 in the whole family. It fails at every m from 4 to 7, impossible or open.

## Cost of going higher

Exact orbit counts (Burnside, checked against every system built):

| Degree | m = 3 | m = 4 | m = 5 | m = 6 | m = 7 |
|---|---|---|---|---|---|
| ≤ 3 | 1,119 | 10,395 | 28,313 | 41,914 | 47,226 |
| ≤ 4 | 16,554 | 644,741 | 4,431,531 | 11,733,980 | 18,024,897 |

At m = 7, degree 5 has 8,856,583,311 orbit unknowns: out of reach.

## Decision

- **Calibrate first.** The deciding experiment is degree 4 on the 33-vertex case: 644,741 unknowns. If degree 4
  cannot refute a graph excluded by its eigenvalues, there is no reason to expect it to refute the 99-graph. The route
  would then be dead at every degree that can be afforded.
- **If the calibration succeeds.** The 99-graph at degree 4 is a sparse linear system with 18 million unknowns mod
  p. It is finite and checkable, but it is a compute job, the kind of route the owner has set aside.
- **Size of the calibration itself.** It is too large for dense elimination in this container. It needs an iterative
  sparse solver (block Wiedemann), roughly hours in compiled code.

## Correction to the verdict

`VERDICT.md` said the large-prime case was predetermined by the record's moment relaxation (S006-16). That does not
hold.
- The record describes S006-16 only as "degree 2 and 3 with triangles", averaged over W(B7). Its source note is not in
  the recovered text.
- At degree 3 that relaxation refutes m = 3 and m = 4. The Nullstellensatz at degree 3 refutes only m = 3. So the
  relaxation has constraints this system lacks (positivity), but it is not shown to contain every degree-3 product
  of the frame axioms.
- The large-prime run at m = 7 was therefore made. It finds no refutation either (above).

## Reproduce

```
D=<work dir>
python3 -I build.py $D 7 3                       # cache/sys_m7_d3.pkl (about 4 minutes)
python3 -I run3.py $D m7_d3 11 5e6 400           # solve; writes cache/pseudo_m7_d3_p11.pkl (about 50 minutes, 8 GB)
python3 -I export_pseudo.py $D m7_d3 11 certs/pseudo_m7_d3_p11.json.gz
python3 -I check_pseudo.py certs/pseudo_m7_d3_p11.json.gz   # independent rebuild and exact check
python3 -I run3.py $D m7_d3 101 5e6 400          # the same at p = 101 (about 47 minutes)
python3 -I export_pseudo.py $D m7_d3 101 certs/pseudo_m7_d3_p101.json.gz
python3 -I check_pseudo.py certs/pseudo_m7_d3_p101.json.gz
python3 -I cert.py . 3 3 101                     # 19-vertex refutation, unfolded over B_3 and checked
python3 -I burnside.py . 2,3,4,5,6,7 4           # orbit counts
```
