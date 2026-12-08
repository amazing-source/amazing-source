# Partial quadrangles: the landscape, and why the open cases resist

Working notes, 1 December 2026. Sources: Brouwer & Van Maldeghem, *Strongly Regular Graphs* (book manuscript,
§8.7 and the parameter table of Chapter 12), Bamberg–De Clerck–Durante (arXiv:0812.2871), Calderbank (1982),
and the computations below.

**Update.** Two companion notes now exist:
- [CAMERON_PQ_1975.md](CAMERON_PQ_1975.md): Cameron's paper, read in full.
- [PQ_NONEXISTENCE.md](PQ_NONEXISTENCE.md): the successful nonexistence proofs, Calderbank's classification of
  linear representations, and the hidden-dimension measure of difficulty. It sharpens §3 and §5 below.
- [THREE_AND_SEVEN.md](THREE_AND_SEVEN.md) (8 December): **corrects §3 and §7 below.**
  - The owner's earlier work contains seven more srg(243, 22, 1, 2). They are twisted, hence not linear
    representations, and six of them are not vertex-transitive.
  - So "3/7 = linear/non-linear" describes the known constructions, not the members.
  - The conjecture in §7 item 4 is false as stated.

## 1. Definition

A partial quadrangle PQ(s, t, μ) (Cameron 1975) is a point–line geometry with s + 1 points per line and t + 1
lines per point, two points on at most one line, such that
- a point off a line is collinear with at most one point of it (no triangles outside lines), and
- two non-collinear points have exactly μ common neighbours.

Its collinearity graph is strongly regular with

    v = 1 + s(t + 1) + s²t(t + 1)/μ,  k = s(t + 1),  λ = s − 1,  μ = μ,

and μ ≤ t + 1, with equality exactly for generalized quadrangles GQ(s, t). Conversely, a strongly regular graph
whose neighbourhoods are disjoint unions of cliques K_{λ+1} (diamond-free) is a partial quadrangle. Special
cases:
- s = 1 (lines are edges): the triangle-free strongly regular graphs, including the Moore graphs;
- s = 2: the graphs with λ = 1, including the 99-graph PQ(2, 6, 2);
- μ = t + 1: generalized quadrangles;
- μ = 1: also partial quadrangles, with lines the maximal cliques.

In a partial quadrangle the 4-vertex condition holds automatically (FOUR_VERTEX §2). Local counting is
therefore blind here: every count of small configurations is fixed by the parameters.

## 2. Families with fixed (λ, μ) and their integrality constant

Fix λ = s − 1 and μ, and suppose the eigenvalues r > s′ are integers with d = r − s′. Then
k = μ + (d² − (λ − μ)²)/4, and the multiplicities are integral only if d divides
2k + (v − 1)(λ − μ), a polynomial in d². So

    d | N(λ, μ) := the constant term of that polynomial (times the cleared denominator, up to 2-powers and μ).

When N ≠ 0 the family is **finite**: a Hoffman–Singleton phenomenon (`scripts/pq_landscape.py`).

| (λ, μ) | N | members (v), with status |
|---|---|---|
| (0, 1) Moore | 15 = 3·5 | 10 Petersen, 50 Hoffman–Singleton; **3250 open** |
| (1, 2) | 63 = 3²·7 | 9, 243 exist; **99, 6273, 494019 open** |
| (1, 4) | 91 = 7·13 | 57 does not exist (Wilbrink–Brouwer); **507, 1 074 333 open** |
| (2, 1) | 9 | **400 open** (the famous srg(400,21,2,1)) |
| (2, 3) | 143 = 11·13 | **364, 8 721 076 open** (676 fails the table's other feasibility conditions) |
| (2, 5) | 187 = 11·17 | **232, 15 298 504 open** |
| (2, 9) | 65 = 5·13 | **196, 123 904 open** |
| (1, 8) | 255 | 378 exists (hemisystem PQ(2, 25, 8)); larger members feasible and open |
| (0, 3), (0, 9) | 9, 945 | 162, 266 open, … |

N = 0 occurs for families such as (0, 2), (0, 4), (0, 6), (1, 3) and (3, 5), which are infinite. Full output:
`results/pq/landscape.txt` and `results/pq/finite_families.txt`.

## 3. Why your group's split works: 3 against 7

For λ = 1, μ = 2 the condition is d = r − s′ | 63 = 3²·7 (Brouwer–Van Maldeghem §10.55: (2r + 1) | 63). So
d ∈ {3, 7, 9, 21, 63}:

| d | v | status | free primes | rigid at every prime (Thm 9.12) |
|---|---|---|---|---|
| 3 | 9 | exists (3 × 3 grid) | 3 | not certified (3 ≤ λ + μ) |
| 9 | 243 | exists (coset graph of the ternary Golay code) | 3 | not certified |
| 7 | 99 | open | 7 | yes |
| 21 | 6273 | open | 3, 7 | at 7 only |
| 63 | 494019 | open | 3, 7 | at 7 only |

The two that exist are **linear representations over F₃**. A linear representation of a two-character set in
PG(n − 1, q), with q = p^e, has v = qⁿ and eigenvalues q·hᵢ − |K|, where hᵢ are the two hyperplane intersection
numbers. Their difference is q(h₁ − h₂), and h₁ − h₂ = w₂ − w₁ is a power of p (Delsarte). So r − s′ is a power
of the characteristic. With λ = q − 2 = 1 we get q = 3, so d must be a power of 3: d ∈ {3, 9}. **Every member
with 7 | d is excluded from the cap construction by arithmetic alone.**

*Sharper, and complete* (cited; PQ_NONEXISTENCE §5). Calderbank (1982) classified the caps that give linear
representations, and Bremner–Calderbank–Hanlon–Morton–Wolfskill (1983) solved the resulting equation for q = 3.
The only linear partial quadrangles with lines of size 3 are 9, 81, 243 and 729. Among them, μ = 2 holds exactly
for 9 and 243. So the 3/7 split is precisely "linear / not linear", and the linear side is a theorem, not just
the known examples.

> **Correction (8 December, THREE_AND_SEVEN.md §2, §9).** This is true of linear *constructions*, not of the
> members. At v = 243 there are seven non-linear members besides the linear one (the owner's earlier work). The
> accurate statement is that each 3-member is linear or was built from 3-adic data, while a 7-member can have no
> linear relative at all.

The other known construction, from generalized quadrangles, cannot produce μ = 2 with s = 2:
- deleting a point-perp from GQ(s, s²) gives PQ(s − 1, s², s² − s), which has μ ≥ 6 once s − 1 ≥ 2;
- hemisystems give PQ((q − 1)/2, q², (q − 1)²/2), and μ = 2 forces q = 3, hence s = 1.

So the open members of the family are exactly those that no known construction can reach. They are also rigid
at 7, so a 99-graph would be determined by its 7-ary code, at a prime where no code construction is known. The
known members live at 3, where their ternary code is the construction itself.

The Moore family is different. N = 15 = 3·5; Petersen (d = 3) and Hoffman–Singleton (d = 5) exist and the open
case has d = 15 = 3·5. Moore graphs are never linear representations (v = k² + 1 is never a power of 2 here),
and the two known ones are sporadic group objects.

## 4. The template rule, checked on the whole table

Every partial-quadrangle parameter set with s ≥ 2 that is not a generalized quadrangle, in the
Brouwer–Van Maldeghem table (up to its vertex bound):

| status | v | PQ(s, t, μ) | v a power of s + 1 | construction or note |
|---|---|---|---|---|
| exists | 81 | (2, 9, 6) | yes | Brouwer–Haemers; linear representation, also GQ(3, 9) minus a point-perp |
| exists | 243 | (2, 10, 2) | yes | Coxeter 11-cap in PG(4, 3) |
| exists | 256 | (3, 16, 12) | yes | GQ(4, 16) minus a point-perp |
| exists | 378 | (2, 25, 8) | no | hemisystem (Cossidente–Penttila type, q = 5) |
| open | 99, 115, 196, 232, 329, 364, 400, 495, 505, 507 | various | **no, for all ten** | fits no known template |
| none | 57, 209, 225, 289 | | | Wilbrink–Brouwer; claw/μ = 1 bound; table; Bondarenko–Radchenko |

So every known partial quadrangle with s ≥ 2 is a generalized quadrangle, comes from one (point-perp deletion
or hemisystem), or is a linear representation of a cap. Every open parameter set in range fits none of these
templates. Several of the open ones (99, 196, 232, 364) are rigid at every prime.

## 5. Why the open cases resist

1. *Arithmetic.* Each finite family leaves a few members. The small ones are realised by templates; the large
   ones carry a prime in r − s that the templates cannot produce.
2. *Blindness.* The 4-vertex condition and all small configuration counts are automatic, so counting arguments
   give nothing beyond the parameters, and the parameters pass every spectral test (integrality, Krein,
   absolute bound).
3. *Rigidity.* Most open cases are rigid at every prime: there is no code with freedom to build them from or to
   deform.
4. *Symmetry.* Automorphisms are forced to be small. A 99-graph has at most 3 (Wilbrink: no order 11;
   Behbahani–Lam: only primes 2 and 3; Makhnev–Minakova: the order divides 2·3³·7·11; Crnković–Maksimović: no
   groups of order 6 or 9). An unrefereed 2026 preprint
   argues that it has none, conditional on companion manuscripts; that is not established. A Moore graph of
   valency 57 has |Aut| ≤ 375 (Mačaj–Širáň). So group-based constructions do not apply.

Every construction method is excluded structurally, and every standard obstruction is blind. The successful
nonexistence proofs in this regime were ad hoc: Wilbrink–Brouwer for (57, 14, 1, 4), a rigid, template-free
partial quadrangle; Bondarenko–Radchenko for (289, 54, 1, 12), using the Euclidean representation; and
Gavrilyuk–Makhnev and Kaski–Östergård for (324, 57, 0, 12). Their methods are the natural tools to try on the
open cases.

5. *Slackness* (PQ_NONEXISTENCE §6–§7). Those proofs all rest on an equality: zero or tiny hidden dimension
   (one vertex's neighbourhood determines the graph), or a tight counting inequality. The open cases are slack.
   - The 99-graph is determined by its local structure only up to a hidden 40-dimensional subspace of a
     70-dimensional space.
   - Its only tight configurations are 3×3 grids and, if they exist, Hoffman 22-cocliques.
   - Bondarenko–Radchenko kill graphs by forcing a local symmetry to extend. A 99-graph has at most 3
     automorphisms, so there is almost no symmetry to force.

## 6. How much they are studied

The 1975 paper has about 32 citations in zbMATH. Partial quadrangles are mostly studied through special cases:
- generalized quadrangles (a large field);
- triangle-free graphs and Moore graphs;
- linear representations of caps: Calderbank (1982), Hill's caps, Tzanakis–Wolfskill (1986, 1987). Calderbank
  reduced the classification to y² = 4q^{a/2} + 4q + 1, and Tzanakis–Wolfskill solved it, which finishes the
  classification at the level of parameters (PQ_NONEXISTENCE §5);
- hemisystems: Cossidente–Penttila (2005), Bamberg et al.;
- intriguing sets: Bamberg–De Clerck–Durante (2009);
- the λ = 1, μ = 2 family: Wilbrink (1984), Behbahani–Lam (2011), Minakova and Makhnev, and several arXiv
  preprints from 2023–2026.

## 7. Directions

1. ~~Read Cameron's paper~~: done, CAMERON_PQ_1975.md. The successful nonexistence papers are read in
   PQ_NONEXISTENCE.md. The most tractable open cases by hidden dimension are srg(196,39,2,9) (h = 9) and
   srg(505,84,3,16) (h = 16), both diamond-free.
2. **Abelian Cayley partial quadrangles are linear representations?** If the connection set is a partial
   difference set with partial-quadrangle parameters, Ma-type exponent restrictions might force an elementary
   abelian group of order (s + 1)ⁿ. That would show no open case admits a regular abelian group.
3. **Transfer the successful nonexistence methods.** Apply Wilbrink–Brouwer and the Bondarenko–Radchenko
   Euclidean method systematically to the open λ = 1 members: 99, 115, 495, 507, 6273, 494019, 1 074 333.
4. **A sharper statement.** Conjecture: every partial quadrangle with s ≥ 2 is a generalized quadrangle, derived
   from one, or a linear representation. For s = 1 this fails (Gewirtz, M22, Higman–Sims, Hoffman–Singleton are
   sporadic), so the conjecture is specifically about s ≥ 2. It would imply that the 99-graph, 6273, 494019,
   507, 400, 364, 232 and 196 all do not exist.
   - **False as stated** (THREE_AND_SEVEN.md §9). The seven twisted srg(243, 22, 1, 2) of the owner's earlier
     work are partial quadrangles PQ(2, 10, 2). None of them is a generalized quadrangle, derived from one, or a
     linear representation.
   - A repaired form ("… or obtained from a linear representation by switching") would still exclude the open
     λ = 1, μ = 2 members, whose v are not powers of 3. But it is ad hoc.
   - By Calderbank's classification, the linear representations are a short explicit list (PQ_NONEXISTENCE §5).
   - The conjecture is proved in one family: the g = k family with λ = 1 (Bondarenko–Radchenko), and with λ = 2
     under an extra hypothesis (Mohammadian–Tayfeh-Rezaie).
   - The next case, λ ≥ 3, predicts that only the ovoid graphs on (λ+2)⁴ vertices exist.
