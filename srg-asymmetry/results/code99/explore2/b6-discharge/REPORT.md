# b6-discharge: can global counting give a small unavoidable class of line configurations?

**Verdict: no.** Every global count I can derive, or that the repo's LP/SDP work supplies, bounds the twist n3 from
BELOW (n3 >= 1600, i.e. flat slots <= 61.5%). The pigeonhole classes this produces ("some configuration has total flat
count <= t") contain essentially ALL 10^12 configurations. Making a class small would need an UPPER bound on n3 (a
forced amount of flatness); the LP allows n3 = 4158 (no flat slot at all), so no such bound exists at order <= 10.

## 1. Local invariants and exact global sums (all PROVED, and checked)

Notation: config (v, L = {v, x, x'}); points P in 0..11; B: P -> P'. A line M = {v, P, P'} is *flat at the edge vx* iff
(x;P) ~ (x;P'), i.e. mu(P) = P'. Flat slots F_mu = #{lines flat at vx} (the fixed points of mu∘B come in pairs), F_nu likewise,
F_phi = #{mu-pairs {P, mu P} with nu(phi P) = phi(mu P)} (flat at xx'). fix = #{P : phi(P) = P}.
Slots: 693 edges x 6 = 4158; Flat = 4158 - n3; a prism (two disjoint lines with 3 edges between them) has 3 flat slots, so
#prisms = Flat/3 (TWIST99 §5.1).

* **(I1)** sum over the 693 configs of (F_mu + F_nu + F_phi) = 3·Flat. Proof: an edge of a line L is the mu/nu-edge of
  the configs at its two endpoints and the phi-edge of the config at the opposite vertex.
* **(I2)** sum over configs of fix(phi) = 6·#prisms = 2·Flat. Proof: phi(P) = P iff the triangle {P, (x;P), (x';P)} is a
  line, i.e. L and that line form a prism with rungs vP, x(x;P), x'(x';P). Each prism arises from 3 vertices on each of its two lines.
* **(I3)** sum (3·fix − 2·F) = 0, and sum (F_mu + F_nu − 2F_phi) = 0 (from I1 and I2). These are exact zero-mean statistics.
* The transport type of an edge (cycle type of the union of mu and B, TWIST99/CODE99 §7) is a partition of 6 with
  sum k·n_k = 6 per edge. n_1 is the flat count. A k = 2 cycle (lines M1, M2 at v; N1, N2 at x) is a 10-vertex induced configuration,
  so k >= 2 counts enter only through the order-10 LP, which I did not run.
* Degrees inside the 39-vertex config are constant (4 for points and star vertices), so cherry counts are fixed; per-vertex pentagon and
  closed-walk counts are polynomials in A, hence constant. They give no varying statistic. The 4-cycle count inside a config is not an
  n3-function: how many configs contain a given 4-cycle depends on outside vertices.

**Verification** (`verify_identities.py`, direct graph enumeration, no use of the formulas): I1 and I2 and Flat = 3·prisms hold
exactly on Paley(9) (N = 2), BvLS(243) (N = 11), T(7) (n3 = 6174, flat = 0) and the mixed geometry T(5)×H(2,3)
(n = 675, Flat = 14850, 4950 prisms, sum F = 44550, sum fix = 29700). The first two are fully flat, T(7) is fully twisted, and only the last
tests I1/I2 non-trivially.

## 2. Pigeonhole thresholds and class sizes (OBSERVED, random sampling; `cfgstats.cpp`, 2·10^7 samples)

Sign-valid configs (the repo's local validity filter): **78.8%** of all (mu, nu, phi). Up to symmetry about 8.7·10^11.
Random valid config: E F = 1.42, E fix = 1.02, E(3 fix − 2F) = +0.23 (sd 3.85).

| statistic | forced by | pigeonhole class | fraction of valid configs | size (up to sym.) |
|---|---|---|---|---|
| F <= 11 | n3 >= 1600 (I1) | "some config has F <= 11" | 1 − 2·10^-7 | ~8.7·10^11 |
| fix <= 7 | n3 >= 1600 (I2) | "some config has fix <= 7" | 1 − 10^-5 | ~8.7·10^11 |
| 3 fix − 2F >= 0 | I3, exact mean 0 | "some config has S >= 0" | 0.568 | 4.9·10^11 |
| 3 fix − 2F <= 0 | I3 | | ~0.43 + ties | ~4·10^11 |
| F = 0 and fix = 0 (IF n3 = 4158 were forced) | hypothetical | | 0.092 | 8·10^10 |
| F = 0 (same hypothetical) | | | 0.249 | 2·10^11 |

Even the best hypothetical case (full twist forced, which is false to prove) leaves ≥ 8·10^10. In the other direction, a class of
size <= 10^8 (fraction ~1.1·10^-4) would be {F >= 8} (frac 1.9·10^-4) or {fix >= 8} (frac 1.2·10^-5). To make these unavoidable one needs mean F >= 8
(i.e. Flat >= 44%, n3 <= 2330) or mean fix >= 8 (Flat >= 2772, n3 <= 1386). The latter even contradicts n3 >= 1600. The proven bounds point the other way:
mean fix <= 7.38 and mean F <= 11.07 only.

## 3. Why the LP/SDP counts cannot help (OBSERVED + HEURISTIC)

* Order-8 LP (`lp_types.py`; polytope of 9 free parameters, exact `local_counting.solve`): for each of 1207 types of order 5..8 I computed the
  min and max density over the polytope. At order 7, 189/208 (and order 8, 743/916) have min > 0, and the median min/max ratio is 0.98
  (order 7) and 0.89 (order 8). So almost all local type densities are already pinned within a few percent, i.e. equal to
  the values every srg(99,14,1,2) must have, and random configs are consistent with them. Only twist-related types (173 of 916
  at order 8 have min = 0) vary, and they vary over the whole range of n3.
* TWIST99 order 9/10: n3 in [1600, 4158], prism-free face feasible at order 10 (floating point). The range of every
  line-level statistic that is a function of n3 is therefore [0-ish, 61.5%] flat, which contains the generic value (9% flat).
* I3 has forced mean 0, random mean +0.23 (0.06 sd): classes are about half of everything. Wherever a count is forced exactly
  (closed walks, pentagons, cherries, degrees) generic configs already agree; wherever it is free (twist) the LP interval contains the generic value.
* Vertex-level: the 14 transports at v average <= 61.5% flat (trivial). The fixed A2-spectrum (Thm 10.9) gives per-vertex closed-walk identities,
  but their terms involve outer-outer adjacencies not visible in (mu, nu, phi); that is what the rigidity engine handles.

## 4. Best statement

* Best unavoidable class from counting: valid configs with F <= 11 and fix <= 7 (and S >= 0 or <= 0 as wanted): ~4.9·10^11 to 8.7·10^11, i.e. no reduction.
* The only rigorous consequence is the removal of the very flat tail (F >= 12, fix >= 8: 10^-7..10^-5 of the space), already covered by the rank <= 18 work.
* Structural reason (heuristic): a hypothetical 99-graph with n3 = 4158 (prism-free, all transports twisted, like T(7) locally) is consistent
  with all subgraph-count identities and PSD conditions up to order 10. A pigeonhole built from such counts is a linear functional of the LP point, so it
  cannot beat the minimum over a feasible set containing the generic point. Excluding generic configs needs global rigidity (route 2), not counting.

## 5. Leads / honest caveats

* An order-10 flag LP with k >= 2 transport-cycle counts as objective was NOT run (too heavy); unlikely to move far, for the reason above.
* The validity filter (78.8%) removes only a factor 1.27.
* Corank k of random configs (rankdist, 2·10^6): 85%/14%/0.3%/10^-5 for k = 0/1/2/3, so the surviving mass is rank 22.

Files: `verify_identities.py`, `cfgstats.cpp` (+`cfgstats_20M.txt`), `lp_types.py` (+`types_lp_N7_M8.pkl`), `rankdist` (repo code, compiled).
