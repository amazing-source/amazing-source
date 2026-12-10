# b3-symplace: do symmetric line pairs place a star at g = 36?

Answer in one line (observed): **no.** Symmetric rank-22 pairs fail the single-star test exactly like random ones. No pair of rank 22 or 21 (symmetric, structured or random) placed even the 10 outer vertices of one star, so no line or full-60 test was ever reached.

## Method
- `rigidity` (engine, built from `code99_rigidity.cpp`) reproduced `rank22_random800_star0.txt`: cfg 1-3 INFEASIBLE with 348198, 264069, 38431 nodes, as in the repo.
- `gen.cpp` (`./gen seed attempts ngens maxorder [preset]`) generates configurations invariant under 1 or 2 random elements (π, s) of S6≀Z2 × <swap>. Invariance is imposed by orbit propagation in a randomised DFS over μ, ν, φ. The swap acts as (μ, ν, φ) -> (ν, μ, φ^-1), conjugated by π. Orders 2-12 occurred; the element orders actually used are in the tags (o2..o12, `s` = with swap). Each configuration is sign-checked (Lemma 10.5), has its pair rank computed (mod 7, same G as the engine), and its **exact stabiliser order** in the full group of order 92160 computed by brute force.
- Preset flags give structured families: μ=′ (flat), μ=ν=′, φ=id, φ=′, μ=ν of type 2³ (random line pairing and crossing), and combinations.
- Data are in `data/`: `all.txt` and `uniq_all.txt` (27540 distinct symmetric configurations, columns `tag rK stabS mu nu phi`), `sym_r22/21/20.idx` (the three rank buckets: 6387 / 8628 / 6716 configs), samples `s40.idx`, `s21.idx`, `fam_pre*.idx`, and all engine outputs `res_*.txt`.

## Results

**Rank vs symmetry (observed, 27540 configs).** Rank distribution of symmetric samples: r14:17, r15:8, r16:84, r17:604, r18:1587, r19:3509, r20:6716, r21:8628, r22:6387. The largest stabiliser seen at rank 22 is 24 (stabiliser orders 2, 3, 4, 6, 8, 12, 24 occur; 24 is transitive on the 12 points). Stabiliser ≥ 32 never occurred at rank 22 in this sample (the 2-generator search, with element orders up to 12). Rank 21 reaches stab 144, rank 20 reaches 768. So symmetry lowers rank, and a pair of rank 22 is never very symmetric. Rank ≤ 20 pairs are not rigid at m = 22 (n ≥ 2 free dimensions, Prop 10.10) and the engine does not test them; they are the only place symmetric configs differ from random at g = 36, and that needs the three-star argument, not this test.

**Single-star test at m = 22, rank 22 (`RIGID_SUB=star:P`, node limit 600000).**

| set | tested | INFEASIBLE | LIMIT | FEASIBLE |
|---|---|---|---|---|
| random (repo) | 729 | 729 | 0 | 0 |
| symmetric, stab 2/3/4/6/8/12/24, P=0 | 161 | 160 | 1 (stab 24) | 0 |
| symmetric, stab 8/12/24, other P-orbit reps of the stabiliser | 60 | 60 | 0 | 0 |
| flat μ=ν=′, φ random | 25 | 25 | 0 | 0 |
| μ=′ only | 25 | 25 | 0 | 0 |
| φ = id | 25 | 25 | 0 | 0 |
| φ = ′ | 25 | 25 | 0 | 0 |
| μ type 2³ | 25 | 25 | 0 | 0 |
| μ=ν type 2³ | 25 | 25 | 0 | 0 |
| μ=′, φ=id (preset 5, rank 22 members) | 13 | 13 | 0 | 0 |

An earlier run (node limit 300000, 60 stab-12 configs) gave 43 INFEASIBLE and 17 LIMIT; the LIMITs are budget artefacts, since random configs have the same node counts (median 1.0e5, 90th percentile 2.6e5, max 5.7e5), and the 600000 run on a different stab-12 sample left none. Node counts are similar for symmetric and random pairs; the symmetric ones do not become easy.

**Rank 21 (m = 22, both discriminant classes tried).** Random: 60 configs (120 verdicts), all INFEASIBLE, median 1.0e5 nodes. Symmetric: 22 configs reached by the time limit, 21 INFEASIBLE (some only after 1.4e6 to 5e6 nodes), 1 LIMIT at 6e6 nodes (stab 12). Symmetric rank-21 pairs have more options per label (median 644 vs 388) so the search is about 4 times harder, but I found no solution. Note the brief says a rank-21 star is "placeable in general"; I did **not** see that for random rank-21 pairs (60/60 infeasible at P=0). Possibly that statement referred to a different m or to the line-pair-without-sign condition; I did not chase it.

**Lines and the full 60.** Never reached: no configuration passed a single star, so line tests and the full CSP were not run. In particular the Hamming configuration (μ=ν=′, φ=id, rank 17) is not rigid at m = 22 and is outside the engine's reach; the flat rank-22 relatives (μ=ν=′, other φ) fail the star.

## Characterisation (what the data say)
- Observed: rank 22 forces a small stabiliser (≤ 24 in sample); max-stab rank-22 configs are as infeasible as random ones.
- Observed: for rank 22 and 21, the single star fails whether or not the configuration is symmetric, flat, φ-fixed or 2³. The hypothesis "stars are placeable only for symmetric rank-22 lines" is **refuted in the weak form**: there is nothing for symmetry to select, since the set of configurations that place a star is empty in all ~600 tested.
- Heuristic: infeasibility comes from the local counting/norm constraints (norm-5 and ±1 products on the 10 outer vertices), which are not sensitive to automorphisms of the pair; the mod-7 Gram becomes degenerate (rank drops) only with symmetry, which exits the rigid regime rather than entering a feasible one.

## Conjecture (tested only as far as above)
*At m = 22, a rank-22 or rank-21 pair admits no star (so the pair cannot occur in a g = 36 graph).* If true this would give g ≥ 38 from pairs of rank ≥ 21 alone, leaving only pairs of rank ≤ 20 (all with n ≥ 2 and strong symmetry bias: the symmetric ones do dominate low ranks) for g = 36. Evidence: 0 of ~1,200 configurations feasible, vs 0/729 random. Not proved; sampling is a vanishing fraction of 10^12.

## Honest assessment
This lever gives a negative result for "consistency forces symmetry": the engine's star test at rank 22 is a uniform wall, not a symmetry detector. The positive correlation is only symmetry -> low rank, which is a statement about the Gram G (heuristic: an automorphism of order p gives a G-invariant splitting of F_7^24, and kernel dimensions add per isotypic block). The genuinely open region at g = 36 is rank ≤ 20, where the engine needs the n-dimensional correction of Prop 10.10; there symmetric (large-stabiliser) pairs are exactly the abundant ones, so a Track-B closure should treat those with the three-star Gram, not with this test. Limits: sampling by randomised DFS is not uniform on symmetric configurations; classes of stab ≥ 32 at rank 22 may exist but were not found; only P in stabiliser orbit reps of P=0..8 tested for the large-stab sets; line and full tests not applicable.
