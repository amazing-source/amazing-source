# g = 36 production pipeline (m = 22)

This folder holds the code that settles the g = 36 rung of the Conway 99-graph programme (CODE99 §10). The aim is to
refute every line configuration class (μ, ν, φ) at m = 22. A class is refuted by one of two things:

- the free discriminant filter, which kills rank-22 classes whose Gram has a square discriminant;
- an infeasible star CSP (Theorem 10.8 rigidity and its radical extension for ranks below 22).

## Components

| file | what it does | validation |
|---|---|---|
| `enum36.cpp` (+ `common.h`, `rank_simd.h`) | Outputs every Γ0×S3 class exactly once. Γ0 = S6≀Z2 and S3 = ⟨swap, rot⟩. Sign-invalid classes (Lemma 10.5) are skipped. Each class is tagged R22 / DISC / R21 / R20 / R19- by the rank and discriminant class of its 24×24 Gram. Runs at about 1.9·10⁷ classes/s/core, about 2.1 CPU-hours for all 2178 orbits. | `bf36.cpp`, an independent brute force: exact on all synthetic 6-, 8- and 10-point cases and on 14 real 12-point orbits (1.39·10⁹ classes). Tags checked against the reference rank on 1.5·10⁷ leaves. Totals match r04's sampled estimate and Burnside's count. |
| `route36.cpp` | Splits the `enum36 -stream` output. R22 classes go to `fast22p_prod`; R21/R20/R19- classes go to `radfast`. `K M` keeps every M-th class, offset K, to make parts. | Tags agree with both engines' own rank/disc computations on all 4,697 leaves checked from orbit (2,426), DISC included. |
| `fast22p.cpp` | Rank-22 star engine (r02 constraint set plus the sound OCN common-neighbour filter). Searches stars in r02 score order. Prints INFEASIBLE only with a refutation, otherwise ESCALATE. | Identical verdict, star and node counts against fast22b on 28,600 configs; identical verdicts and stars against the r02 engine. Self-tests: 53.7M fused children and 114M relaxed probes, 0 mismatches. |
| `radfast.cpp` | Ranks 21, 20, 19 (radical pivot set J, Π enumeration, Witt symmetry filter on the free part C). Production mode searches stars and falls back to a full 60-label search, else prints LIMIT. | `imp` mode reproduces imp20 node for node on about 1,600 subsets and about 300 full configs. Production verdicts are unchanged by the round-2 speedups (761 configs). |

`build.sh` builds the binaries; `fast22p_prod` and `radfast` are profile-guided builds trained on `train22.txt` and
`train_rf.txt`.

The other scripts:

- `selftest.sh` runs seven fixed parts and compares them with `selftest_expected.txt`.
- `run_part.sh X B K M OUT` runs part K of M of pair-orbit (X, B). It streams R22, R21 and R20 leaves to the engines and only counts R19- leaves.
- `tail.sh X B OUT` settles an orbit's R19- leaves in a separate phase. They are about 3·10⁶ in total, about 2·10⁻⁵ of all classes, and need radfast's rank ≤ 18 support.
- `make_shards.py TALLY N OUT` cuts the run into parts of about 1.5 CPU-hours and deals them out to N cost-balanced work lists.

## Measured cost (one core, Xeon @ 2.3 GHz, AVX-512)

| tag | classes | cost per class | total |
|---|---|---|---|
| R22 | ≈ 6.5·10¹⁰ | 0.79 ms | ≈ 590 CPU-days |
| DISC | ≈ 6.5·10¹⁰ | 0 (killed by the discriminant) | — |
| R21 | ≈ 2.2·10¹⁰ | 0.87 ms | ≈ 220 CPU-days |
| R20 | ≈ 4.9·10⁸ | 12.6 ms | ≈ 71 CPU-days |
| R19- | ≈ 3·10⁶ | 24 ms generic; about 1 s in symmetric orbits | a few CPU-days |

## Output and completeness check

Each part writes `oX_B_pK_M.sum`. The line contains:

- the orbit's enum36 tallies, with an order-independent checksum `chk`;
- the part's routed counts per tag;
- the engines' verdict counts.

A part is `OK` iff every routed R22, R21 or R20 class got INFEASIBLE from its engine. Lines that were not refuted (ESCALATE,
LIMIT) are kept in full in `*.nonref`.

An orbit is complete iff:

- all M parts are present;
- the part counts sum to the orbit tallies;
- every part is OK, or each of its `nonref` lines has been settled separately;
- its `tail.sh` line `TAIL X B OK` exists (all R19- leaves refuted).

g = 36 is excluded once every orbit in `orbits_all.txt` is complete. Classes tagged DISC are rank-22 configurations whose
Gram discriminant is a square, which the discriminant of W_v^⊥ forbids at m = 22.
