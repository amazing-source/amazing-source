# The g = 32 rung (CODE99.md Corollary 10.3): g ≥ 34

Suppose g = 32, so m = 18. Then every line pair has joint residual rank ≤ 18. This directory holds the
complete run that excludes all such configurations.

## Pipeline

1. **Enumeration.** `./two_star_dfs_leaves 18 results/code99/two_star_dfs_all.dat results/code99/rung32/partI.txt >
   leaves18_partI.txt` for I = 0, 1, 2.
   - It lists every configuration of rank ≤ 18 over the 2178 star-swap-reduced pair-orbits, split into three parts.
   - `pair_orbits_done.txt` has the 2178 DONE lines (nodes, leaves, least rank per pair-orbit).
   - There are 2 977 359 leaves: rank 14: 8, rank 15: 145, rank 16: 4430, rank 17: 195 418, rank 18: 2 777 358.
   - The counts of rank ≤ 16 agree with `../two_star_dfs_leaves_T16.txt`.
2. **Filter.** `python3 scripts/code99_rung32_filter.py WORKDIR` applies the label filter of Proposition 10.6 at
   m = 18. Its verdicts are in `filter18_log.txt.xz`, one line `x b r phi verdict` per leaf.
   - The last 133 434 leaves, from pair-orbit (7, 70) on, were filtered with the C++ port
     `scripts/code99_rung32_codimcheck.cpp`. The Python codimension-2 search on the 8 rank-14 leaves does not
     finish.
   - The port gives the same verdict on all 8307 leaves compared: 2947 random leaves of the run, and the 5360 leaves
     of that range that Python had already done.

   | verdict | meaning | leaves |
   |---|---|---|
   | SIGN | a forced count of Lemma 10.5 is negative | 1 552 423 |
   | EMPTY | rank 17–18, all of K forced, a label has no option | 1 411 748 |
   | CODIM2 | rank 14: K, every hyperplane and every codim-2 subspace fail | 8 |
   | CODIM1 | rank 15–16: K and every hyperplane fail | 3053 |
   | SURVIVE(codim1) | rank 16, some hyperplane passes | 57 |
   | SURVIVE | rank 17–18, passes (1 of rank 17: the Hamming configuration) | 10 070 |
3. **SURVIVE(codim1).** `scripts/code99_rung32_codim.py` decides all 57 (`survivors_codim_log.txt`): every candidate
   hyperplane is infeasible (DEAD).
4. **SURVIVE.** Theorem 10.8 (rigidity, `scripts/code99_rigidity.cpp`) excludes all 10 070
   (`survivors.txt`, `survivors_rigidity.txt`).
   - 10 063 have a label with no option of norm 5.
   - 7 have no assignment. One of these is the Hamming configuration: rank 17, both discriminant classes,
     1057 search nodes.
5. **CP-SAT, partial.** `scripts/code99_rung32_survivors.py` puts CP-SAT on the joint skeleton, 120 s per leaf. It
   was run on 6476 of the survivors (`survivors_cpsat_log.txt`):
   - 6448 infeasible: 3068 after the per-vertex bounds, 3159 because a pair cannot be used, 221 by search;
   - 28 UNKNOWN (time limit). These are the most symmetric configurations, with up to 8640 options per label;
     Theorem 10.8 excludes them.

   So CP-SAT alone would not finish this rung. Rigidity does.
6. **Second exclusion of ranks 17–18.** Independently, Theorem 10.8 was run on every leaf of rank 17 or 18
   (2 972 776 leaves):
   - 1 550 958 violate the signs, the same leaves the filter marks SIGN;
   - all others are excluded, by an empty label or with no assignment (7 leaves);
   - for rank 17 both discriminant classes of W_v^⊥ were tried;
   - no leaf was left undecided.
7. **Completeness.** `python3 scripts/code99_rung32_verify.py WORKDIR filter18_log.txt survivors.txt
   survivors_rigidity.txt` checks that:
   - the filter log holds exactly one verdict per enumerated leaf (equal multisets);
   - all 2178 pair-orbits finished;
   - every SURVIVE leaf is excluded by Theorem 10.8;
   - every SURVIVE(codim1) leaf is DEAD.

   Its output is `completeness_check.txt`: ALL LEAVES EXCLUDED.

Since g is even, g ≥ 34.

The leaf files themselves (about 130 MB) are not stored; step 1 regenerates them in about five hours on three cores.
