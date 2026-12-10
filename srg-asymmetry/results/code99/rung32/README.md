# The g = 32 rung (CODE99.md Corollary 10.3): partial run

Pipeline:
1. `./two_star_dfs_leaves 18 results/code99/two_star_dfs_all.dat results/code99/rung32/partI.txt > leaves18_partI.txt`
   for I = 0, 1, 2. This lists every configuration of joint residual rank ≤ 18 over the 2178 star-swap-reduced
   pair-orbits, which are split into three parts.
2. `python3 scripts/code99_rung32_filter.py WORKDIR` runs the label filter of Proposition 10.6 at m = 18 on each leaf:
   - **SIGN**: a forced count of Lemma 10.5 is negative;
   - **EMPTY**: rank 17–18, all of the kernel forced, and a label has no option;
   - **CODIM1 / CODIM2**: rank 14–16, where every relation space of the allowed codimension fails;
   - **SURVIVE**: passes the filter.
3. `python3 scripts/code99_rung32_survivors.py WORKDIR/filter18_log.txt` runs the skeleton check (CP-SAT) on the
   SURVIVE leaves, and `scripts/code99_rung32_codim.py` handles SURVIVE(codim) leaves.

Status when this was saved (07:40 UTC, 10 December): 676 of 2178 pair-orbits enumerated.
- All 4799 leaves are excluded: 3734 EMPTY, 1061 SIGN, and 4 survivors infeasible in the skeleton check.
- No codim survivors appeared.
- On a separate random sample of 12 pair-orbits, all 4524 leaves were excluded the same way.

If every leaf is excluded, then g ≠ 32, and g ≥ 34.
