# Rigidity of a line pair, and the anatomy of the g = 32 exclusions (CODE99 §10)

Scripts (in `scripts/`):

| script | what it does |
|---|---|
| `code99_rigidity.cpp` | Theorem 10.8: for a pair of rank m or m − 1, the residual of each outer vertex is fixed by its option; norm and pairwise products give a binary constraint problem over the 60 labels, solved by forward checking |
| `code99_rigidity_check.py` | (a) E symmetric and G = −2(E + wwᵀ); (b) block decomposition of ker E; (c) option lists and compatibility counts of the C++ engine recomputed independently |
| `code99_pair_blocks.cpp` | block shapes (orbits of ⟨μ, ν, φ, ′⟩) and dim ker E_B for leaves |
| `code99_pair_deaths.cpp` | single killer relations and the smallest killing subspace (duality: W kills a label iff W^⊥ misses its option set) |
| `code99_pair_rankdist.cpp` | corank distribution of G for uniform (μ, ν, φ) |

Build: `g++ -O2 -o rigidity scripts/code99_rigidity.cpp` (likewise for the others).

## Files

- `rigidity_check.txt`: output of `code99_rigidity_check.py check_config.txt <dump>`, all PASS. The dump comes from
  `RIGID_DUMP=<dump> ./rigidity check_config.txt 20`.
- `undecided34.txt`: the 46 configurations of rank 20 (m = 20, g = 34) that CP-SAT left undecided after 300 s each
  (random sampling with `sample34.py`, columns k μ ν φ).
  `undecided34_rigidity.txt` (`./rigidity undecided34.txt 20`): 4 have a label with no option satisfying the norm
  condition, 42 have no assignment. Total time under one second.
- `rung32_needed_cpsat.txt`: the 1920 leaves of the g = 32 run that the label filter did not exclude (1518 of rank
  18 that went to CP-SAT, 402 of rank 15–16 handled by the hyperplane check).
  `rung32_needed_cpsat_rigidity.txt` (`./rigidity --leaves ../two_star_dfs_all.dat rung32_needed_cpsat.txt 18`): all
  1518 of rank 18 excluded again (1516 by the norm condition, 2 with no assignment); the 402 of rank ≤ 16 are not
  rigid at m = 18 and are not decided here.
- `rung32_sample60k.txt`, `blocks_rung32_sample60k.txt`: block shapes of 60 000 random leaves of the run.
- `rung32_empty_sample4000.txt`, `deaths_rung32_empty4000.txt`, `killer_examples.txt`: killer statistics for 4000
  random leaves that the label filter excludes.
- `rankdist.txt`: corank distribution for 3·10⁶ uniform configurations (`./rankdist 3000000 7`).
- `rank20_random.txt` (`./rankdist 700000 99 2 out`): 1714 uniform sign-valid configurations of rank 20.
  `rank20_random_rigidity.txt` (`./rigidity rank20_random.txt 20`): all excluded (179 by the norm condition, 1535 with
  no assignment; 1512 at the first branching), about 2.4 s in total.
- `rank22_random.txt` (`./rankdist 40 123 0 out | head -20`): 20 uniform sign-valid configurations of rank 22, run at
  m = 22 (g = 36, where such pairs are rigid and carry no relation). `rank22_random_rigidity.txt`
  (`./rigidity rank22_random.txt 22`): all excluded, with 2.5·10³ to 4·10⁵ search nodes each.

For rank m − 1 the discriminant class of W_v^⊥ enters; the engine tries both classes unless told which (third
argument 1 = square, −1 = non-square), so its exclusions do not depend on that class.

## g ≥ 36 (CODE99 Theorem 10.9, Proposition 10.10)

- `RIGID_SUB=star:P` (or `line:j`, comma-separated) restricts the engine to the outer labels of one star or line. The
  bijectivity of π, π′ is then only required as injectivity.
- `rank22_random800.txt` (`./rankdist 1300 2026 0 out | head -800`): 800 random sign-valid configurations of rank 22.
  `rank22_random800_star0.txt` (`RIGID_SUB=star:0 ./rigidity rank22_random800.txt 22`, run in four quarters): the
  first 729 that were run (187, 183, 173 and 186 of the four quarters of 200) are all infeasible. At g = 36, a generic
  line cannot accommodate the 10 outer vertices of even one star.
- `rank21_random200.txt`: 200 random sign-valid configurations of rank 21 (`./rankdist 3000 7 1 out | head -200`).
  `rank21_random200_star0.txt`:
  - `RIGID_SUB=star:0 ./rigidity rank21_random200.txt 22 -1 2000000` on the first 62, with the class δ = −1 that
    g = 36 forces: 61 infeasible. The 62nd (configuration 25, an outlier with 1031 options per label against a typical
    380) hits the node limit.
  - The first 13 with the other class (δ = +1): 13 infeasible.

  So rank-21 lines are no looser than rank-22 lines at g = 36. An earlier note said otherwise; it came from a run on
  such an outlier that hit the node limit.

