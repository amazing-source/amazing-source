# SRG(v,k,1,2): the factor-seven question

Family-level investigation of strongly regular graphs with λ = 1, μ = 2. The five feasible parameter
sets have spectral gaps 3, 7, 9, 21 and 63. The two realized ones are powers of three; the three open
ones are divisible by seven.

- `REPORT.md`: the investigation. Theorems with proofs, computations, assessment, next steps.
- `code/`: scripts. Each claim maps to one script (table in `REPORT.md`, section 9).
- `data/f3coords/`: explicit F₃-affine coordinates for the eight known SRG(243,22,1,2). Row i gives
  the point of F₃⁵ assigned to vertex i of the archive's edge file.

The graph data and the archive of earlier work are in `amazing-source/conway99-map`.
