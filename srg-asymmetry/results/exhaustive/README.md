# Exhaustive lists behind the small values of A(n) (THEORY.md V.5)

The extension method (`scripts/extend.c`) starts from all graphs on 10 vertices with minimum
separation ≥ 2. These come from `nauty-geng 10` filtered by `scripts/minsep.c`. Each step adds one
vertex in every way that keeps the separation bound, and removes isomorphs with `nauty-labelg | sort -u`.
A graph on n+1 vertices with minimum separation ≥ t has every vertex-deleted subgraph at ≥ t−1,
so the method is complete. It reproduces the geng counts at 9 vertices (43 graphs at ≥ 3) and at
11 vertices (986 graphs at ≥ 4, from all 1,018,997,864 graphs).

| file | content | count |
|---|---|---|
| ceiling_n10.txt | graphs on 10 vertices with min separation 4 | 18 (all symmetric) |
| ceiling_n11.txt | graphs on 11 vertices with min separation 4 (geng, exhaustive) | 986 (336 asymmetric, all with A ≤ 3) |
| ceiling_n12.g6 | graphs on 12 vertices with min separation 5 | 1 (Paley(13) minus a vertex, as Theorem V.1 says) |
| sep5_n13.g6 | graphs on 13 vertices with min separation 5 | 272 (138 symmetric, the rest A ≤ 4) |
| ceiling_n14.g6 | graphs on 14 vertices with min separation 6 | 46 (all symmetric) |
| ceiling_n22_found.txt | graphs on 22 vertices with min separation 10 found by `septabu` (not exhaustive) | 3 |

Intermediate list sizes: 2,412,552 graphs on 10 vertices at ≥ 2, 8,055,130 on 11 at ≥ 3, and
1,931,213 on 12 at ≥ 4. They are not stored; rerun with
`geng -q 10 | minsep 2 | cut -d' ' -f1 | extend 3 | labelg -q | sort -u | extend 4 | ...`.
