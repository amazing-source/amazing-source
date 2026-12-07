# Cross-pollination engine

Pair theorems from every field with every form of one object, and keep only the pairs that say something.

1. `fetch_fulltext.py`: full texts of all arXiv papers (September to November 2026, from arXiv's public bulk copy),
   reduced per paper to theorem-type statements, result sentences and number fingerprints of the object. Small files
   first. Runs detached and resumes where it stopped.
2. `heads.py`: the corpus's own list of object types ("Let X be a ...", "For every ...", "There is no ...").
3. `marks.tsv`: which of those types the graph can be, and the construction that makes it one: the graph itself,
   its matrices, eigenspace point sets, lattices, codes, partial quadrangle, incidence (LDPC Tanner) graph,
   line-intersection graph, sandpile group, graph state, random walk, block design, shift of finite type, and so on.
4. `forms.py`: exact numbers for every form (`objects/srg99.json`, `objects/srg196.json`); `objects/brief_srg99.md`
   is the fact sheet used for checking.
5. `pull.py`: for each statement about a marked type, reject it if it is garbled, asymptotic, or assumes a property
   that this form of the graph lacks (per-form tables). Then rank it: nonexistence results first, and statements
   about quantities that are unknown for the graph (automorphisms, colourings, partitions, p-ranks, ...) above
   statements about quantities the parameters already fix.
6. Screening (`SCREEN.md`): batches of ranked statements are checked against the fact sheet and classified as
   NA (does not apply), HOLDS (automatic), NEW (a constraint on an unknown), CONTRA (would rule the graph out) or
   COMPUTE (needs a computation). NEW facts go back into the fact sheet, and the loop runs again.
7. `routes.py`: every result in the corpus that proves a finite object does not exist, any field, tagged by
   technique. Each is screened for whether its technique transfers (NO / MAYBE / YES).
8. `kpoint_fixed.py`, `kpoint3.py`, `kpoint4.py`: the first transferred technique (projected Gegenbauer
   positivity), at every reference configuration of up to 4 vertices. `../scripts/gegen_blocks.py` adds it to the
   repo's order-8 and order-9 counting programs (checked end to end by `../scripts/test_gegen_blocks.py`), and
   `line_delsarte.py` applies the plain Delsarte version to the line vectors (see `RESULTS.md`).
   `../scripts/order10_pdlp.py` then takes the counting machinery itself one level up (order 10).

Results of round 1: `RESULTS.md`.
