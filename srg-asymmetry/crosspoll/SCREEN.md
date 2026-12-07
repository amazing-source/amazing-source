# Screening a batch of theorem statements against the object

You get a TSV batch: score, arXiv id, category, form, object type, title, statement (extracted from the PDF by
pdftotext, so formulas may be garbled). You also get the object brief (exact facts about the graph).

For each statement decide, strictly, one class:

- **NA**: does not apply. Its assumptions fail for the object in every form (graph, matrix, eigenspace point set,
  lattice, code, partial quadrangle / hypergraph, critical group, graph state, random walk, Bose-Mesner algebra), or
  it is asymptotic, a fragment, a definition, or too garbled to read.
- **HOLDS**: applies, and with the exact facts its conclusion is automatically true. Nothing new.
- **NEW**: applies and gives a constraint on something unknown (automorphisms, independence or chromatic number,
  p-ranks, critical group, counts of substructures, existence of some substructure). State the constraint exactly.
- **CONTRA**: applies and contradicts the facts, which would mean the graph cannot exist. Recheck twice and show the
  arithmetic.
- **COMPUTE**: applies, but the answer needs a computation you could not finish. Say exactly what to compute.

Work fast: most statements are NA. Use Python (python3 -I) for any arithmetic. Do not browse the web.
Output: write a TSV file with one line per statement: arXiv id, class, one or two sentences (for NEW, CONTRA,
COMPUTE: the exact claim and the check). Then reply with only the non-NA lines.
