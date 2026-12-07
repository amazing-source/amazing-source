# Reading the arXiv for srg(196,39,2,9)

These are the tools used to fetch and read every arXiv paper from 1 September to 7 December 2026: 130,340 papers,
each with its abstract. The data, about 0.5 GB, is not stored here. Rerun the scripts to rebuild it.

| Step | Script | What it does |
|---|---|---|
| 1 | `harvest.py FROM UNTIL` | Downloads full metadata (title, abstract, categories, comments) day by day from arXiv's OAI-PMH service at oaipmh.arxiv.org. It resumes where it stopped. |
| 2 | `build.py` | Merges the days into `corpus.jsonl`, one record per paper (new ids 2609–2612). |
| 3 | `embed.py` | Embeds title + abstract with a static model (model2vec potion-base-32M; all 130k papers in seconds). |
| 4 | `map.py K` | Builds a K-cluster topic map, and ranks every paper against the 45 problem probes in `probes.txt`. |
| 5 | `kw.py` | Searches every title and abstract for 60 technical notions native to the problem or to a method that could act on it. |

How the corpus was read (December 2026):

- **Titles.** All 23,730 titles in the relevant core and cross-listed categories were read.
- **Abstracts, by machine.** Every abstract was searched by `kw.py`. 927 papers match at least one problem-specific
  notion and 99 match two or more (`reading_list.tsv`).
- **Abstracts, by hand.** About 50 of the closest abstracts were read in full.

The outcome is recorded in [../SRG196_LEADS.md](../SRG196_LEADS.md), in the section on the September–December
2026 reading.
