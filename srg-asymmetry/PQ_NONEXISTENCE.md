# How partial quadrangles have been ruled out, and why the 99-graph escapes

Reading notes, 1 December 2026. They continue PARTIAL_QUADRANGLES.md and CAMERON_PQ_1975.md.

**Read in full** (all freely available):
- H. A. Wilbrink and A. E. Brouwer, *A (57,14,1) strongly regular graph does not exist*, Mathematisch Centrum
  report ZW 121/78 (1978); Indag. Math. 45 (1983) 117–121. [CWI copy](https://ir.cwi.nl/pub/6822).
- M. Milošević, *An example of using star complements in classifying strongly regular graphs*, Filomat 22:2
  (2008) 53–57: a computer reproof of the same result.
- A. V. Bondarenko and D. V. Radchenko, *On a family of strongly regular graphs with λ = 1*, J. Combin. Theory
  Ser. B 103 (2013) 521–531, [arXiv:1201.0383](https://arxiv.org/abs/1201.0383).
- A. Mohammadian and B. Tayfeh-Rezaie, *On a family of diamond-free strongly regular graphs*,
  [arXiv:1303.0473](https://arxiv.org/abs/1303.0473) (2013).
- R. Calderbank and W. M. Kantor, *The geometry of two-weight codes*, Bull. London Math. Soc. 18 (1986) 97–122
  ([Kantor's copy](https://darkwing.uoregon.edu/~kantor/PAPERS/2-WeightCodes.pdf)). Calderbank's 1982
  theorem and the Tzanakis–Wolfskill result are quoted from here.

- H. A. Wilbrink, *On the (99,14,1,2) strongly regular graph*, in *Papers dedicated to J. J. Seidel*, EUT Report
  84-WSK-03 (1984) 342–355 ([PDF of the volume](https://pure.tue.nl/ws/files/2449333/256699.pdf); the
  research.tue.nl file link cited on Wikipedia is dead). See §7a.

**Not read.** Behbahani–Lam (2011); Cameron–Goethals–Seidel (1978); Calderbank (1982) and Tzanakis–Wolfskill
(1987) themselves.

**Computations.**
- `scripts/pq_tightness.py` → `results/pq/tightness.txt`.
- `scripts/nls_family_count.py` → `results/pq/nls_family_count.txt`.
- `scripts/hidden_dim_check.py`: checks on graphs that exist.

Status labels as in CODE99.md: **proved**, **observed** (computation), **cited**.

## Summary

1. **Every partial-quadrangle nonexistence proof we know rests on an equality** (§1–§4, §6).
   - One vertex's neighbourhood determines the whole graph (hidden dimension 0): (289,54,1,12) and the
     diamond-free (676,108,2,20).
   - Or the hidden part is tiny, 4 dimensions: (57,14,1,4).
   - Or a counting inequality is tight: (57,14,1,4) again.
   - Or a divisibility or Krein condition fails outright: (209,16,3,1), (225,56,1,18).
2. **Bondarenko–Radchenko prove "rigidity forces symmetry"** in its purest form (§3).
   - When the neighbourhood of a vertex spans an eigenspace, the obvious local symmetry (swap the two other
     points on every line through the vertex) is forced to extend to an automorphism.
   - These reflections then turn the vertex set into a vector space over F₃, and arithmetic finishes.
   - This is the mechanism Conjecture S posits, proved in the regime where nothing is hidden.
3. **The 99-graph is the exact opposite** (§7).
   - Its neighbourhood structure is as symmetric as possible: 645 120 local symmetries, and the reflection
     exists as a permutation for free.
   - But it determines the graph only up to a hidden 40-dimensional subspace of a 70-dimensional space.
   - A 99-graph has at most 3 automorphisms (Behbahani–Lam; Makhnev–Minakova; Crnković–Maksimović), so that
     subspace is fixed by at most 3 of those symmetries.
   - Bondarenko–Radchenko kill graphs by forcing symmetry; the 99-graph has almost none to force.
4. **One family, three papers, one Diophantine equation** (§5).
   - The g = k family contains Cameron's Theorem 5 (λ = 0), Bondarenko–Radchenko (λ = 1) and
     Mohammadian–Tayfeh-Rezaie (λ = 2).
   - It is exactly case (5) of Calderbank's 1982 classification of caps; its linear members are the solutions of
     Tzanakis–Wolfskill's equation x² = 4q^{a/2} + 4q + 1.
   - With this, Cameron's problem (a) is solved at the level of parameters. Only one parameter set is open: a
     430-cap in PG(6,4), i.e. srg(16384,1290,2,110).
   - For λ = 1, problem (b) is solved: every graph with these parameters is linear.
   - The (1,2) family's linear members are exactly 9 and 243. That is a theorem, sharper than the Delsarte
     argument of PARTIAL_QUADRANGLES §3.
5. **Targets** (§8).
   - The open parameter sets with the smallest hidden dimension: diamond-free srg(196,39,2,9) (h = 9,
     star-complement gap 9) and srg(505,84,3,16) (h = 16).
   - The g = k family for λ ≥ 3.
   - A coclique case split for the 99-graph.

---

## 1. Wilbrink–Brouwer: two counting lemmas at equality

**The proof** (checked line by line; correct).
- *Lemma 1.* For an induced subgraph H with N points, M edges and degrees dᵢ, let x_i count the outside points
  with i neighbours in H. Three counts give Σx_i, Σix_i and Σ C(i,2)x_i. Then Σ (i−1)(i−2)/2 · x_i ≥ 0. Equality
  forces every outside point to have 1 or 2 neighbours in H.
- *Lemma 2.* This is Hoffman's coclique bound V ≤ v(−s)/(k − s). At equality, the outside points are the blocks of
  a 2-(V, K, μ) design on the coclique.
- *Case A* (a 15-coclique exists, the Hoffman value). It gives a 2-(15,5,4) design with 42 blocks.
  - Block-only triangles force at least 4 disjoint blocks. The intersection counts force x₄ = 0 and
    x₀ + x₃ = 6.
  - A short configuration argument then gives two blocks with 5 common neighbours, but λ, μ ≤ 4.
- *Case B* (no 15-coclique).
  - Lemma 1 holds with equality for any 6-vertex cubic subgraph (K₃,₃ or prism): 66 − 15 = 51 = n − N. It
    would produce a 15-coclique, so there is none.
  - A group-divisible-design argument on Γ(∞) (7 groups of size 2, blocks of size μ = 4) then finishes the
    proof by pigeonhole: 42 blocks, but only C(7,4) = 35 sets of 4 groups.

**What it needs.** Both cases live on equalities, and they exist because μ = 4 is large next to k = 14.

**Transfer** (computed, `pq_tightness.py`).
- For a 99-graph, Lemma 1 is tight for the 3×3 grid: slack 0, and every outside vertex has exactly one
  neighbour in the grid. That is TWIST99 Lemma 1.1, the same argument. For the prism the slack is 30, and
  K₃,₃ cannot occur at all (μ = 2).
- The Hoffman bound is 22. A 22-coclique would make the 77 other vertices the blocks of a 2-(22,4,2) design.
  - Such designs exist; the necessary conditions are sufficient for block size 4 (Hanani).
  - The analogue of Case A gives intersection numbers (x₀, x₁, x₂) = (30, 40, 6) with x₃ = x₄ = 0, so no
    contradiction appears at this level.
  - Whether a 99-graph contains a 22-coclique is open. This case is not new: the separate C1 program
    (repository amazing-source/conway99-c1, notes 171–172, "the Q-lattice route for α = 22") studied it. There
    the lattice genus gives no contradiction.

## 2. Milošević: star complements

A star complement for an eigenvalue θ of multiplicity m is an induced subgraph on v − m vertices without θ as an
eigenvalue. Given one, every other vertex is determined by its adjacencies to it (Reconstruction Theorem). For
(57,14,1,4), θ = 2 has m = 38, so the star complement has 19 vertices: N[u] ∪ {v} (16 vertices) plus 3 more.
- Of the 3720 extensions, no compatibility graph has the required 38-clique; the largest has 31.
- Correct as described. It is a computer proof that depends on the star-complement gap, the number of
  vertices beyond N[u]: here 19 − 15 = 4.
- For the 99-graph the gap is min(99 − 54, 99 − 44) − 15 = **30**. That is far out of reach.

## 3. Bondarenko–Radchenko: a local symmetry forced to extend

The family is srg((n²+3n−1)², n²(n+3), 1, n(n+1)), the λ = 1 graphs whose negative eigenvalue −(n²+2n−1) has
multiplicity g = k. Members: 9 (3×3 grid), 81 (Brouwer–Haemers), 289 (n = 3), 729 (Games graph), …

**The proof, in our language** (checked; correct).
1. *Nothing is hidden.*
   - The k neighbour vectors of v∞ in the g-eigenspace have a non-singular Gram matrix. Since g = k, they form a
     basis.
   - So every vertex vector is a fixed combination (their (4)) of x_{v∞}, the neighbours in A(u) = μ-set, and
     their line-partners B(u).
   - In FOUR_VERTEX Lemma 9 this is the case R = 0: the graph is a function of its local data at one vertex.
2. *The local symmetry exists.* Let σ swap the two other points on each line through v∞.
   - Inner products translate into the identity n|A(u) ∩ A(w)| + |A(u) ∩ B(w)| ∈ {n + 1, n(n+1)}.
   - Counting, plus one linear-independence estimate (their (8), by a 3 × 3 quadratic form with negative
     determinant), gives a unique w with A(w) = B(u) for every u.
3. *It extends.* Since the vectors are determined by the μ-sets, σ preserves every inner product, so σ is an
   automorphism (Proposition 1). It fixes only v∞.
4. *Reflections make a vector space.* The reflections σ_v satisfy σ_u(v) = σ_v(u) and gσ_ug⁻¹ = σ_{g(u)}.
   Also (σ_uσ_v)³ = 1 and (σ_vσ_wσ_u)² = 1 (Lemmas 2–3; diameter 2 is used once). Setting u + v := σ_{v₀}(σ_u(v))
   makes V a vector space over F₃, and Γ is a Cayley graph on F₃^m whose connection set is ± a cap
   (Proposition 2).
5. *Arithmetic.* v = 3^m gives (2n+3)² − 13 = 4·3^{m/2}, which has only the solutions n = 1, 2, 4 (Bremner,
   Calderbank, Hanlon, Morton, Wolfskill 1983). So 289 does not exist. Hill's uniqueness of the 56-cap then makes
   the Games graph unique.

*Minor points.*
- The basis claim fails for n = 1: there 1 + p − 2q = 0, so the Gram matrix is singular. The paper fixes n ≥ 2 in
  §3, which is fine.
- Lemma 2(i) uses uniqueness (m₀ = 1) from inside the proof of Proposition 1. This is correct, but the
  dependence is not flagged.

**Why this matters for Conjecture S.** Step 3 derives a non-trivial automorphism from spectral rigidity alone
(no group assumed), in a family where the 4-vertex condition holds automatically. It is a proved instance of
"rigid ⟹ symmetric". It works because nothing is hidden: in Lemma 9's terms, a local automorphism extends
exactly when it preserves R, and here R = 0.

## 4. Mohammadian–Tayfeh-Rezaie: the same for λ = 2

The family is srg((n²+3n−2)², n(n²+3n−1), 2, n(n+1)), diamond-free, with lines of size 4.
- They write the g = k property as "N[u] is a star complement for the eigenvalue n". This gives the identity
  (n − λ + 1)p_u(v,w) + q_u(v,w) = λ(n+1) or μ.
- An order-3 local rotation (cycling the three other points on each line) is forced to extend. That is the
  λ = 2 analogue of σ.
- A fixed-point bound makes the rotations generate an abelian group acting transitively, with all products
  of pairs of order 2. The bound says a non-trivial automorphism fixes ≤ v·max(λ,μ)/(k − r) points. The paper
  cites Behbahani–Lam (2011), but it is already Wilbrink 1984, Theorem 1 (§7a), proved by Haemers' interlacing.
- So n² + 3n − 2 is a power of 2, and Beukers' theorem leaves n ∈ {3, 10}.
- *Proviso.* The paper assumes condition (1): for non-adjacent u, v there is a vertex adjacent to neither u, v nor
  any common neighbour. The authors believe it is automatic.
- n = 10 (16384 vertices) is open. Their Theorem 12 kills the diamond-free (676,108,2,20) by a three-line count.

**The count generalises** (proved; computed, `nls_family_count.py`).
- For every λ the same identity gives three moments of the numbers s_i of lines through u that meet i points of a
  line through v:
  - Σs_i = t;
  - Σis_i = (λ+1)(μ−1);
  - ΣC(i,2)s_i = C(λ+1,2)((λ−1)n + 2λ − 1).
- Over λ ≤ 10, n ≤ 30 this kills only three diamond-free parameter sets: (676,108,2,20), as in the paper, and two
  beyond the tables, (4225,462,5,56) and (15129,1240,7,110). Hand check for 4225: the moments force
  ΣC(i,2)s_i ≥ 560 > 555.
- Everything else survives. The count is weak, and the structural argument is what does the work.

## 5. One family, three papers, and Calderbank's classification

**The g = k family.** Fix λ and let q = λ + 2 be the line size. A strongly regular graph whose valency equals the
multiplicity of its negative eigenvalue (and which is not a conference graph) has parameters
srg((n²+3n−λ)², n(n²+3n−λ+1), λ, n(n+1)). Here n is the positive eigenvalue.
- λ = 0: Cameron's Theorem 5 family, the triangle-free graphs whose point design is a 3-design.
  - Members: 16 (Clebsch), 100 (Higman–Sims), 324 (does not exist: Gavrilyuk–Makhnev, Kaski–Östergård), 784
    (open).
- λ = 1: Bondarenko–Radchenko. Complete: 9, 81, 729 only.
- λ = 2: Mohammadian–Tayfeh-Rezaie. Complete under their condition (1): 64, 256, and possibly 16384.

**Calderbank's theorem** (cited, Calderbank–Kantor Theorem 12.1; we write d for their k). Let O be a cap in
PG(d−1, q), d ≥ 3, with two intersection numbers with hyperplanes. Equivalently, O is a linear representation of a
partial quadrangle with lines of size q, on v = q^d points. Then one of the following holds:
- q = 2: O is a hyperplane complement or the 5-point ovoid of PG(3,2);
- q even: O is a hyperoval in PG(2,q);
- O is an ovoid of PG(3,q);
- (5) |O|(q−1) = t(q^{d/2}+1) with (2t+3)² = 4q^{d/2} + 4q + 1;
- (6) 2(q−1)|O| = (2t+1)q^{(d−1)/2} + q − 2 − t(t+1)/q with (2t + 2q + 1)² = 4q^{(d+1)/2} + 4q + 1.

The scan of (6) is garbled. We fixed the reading against the 11-cap (q = 3, d = 5, t = 2) and the 78-cap (q = 4,
d = 6, t = 7), which satisfy it exactly.

Both cases lead to y² = 4q^{a/2} + 4q + 1, and Tzanakis–Wolfskill (1987) solved this equation. As Calderbank–Kantor
report, it allows no cap parameters beyond hyperovals, ovoids and the following:
- q = 3, where the solutions are y = 5, 7, 11 (Bremner et al.);
- q = 4, where they are y = 5, 7, 9, 23 (Beukers).

**Dictionary** (proved). Case (5) is the g = k family with t = n.
- The equation gives q^{d/2} = n² + 3n + 2 − q = n² + 3n − λ, so v = (n² + 3n − λ)².
- The valency is t(q^{d/2}+1) = n(n² + 3n − λ + 1), and then μ = n(n+1).
- Checked on 81, 729, 256 and 16384.

**Consequences.**
1. *Cameron's problem (a) is solved at the level of parameters.* The linear representations of partial
   quadrangles with lines of size ≥ 3 are:
   - grids (d = 2);
   - hyperoval GQs T₂*(O) (q even);
   - the ovoid graphs on q⁴ vertices (every q);
   - the 11-cap in PG(4,3) (243 vertices);
   - Hill's 56-cap in PG(5,3) (729 vertices);
   - Hill's 78-cap in PG(5,4) (srg(4096,234,2,14));
   - possibly a 430-cap in PG(6,4).

   The 430-cap is the one open case. It would give srg(16384,1290,2,110), the n = 10 case of
   Mohammadian–Tayfeh-Rezaie.
2. *The (1,2) family.* For q = 3 the list gives exactly 9 and 243 with μ = 2. So "linear (1,2)-graph" means
   9 or 243. This is a theorem. It explains the 3/7 split of PARTIAL_QUADRANGLES §3 completely: the members
   divisible by 3 are the linear ones, and that side is classified.
3. *Cameron's problem (b), intrinsic characterisation.* In the g = k family, Bondarenko–Radchenko prove that every
   graph with these parameters is linear (λ = 1). Mohammadian–Tayfeh-Rezaie prove it for λ = 2 under condition
   (1). The intrinsic property doing the work is that local reflections or rotations are automorphisms.
4. *For the (1,2) family the reflections always exist* (proved).
   - Because μ = 2, every non-neighbour of v is the second common neighbour of exactly one pair of points of Γ(v)
     on different lines. So σ_v is a well-defined involution of V for every srg(2N²+1, 2N, 1, 2).
   - An automorphism is determined by its action on N[v]. So if σ_v is an automorphism, gσ_vg⁻¹ = σ_{g(v)} for
     every automorphism g.
   - If σ_u and σ_v are both automorphisms, then σ_u(v) = σ_v(u) ⟺ (σ_uσ_v)³ = 1, because σ_x has the single
     fixed point x.
   - If every σ_v is an automorphism and these braid relations hold, Bondarenko–Radchenko §4 applies verbatim:
     Γ is linear, so v ∈ {9, 243}.
5. *Conjecture* (natural; we have not seen it stated for λ ≥ 3). For λ ≥ 1, a diamond-free graph in the g = k
   family is a linear representation.
   - By Tzanakis–Wolfskill, for λ ≥ 3 this means n = λ + 1 and λ + 2 a prime power: the ovoid graph on
     (λ+2)⁴ vertices.
   - In particular there would be none at all when λ + 2 is not a prime power (λ = 4, 8, 10, …).
   - The cases λ = 1 (proved) and λ = 2 (proved under (1)) are the evidence.
   - Mohammadian–Tayfeh-Rezaie's method, with order-(q−1) local "homotheties", is the natural tool.

## 6. Hidden dimension: why the open cases resist

**Definition.** Let θ be an eigenvalue of an srg with lines of size s + 1 and t + 1 lines per point. Restrict the
eigenspace E_θ to N[x]. The vertex x depends on its neighbours (θ·E e_x = Σ_{a∼x} E e_a). The Gram matrix of the
k neighbour vectors has eigenvalues
- 1 − u₁ (multiplicity (t+1)(s−1)),
- 1 + (s−1)u₁ − su₂ (multiplicity t),
- 1 + (s−1)u₁ + (k−s)u₂ (multiplicity 1),

where u₁ = θ/k and u₂ = −(1+θ)/(v−k−1). Put h_θ = mult(θ) − rank.
- By FOUR_VERTEX Lemma 9, the graph is its local data together with an h_r-dimensional subspace R of
  K = ker N, and dim K = h_r + h_s. The freedom is a Grassmannian of dimension h_r·h_s.
- The graph is locally determined exactly when h_r = 0 or h_s = 0. A negative h means the neighbours do not fit
  into the eigenspace, and the parameter set dies.
- *Checks* (`hidden_dim_check.py`, observed): Brouwer–Haemers gives (40, 0) and the 243-vertex graph gives
  (110, 88), both exactly as predicted.

**Solved cases** (all tight):

| parameter set | (h_r, h_s) | gap | how it died |
|---|---|---|---|
| (289,54,1,12) | (180, 0) | 0 | Bondarenko–Radchenko |
| (676,108,2,20) diamond-free | (459, 0) | 0 | Mohammadian–Tayfeh-Rezaie count |
| (324,57,0,12) | (209, 0) | 0 | Gavrilyuk–Makhnev; Kaski–Östergård |
| (57,14,1,4) | (24, 4) | 4 | Wilbrink–Brouwer equalities; Milošević |
| (225,56,1,18) | (144, −32) | — | neighbours do not fit (Krein-type) |
| (209,16,3,1) | — | — | number of lines 167.2 is not an integer |

**Open non-GQ partial quadrangles with s ≥ 2 in the table**, ordered by min(h_r, h_s):

| v | PQ(s,t,μ) | (h_r, h_s) | gap | Hoffman coclique → design |
|---|---|---|---|---|
| 196 | (3,12,9) | (108, 9) | 9 | 40 → 2-(40,10,9) |
| 505 | (4,20,16) | (320, 16) | 16 | 85 → 2-(85,17,16) |
| 115 | (2,8,3) | (51, 27) | 27 | 25 → 2-(25,5,3) |
| **99** | **(2,6,2)** | **(40, 30)** | **30** | **22 → 2-(22,4,2)** |
| 232 | (3,10,5) | (111, 54) | 54 | not integral |
| 329 | (4,9,5) | (148, 100) | 100 | 49 → 2-(49,7,5) |
| 364 | (3,10,3) | (162, 135) | 135 | 56 → 2-(56,6,3) |
| 400 | (3,6,1) | (154, 203) | 154 | 64 → 2-(64,4,1) |
| 507 | (2,21,4) | (264, 154) | 154 | 78 → 2-(78,8,4) |
| 495 | (2,18,3) | (247, 171) | 171 | 77 → 2-(77,7,3) |

For comparison, the Moore graph on 3250 vertices has (1672, 1463). Existing graphs can be far from tight: 243 has
(110, 88) and the hemisystem PQ on 378 vertices has (221, 52). Tightness is what the proofs need, not what
existence needs.

## 7. The 99-graph against each method

- **Wilbrink–Brouwer.** Only two configurations are tight: 3×3 grids (perfect dominating sets, already used in
  TWIST99) and Hoffman 22-cocliques (2-(22,4,2) designs), if any exist. Everything else has slack.
- **Milošević.** Star-complement gap 30, against 4 for the solved case.
- **Bondarenko–Radchenko.** The two halves of their proof trade places.
  - Their hard half, the existence of the local symmetry, is free here. The μ-sets at x are all 84 transversal
    pairs, so the local structure (7K₂ with all transversal pairs) has the full group Z₂ ≀ S₇ of order 645 120,
    and σ_x is one of its elements.
  - Their easy half, that nothing is hidden, fails as badly as it can. K = ker N has dimension 70 and the hidden
    subspace R has dimension 40 (with R_s of dimension 30).
  - Lemma 9(d): Aut(Γ)_x is exactly the subgroup of Z₂ ≀ S₇ preserving R. Any 99-graph has |Aut(Γ)| ≤ 3
    (refereed results collected in FOUR_VERTEX.md Corollary 1(b)), so at most 3 elements of a group of order
    645 120 preserve R.
  - Central reflections in particular: at most one of them is an automorphism, since two distinct involutions
    would generate a group of order at least 4 (SYMMETRY99 Proposition 4.2 gives the exact condition).
- **Mohammadian–Tayfeh-Rezaie.** Their identity needs g = k. For the 99-graph g = 44 and k = 14.

So the methods that killed partial quadrangles all prove nonexistence by forcing structure out of tightness: a
design, a symmetry, a vector space. The 99-graph has no tightness beyond its grids, and of its canonical symmetry
candidates (the 99 central reflections) at most one can be an automorphism. This is the same wall as Conjecture S. A proof for the 99-graph must
either force a symmetry that the asymmetry theorem then contradicts, which is Conjecture S, or extract a
contradiction from inequalities alone, which is what the flag-algebra bounds of TWIST99 approximate.

## 7a. Wilbrink 1984: the first paper on the 99-graph

Read in full; the garbled table and equations were checked against the page images. It is an automorphism paper.
It contains no structural nonexistence argument, and says: "An exhaustive search for such a graph on a computer
seems to be impossible."
- *Theorem 1* (proved via Haemers' interlacing). A non-trivial automorphism fixes at most v·max(λ,μ)/(k − r)
  points, and at most v/(k − r) if its order is a prime p > max(λ, μ). This is the bound later attributed to
  Behbahani–Lam.
- *Theorem 2* (Brouwer, unpublished). A graph with constant λ and μ > 0 is regular, unless μ = 1 and it is a
  bouquet of cliques through one point.
- *Corollary 3.* For prime p > max(λ, μ), the fixed set is empty, a point, a clique of size λ + 2, or a strongly
  regular graph with the same λ and μ.
- *Theorem 4.* Let an automorphism group have t orbits of sizes n_i, and let N = diag(n₁, …, n_t). The quotient
  ("orbit") matrix C of column sums satisfies C² + (μ−λ)C + (μ−k)I = μ·NJ. Its eigenvalues are eigenvalues of
  A, and tr C ≡ k + s(t−1) (mod r − s).
- *For the 99-graph.* The only possible prime orders are 2, 3, 5, 7 and 11, with fixed sets as follows:
  - order 2: at most 17 points (the bound 18, plus parity);
  - order 3: empty, or a line;
  - order 5: a 3×3 grid;
  - order 7: a single point;
  - order 11: empty.
- *Check of the order-3 entry.* Corollary 3 would also allow a 3×3 grid, but a grid point has 5 lines outside
  the grid. None can be fixed, since its other two points would be fixed, so 5 lines would have to fall into
  orbits of size 3, which is impossible. So the entry is right.
- *Theorem 5.* There is no automorphism of order 11, so Aut is not transitive. The proof is an orbit-matrix
  search over 9 orbits of size 11: row sums 14 and Σ_j c_ij² = 34 − c_ii leave 7 row types, partly done by
  hand and partly by "6 hours on a pocket calculator".
- He also writes down the orbit matrix of a hypothetical automorphism of order 10 fixing a 3×3 grid.

Later refereed work leaves only groups of order 1, 2 and 3 (Behbahani–Lam; Makhnev–Minakova; Crnković–Maksimović;
collected in FOUR_VERTEX.md Corollary 1(b)), and an unrefereed 2026 preprint argues for the trivial group. What
survives here is the fixed-point information for orders 2 and 3, the attribution of the fixed-point bound, and the
history. It also fits §7: in 1984 the only handle on the 99-graph was symmetry, and there was nothing tight to
exploit.

## 8. Directions

1. **srg(196,39,2,9), diamond-free (PQ(3,12,9)).** It is open, fits no construction template, is rigid at every
   prime, and is the most tractable open case.
   - Every non-neighbour's vector is its local projection plus a residual in a 9-dimensional space: 156 vectors in
     ℝ⁹ with a combinatorially prescribed Gram matrix. Every residual has squared norm 49/208.
   - Two routes: a Bondarenko–Radchenko analysis with 9 extra dimensions, or Milošević's computer method with
     gap 9.
   - *Relation to the C2 proof* (repository amazing-source/conway99-c2-aws, `lemma/PROOF_C2`). That proof shows a
     99-graph has no involution.
     - The involution makes the odd vertex vectors a rank-22 frame inside an odd unimodular lattice of rank 24.
       By Borcherds' classification there are 156 such lattices, and each is excluded.
     - So the symmetry is what brings the problem down to a classifiable lattice.
     - For srg(196,39,2,9) no symmetry is needed. The residuals have rational Gram entries, so after scaling
       they span an integral lattice of rank 9, far below rank 24. The C2 toolkit applies directly, in an easier
       regime.
     - For a 99-graph without symmetry, the same lattice has rank 30, which is why the C1 case has no finite
       classification to lean on.
     - The 156 of Borcherds and the 156 non-neighbours here are a coincidence.
   - **First step done: the residual lattice** (proved; verified exactly, `scripts/srg196_residual_lattice.py`).
     Fix x, and put y_u = (√624/7)·z_u for the 156 non-neighbours u. Let
     - ℓ = the number of lines through x met by both u and w;
     - c = the number of common neighbours of u and w in N(x).

     Then

         ⟨y_u, y_w⟩ = κ − ℓ − c,   κ = 21 (u = w), 5 (u ∼ w), 9 (u ≁ w).

     So the y_u are 156 vectors of norm 3 spanning an **integral lattice L_x of rank 9**, with these
     consequences:
     - They form a tight frame, Σ y_u y_uᵀ = 52·I. Hence 52·L_x* ⊆ L_x: the discriminant group has exponent
       dividing 52 = 4·13, and 13 is the free prime r − s.
     - Cauchy–Schwarz gives |κ − ℓ − c| ≤ 3. So any two non-adjacent non-neighbours of x satisfy ℓ + c ≥ 6,
       and adjacent ones satisfy ℓ + c ≤ 8. Equality means y_u = ±y_w.
     - For adjacent non-neighbours, c ≤ 1: the line through them meets N(x) at most once.
     - Every graph gives such a lattice at each of its 196 vertices, and the lattices must be compatible.
     - The next step is the C2-style one: classify rank-9 integral lattices carrying such a frame, then exclude
       each case or force a symmetry.
   - **Local structure at x** (proved unless marked). Notation: lines through x are L₁, …, L₁₃; Δ = Δ(x).
     - *Lines.* Besides the 13 through x, 468 lines meet N(x) in exactly one point ("outer") and 156 lie inside
       Δ ("inner"). So Δ with its inner lines is a symmetric configuration 156₄.
     - *Forced adjacency* (from |κ − ℓ − c| ≤ 3). For u, w ∈ Δ: ℓ + c ≥ 9 forces u ≁ w, and (ℓ, c) = (5, 0)
       forces u ∼ w.
     - *Linear relations* (from the eigenvalue equation). Σ_{t ∈ N(b)∩Δ} y_t = 0 for every b ∈ N(x), and
       Σ_{w ∈ N(u)∩Δ} y_w = −10·y_u for every u ∈ Δ.
     - *Balance of outer lines* (from positivity alone). Let m be an outer line through b ∈ L_i, with points p, q, r
       in Δ, and let m_j be the number of them meeting L_j.
       - Then ‖y_p + y_q + y_r‖² = 27 − 2·Σ_{j≠i} C(m_j, 2) ≥ 0, with Σ_{j≠i} m_j = 24 and m_j ≤ 3.
       - The only solutions: m_j = 2 for all j ≠ i (squared norm 3), or one 3, one 1 and ten 2's (squared norm 1).
       - Every outer line meets the other lines through x evenly, up to one unit.
     - *Inner lines.* The patterns are {0, 3¹²} (the four residuals sum to zero), {1, 2, 3¹¹} (squared norm 4) and
       {2³, 3¹⁰} (squared norm 6).
     - *Counting at one point is not enough* (observed, `scripts/srg196_local_lp.py`). Combine the exact counts
       around one u ∈ Δ (moments of ℓ and c, the 30 neighbours, of which 18 have c = 1), the bound |M| ≤ 3 and
       the Delsarte inequalities of the residual 2-design. The LP is feasible. The decisive information is global:
       rank 9 plus integrality.
   - **The finite core, the analogue of C2's frames.** Fix b ∈ N(x). Its 36 neighbours in Δ lie on its 12 outer
     lines, and two of them are adjacent exactly when they share an outer line.
     - So their 36 × 36 residual Gram matrix is determined by their μ-sets alone: 4 − ℓ on a common line, and
       9 − ℓ − c otherwise (with c ≥ 1, since b is a common neighbour).
     - It must be positive semidefinite of rank ≤ 9, with zero row sums, integral, and balanced as above.
     - This is a finite classification problem, and the planned next step.
     - *Cost* (observed, `scripts/srg196_pilot_branching.py`). Fix the first outer line canonically. By sampling,
       about 1.8·10¹³ balanced second lines satisfy |M| ≤ 3 and the 6 × 6 positivity. That is about 2·10⁸ up to
       the symmetry fixing the first line, and the rank-9 condition only starts to prune at the fourth line. So
       the naive line-by-line search is out of reach.
     - The classification has to be lattice-first, as in C2: pin down the rank-9 lattice, then enumerate inside
       it. Two structural shortcuts are available: an unbalanced line makes a norm-1 vector, which splits off a
       Z summand; a balanced line is a rigid triple with Gram 4I − J.
   - **The edge core, and evidence that it cannot exist** (observed by heuristic search; not a proof).
     - *Symmetric form.* For an edge x ∼ b on the line L_i, let P = N(b) ∖ L_i and Q = N(x) ∖ L_i, 36 points
       each. Their adjacency is a 12 × 12 array of 3 × 3 partial permutations (rows: lines through b; columns:
       lines through x).
     - The residual Grams M_P (at x) and M_Q (at b) are both given by the same formula. Both must be positive
       semidefinite of rank ≤ 9.
     - *Validation.* The same framework applied to the 243-vertex graph, which exists, reproduces its true residual
       Gram exactly, and its edge core comes out positive semidefinite.
     - The 196 core code agrees entry by entry with the exact rational formula. Row sums are 0 and the trace is
       108, as they must be.
     - *Search results* (`scripts/srg196_core_anneal.py`, `scripts/srg196_core_psd.py`).
       - Random balanced cores have λ_min(M_P) between −29 and −13 over 2000 samples.
       - Annealing on rank ≤ 9 plateaus at Σ_{i>9} λ_i² ≈ 664 over both sides.
       - Annealing on positivity alone, in any dimension, gets no better than λ_min ≈ −6.6 (balanced cores) or
         −8.3 (unbalanced allowed).
       - No core found is even positive semidefinite.
     - *Where the obstruction sits.* 77–90% of the negative eigenvector lies in the 12-dimensional span of the
       miss indicators. There the Gram of the twelve vectors Y_j has an exact formula:

           K = 64·I − (T_Q + 4I)² + 384·J − Σ_q β(q)β(q)ᵀ,

       where T_Q counts how often two lines through x are missed by the same point, and β_j(q) is the number of
       neighbours of q missing line j.
       - Its diagonal, ‖Y_j‖² = 432 − Σ τ(j,·)² − Σ β_j(·)², has slack only 30 above its forced minimum.
       - The 24 diagonal conditions can be met almost exactly (best violation one −2).
       - But annealing cannot make K positive semidefinite on both sides: best λ_min(K) is about −30.
     - *Next.* Prove that K is never positive semidefinite (a 12 × 12 statement about two partition systems and a
       matching), or find a core where it is. Either is a much smaller problem than the full lattice
       classification.
   - **Route 1, first attempt: no single natural witness suffices** (proved formulas; observed searches).
     - *The class sum.* Take the 36 vectors V_p = Σ_{j ∈ miss(p)} Y_j and sum their squared lengths:
       Φ = Σ_p ‖V_p‖² = tr(K·S), with S = T_Q + 12I. Exactly,

           Φ = 228096 − 20·tr T_Q² − tr T_Q³ − Σ_q β(q)ᵀ S β(q)

       (verified). It is negative on all 300 random cores (−20028 to −6568).
       - But annealing makes Φ_P alone positive (about 1500). On both sides the best min(Φ_P, Φ_Q) is −110.
       - So Φ is not a universal witness.
       - In eigenvalue form, Φ < 0 ⟺ Σ_i θ_i²(20 + θ_i) + Σ_q β⊥(q)ᵀ S β⊥(q) > 8064, where θ_i ∈ [−12, 0] are the
         eigenvalues of T_Q on 1⊥. Crude bounds give only Φ ≤ 51840 − tr T_Q³ with tr T_Q³ ≤ 46656.
     - *Skeleton conditions are easy.* The line-sum conditions on the row-partition system (Σ_k Π_k ⪯ 3I on 1⊥,
       with eigenvalue 3 at least twice) are met by annealing with violation about 10⁻⁴.
     - So the obstruction involves the matchings inside the blocks. It is collective: it is not a single averaging
       inequality of the kinds tried.
   - **The residual lattice is an eigenspace of the second subconstituent** (proved from Cameron–Goethals–Seidel
     restricted eigenvalues; checked on the 243-vertex graph, `scripts/srg196_subconstituent.py`).
     - Δ(x) is 30-regular on 156 vertices. Its spectrum is forced: {30, 3¹⁰⁸, (−6)²⁶, (−9)¹², (−10)⁹}. Here −9 and
       −6 come from the eigenvalues 2 and −1 of Γ(x) = 13K₃ via λ − μ − θ.
     - Hence M = 52·E₋₁₀(Δ) = (1/40)(A − 30)(A − 3)(A + 6)(A + 9). The 9-dimensional residual space is exactly
       the −10 eigenspace of Δ(x).
     - So the 196 question is a spectral question about a single graph on 156 vertices. It must have this spectrum,
       contain 156 four-cliques (inner lines) and 468 triangles (outer lines), and its −10 eigenprojection must
       equal (κ − ℓ − c)/52 entrywise.
     - On the real 243-vertex graph the analogous spectrum {20, 4¹¹⁰, (−5)⁸⁸, (−2)¹⁰, 0¹¹} and eigenprojection
       statement hold exactly.
   - **Certificate search** (`scripts/srg196_certificate_search.py`; observed). Candidate witnesses are positive
     semidefinite matrices Λ built from the core, using ⟨Λ, M⟩ ≥ 0 in a real graph.
     - A linear program plus a weak adversary (5000 annealing steps) produced combinations that stayed negative,
       for example W₃ = ⟨G³, M_P⟩ alone.
     - A strong adversary breaks W₃: it reaches +10290.
     - A real certificate needs a richer family and strong adversaries. That is an SDP-scale computation over the
       algebra generated by the core.
   - **Exact structure on the within-line part** (proved; identity verified numerically).
     - Let U₂ be the vectors summing to zero on every line through b. Then

           M_P|_{U₂} = 16·I − (4/3)·G⊥ − N₂₂N₂₂ᵀ.

     - On the miss space, ‖Nᵀw‖² = ‖Muᵀw‖²/3 + ‖(Nᵀw)_{U₂}‖², so b_i = σ_i²/3 + c_i exactly.
     - Let Z = U₂ ∩ ker Muᵀ, of dimension ≥ 13 (always 13 in samples). On Z, M_P = 16·I − NNᵀ.
   - **A sharp necessary condition: a four-fold exact singular value** (proved).
     - Since M_P ⪰ 0 has rank ≤ 9, its kernel meets Z in at least 27 + 13 − 36 = 4 dimensions.
     - For w ∈ Z, M_P·w = 16w − NNᵀw. So NNᵀ has eigenvalue exactly 16, with at least 4 independent integral
       eigenvectors in Z, and every eigenvalue of NNᵀ on Z is ≤ 16.
     - The 8-regular bipartite core therefore has singular value exactly 4 at least four times.
     - Each such w gives a Q-side kernel vector Nᵀw: M_Q·Nᵀw = 0, by direct calculation. So the hidden relations
       come in P/Q pairs.
     - Observed: none of 300 random cores has 16 as an eigenvalue of NNᵀ at all. Annealing brings the top four
       eigenvalues on Z near 16 (for example 16.19, 16.0, 15.6, 15.34, then a gap down to about 10), never exactly.
     - Because this is an exact integer-eigenvector condition, it is a natural organising principle for an exact
       search: grow the core together with integral w ∈ Z satisfying NNᵀw = 16w.
     - *Remark* (proved). The edge-core condition is equivalent to Cauchy interlacing for the induced subgraph on
       P ∪ Q ∪ L_i (76 vertices): λ₂ ≤ 3, with eigenvalue 3 of multiplicity ≥ 27. The P-side and Q-side
       conditions are equivalent to each other: both are Schur complements of the same 76 × 76 Gram matrix of
       rank ≤ 48.
   - **Resolution plan: lattice completion, as in arXiv:2609.08319.** That paper (September 2026) proves that
     srg(266,45,0,9) does not exist, one of the open partial quadrangles of §6 (family (0,9)). It is formalised
     in Lean.
     - Its mechanism, in its own words: "a hypothetical graph gives a rank-12 integral Gram lattice with an
       integral centroid"; a Lorentzian change of form and a marked D₇ gluing give marked norm-4 vectors in an
       even lattice; a rank-6 complement completes it to an even unimodular lattice of rank 24; harmonic theta
       identities force the root system; first and second moments of the marked frame give a contradiction.
     - That local Gram lattice is exactly our residual lattice. The correspondence:

       | srg(266,45,0,9) | srg(196,39,2,9), diamond-free |
       |---|---|
       | 220 non-neighbours, norm 3 | 156 non-neighbours, norm 3 |
       | rank 11 zero-sum frame (plus centroid: rank 12) | rank 9 zero-sum frame (M·1 = 0) |
       | frame constant 45, so disc killed by 45·(…) | frame constant 52, so 52·L* ⊆ L |
       | Q² = 180·Q | M² = 52·M |
       | D₇ spinor makes the marks norm 4 | a unit vector e: t_u = (y_u, e), norm 4, Gram M + J |

     - *Parity gluing* (proved). Let L⁰ be the even sublattice of L_x (index 2); every y_u lies in its odd coset.
       Then E = L⁰ + 2Ze + Z(y_{u₀}, e) is an even lattice of rank 10 and determinant 4·det L_x, containing every
       t_u.
     - *Main differences from 266.* The frame constant 52 = 4·13 has a 2-primary part, where 45 had none. The
       13-part of the discriminant is elementary; after a maximal overlattice it is anisotropic, so of dimension
       ≤ 2 over F₁₃. A₁₂ (determinant 13) is the natural 13-cancelling piece. The complement needed has rank 14
       to reach rank 24.
     - *Milestones.* (1) Determine the possible discriminant forms of E, or of a maximal even overlattice keeping
       the marks. (2) Complete to an even unimodular rank-24 lattice. (3) Root system via Venkov's harmonic
       identities. (4) Moment contradictions from the frame (52·I on the 9-dimensional part, Gram M + J).
     - **Lemma D (the arithmetic of the residual lattice; proved).** Let Λ be the lattice generated by the y_u
       (Gram M), and U = range M, which is the −10 eigenspace of Δ(x).
       1. v ↦ (⟨v, y_u⟩)_u is an isometry Λ* ≅ (Z¹⁵⁶ ∩ U)(1/52), the integral −10-eigenvectors of Δ(x) with the
          form f·f′/52. It carries Λ onto MZ¹⁵⁶.
       2. Hence disc Λ ≅ ⊕_{i≤9} Z/d_i, where d₁ | … | d₉ are the nonzero invariant factors of the integer matrix
          M, and d₉ | 52 because M acts as 52 on U.
       3. A class of Λ*/Λ of norm m/52 corresponds to an integral −10-eigenvector of Δ(x) of squared length m.

       *Proof.* Integrality of ⟨v, y_u⟩ for all u is exactly v ∈ Λ*. The y_u span, so the map is injective, and
       its image is Z¹⁵⁶ ∩ range(Yᵀ) = Z¹⁵⁶ ∩ U. Since Σ_u ⟨v,y_u⟩⟨w,y_u⟩ = 52⟨v,w⟩, the forms match. The image of
       Σ a_u y_u is Ma. Then M(Z¹⁵⁶ ∩ U) = 52(Z¹⁵⁶ ∩ U) ⊆ MZ¹⁵⁶. ∎
     - So milestone (1) is a question about the integral −10-eigenvectors of the 156-vertex graph Δ(x): their
       lattice, modulo the rows of M, is the discriminant group. Rows of M give norm 156/52 = 3 (the y_u
       themselves); a genuinely new class needs an integral eigenvector whose squared length is not a multiple of
       52.
     - **Lemma S13 (the 13-part is global; proved).** Let S be the Schur complement of A − 3I on Δ(x) with
       respect to N[x]. Then M = −4·S.
       - Reason: the residual Gram of the projected basis vectors E_s e_u is S/(s − r) = −S/13, and M is 52 times
         it. The analogous identity is verified exactly on the 243-vertex graph (`srg196_subconstituent.py`
         neighbourhood code; the check shown in the session log).
       - det(A_{N[x]} − 3I) = −36·4²⁶ is a unit mod 13. So rank₁₃(M) = rank₁₃(A − 3I) − 40.
       - Hence the 13-part of disc Λ_x is (Z/13)^{49 − dim C₁₃}, where C₁₃ is the 13-ary code (row space of
         A − 3I). It is the same at every vertex, and 40 ≤ dim C₁₃ ≤ 49.
     - **Lemma S2 (the 2-part is local to the design; proved).** From M = 12I + 9J − 4A_Δ − Nᵀ(I + B)N:

           M ≡ J − C − L (mod 4),

       where C and L count common neighbours in N(x) and common lines through x.
       - All invariant factors divide 52, so their 2-adic valuations are ≤ 2. The Smith form over Z/4 therefore
         determines the 2-part completely.
       - So the 2-part of disc Λ_x, (Z/2)^{a₁} ⊕ (Z/4)^{a₂}, depends only on the μ-set design at x (blocks
         A(u) ⊂ N(x)), not on adjacency inside Δ(x).
       - In particular rank₂(J + C + L) equals the number of odd invariant factors, which is ≤ 9.
     - **Design choice for the completion.** Use a root lattice as the parity partner, as the 266 proof uses D₇.
       - D₄ works: its spinor classes have norm 1, so t_u = (y_u, s) has norm 4.
       - If root isolation holds for the marked D₄ (every root of the completion lies in it or is orthogonal to
         it), then D₄ is a component, and Venkov's theorem fixes the Coxeter number h = 6. That leaves only the
         Niemeier root systems D₄⁶ and A₅⁴D₄.
       - The obstacle to check: norm-1 vectors of Λ (sums over unbalanced outer lines) could pair with a spinor
         to form mixed roots. Next step: prove root isolation, or choose the partner that guarantees it.
     - **The case split (proved).** It comes from the identity U_out = 3n₆ + 2n₄: the number of unbalanced outer
       lines at x equals 3·#(inner lines of pattern {2³,3¹⁰}) + 2·#(pattern {1,2,3¹¹}).
       - *Case B: some outer line at x is unbalanced.* Its residual sum R_m has norm 1. So Λ_x = Z·R_m ⊕ R_m^⊥,
         exactly 52 of the y_u have ⟨y_u, R_m⟩ = ±1 by the frame identity, and (R_m, s) is a mixed root for any
         norm-1 partner class s. Root isolation fails, and this case needs its own argument.
       - *Case A: every outer line at x is balanced.* Then every inner line has pattern {0, 3¹²}: its four
         residuals sum to zero, and it misses exactly one line L_{j(n)} through x. Each of its points misses three
         further lines, which partition the other 12 lines into four triples.
       - In Case A, the 468 outer line sums R_m (all norm 3) satisfy Σ_{m ∋ u} R_m = 3y_u (9 lines) and
         Σ_{m ∋ a} R_m = 0 (12 lines). Hence Σ_{m ≠ m′ ∋ u} ⟨R_m, R_m′⟩ = 0.
       - Plan: settle Case A first, since it is rigid and has no norm-1 obstruction to root isolation. Then
         Case B, using the splitting Λ = Z ⊕ Λ′.
     - **Line pairs and a global dichotomy (proved).** For disjoint lines L, L′ let e(L, L′) ∈ {0,…,4} be the
       number of edges between them (a partial matching). For a fixed line L let n_e count the 588 lines
       disjoint from L with e(L, ·) = e.
       1. *No single edges: e = 1 never occurs.* If exactly one point x ∈ L′ sees L, then L is an outer line at
          x and L′ is one of its 12 other lines with m = e − 1 = 0. The balance theorem forbids m = 0: with
          Σm = 24 over 12 lines, a 0 forces Σ(m − 2)² ≥ 6, and the residual norm 27 − 2ΣC(m,2) would be ≤ −3.
       2. *Distribution.* Counting Σn_e = 588, Σe·n_e = 4·36·12 = 1728 and Σe(e−1)n_e = 12·36·8 = 3456 gives
          n₂ = 2n₄, n₃ = 576 − 8n₄/3, n₀ = 12 − n₄/3. So n₄ ≡ 0 (mod 3).
       3. *U-sets.* Let F(L) be the 48 points with no neighbour on L, and U(L) = L ∪ F(L) (52 points).
          {U(L), rest} is always equitable with quotient [[3,36],[13,26]], and χ_U(L) − 13/49 = 13·P₋₁₀χ_L.
          Also |U(L) ∩ U(L′)| = 13 if the lines meet and 52 − 13e if they are disjoint. Hence:
          - *Classes.* Lines with equal U-sets are L and its far lines (e = 0). They are pairwise far, so
            "equal U-set" is an equivalence relation, and the class of L has 13 − n₄/3 lines.
          - *Partners* (e = 4, a "prism") are exactly the pairs of classes with disjoint U-sets, so partnership
            is a relation between classes. At most three U-sets are pairwise disjoint. If three are, the
            remaining 40 points form a Hoffman coclique.
          - The partner lines of L are pairwise disjoint: a point of N(L) lies on at most one, since its outer
            pattern has at most one 4. Writing s(C) for the size of class C, Σ_{C′ partner of C} s(C′) =
            39 − 3s(C).
          - T(L) = U(L) minus the class lines has 4n₄/3 points and induces a triangle-free cubic graph.
            Its edges correspond to the e = 2 lines of L. These also correspond to the edges of a 4-regular
            graph on the partner lines, since each e = 2 line has two points on partners and two in T(L).
            So n₄ ∈ {0, 6, 9, …, 36}; n₄ = 3 would make T(L) a K₄, that is, a far line.
       4. **Dichotomy.** Either Γ contains a prism (two lines joined by a perfect matching), or n₄ = 0 for every
          line. In the second case:
          - there are exactly 49 classes, each of 13 pairwise far lines covering 52 points;
          - every point outside a class has exactly one neighbour on each of its lines;
          - the 196 × 49 incidence I satisfies IIᵀ = 9I − 3A + 4J and IᵀI = 39I + 13J.

          Dually, this gives a **quasi-symmetric 2-(49,13,13) design with block intersections 1 and 4 whose
          1-graph is Γ**. Its parameters are b = 196 and r = 52. Lines of Γ are pencils of four blocks through
          a point, partitioning the other 48 points.
          - Derived structure at a point: a TD₃(13,4), i.e. an OA(48, 4¹³, 2) of index 3. Such arrays exist,
            so this alone is no obstruction.
          - Residual structure at a block: an OA(36, 3¹³, 2) of index 4 on the 36 outer classes. The 156
            non-neighbours give 9-subsets S(u) of its runs.
          - Case A at a vertex is exactly "no prism through that vertex". So Case B at x means a line through x
            lies in a prism.
       5. **Arithmetic of the design branch (proved).**
          - L₀ = ⟨B_p − B_q⟩ ⊂ Z⁴⁹ is isometric to Λ_Γ(3), where Λ_Γ = (Z¹⁹⁶₀, 3I − A) is the even rank-48
            lattice of Γ.
          - Λ_Γ ≅ 13^{−1/2}·(3I − A)Z¹⁹⁶₀. P₋₁₀ is 3-integral, and P₃ is 3- and 7-integral. Writing d_i for
            the nonzero invariant factors of A − 3I, det Λ_Γ = 49·∏d_i/9 = 49·2^a·13^b, with
            a ≤ 2 and b = 49 − rank₁₃(A − 3I).
          - Since det(block lattice) = 3⁴⁸·13²·det Λ_Γ/49 must be a square, and the block lattice contains
            3Z⁴⁹₀ + Z(j + 3e_C) (index 3⁴⁸·52), the design forces a = b = 0 and det Λ_Γ = 49.
          - In words: the cokernel torsion of A − 3I is exactly Z/9, rank₂(A − 3I) = rank₁₃(A − 3I) = 49, and
            the 13-part of disc Λ_x vanishes.
          - Over F₃ the blocks span exactly 25 dimensions. Their complements span a maximal self-orthogonal
            [49,24] code D, and the block code is D^⊥ = D ⊥ ⟨j⟩.
          - The Krein conditions of the design's coherent configuration (type (2,3;2), algebra M₂ ⊕ M₂ ⊕ M₁)
            hold (`srg196_design_branch.py`). So that test does not kill the design either.
          - Literature: no source found that settles a quasi-symmetric 2-(49,13,13) design with intersection
            numbers {1,4}. Its parameters satisfy the block-graph conditions of Pawale–Shrikhande–Nyayate
            (EJC 22 (2015) #P1.36, Lemma 5: m = 4, n = 13, and the formula returns x = 1). Even so, their
            tables of designs keyed by strongly regular graphs list neither srg(196,39,2,9) nor its complement
            srg(196,156,125,120).
          - Calderbank's mod-p theorem (as restated by Krčadinac–Vlahović Kruc, arXiv:2003.05556, Thm 2.1)
            does not exclude it. For p = 3, condition (3) holds: v = 49 is odd, v ≡ k ≡ s ≡ 1 (mod 3), and
            (−1)^24·1 = 1 is a square. This is consistent with the forced ternary structure (rank 25, a
            maximal self-orthogonal hull).
          - So the design branch is an open design-theory problem in its own right. Every diamond-free
            srg(196,39,2,9) without a prism is the 1-graph of such a design.
       6. **Residual line sums are class functions (proved; `srg196_linesum_formula.py`).** For any line K not
          through x, the residual of the sum of its points in Δ(x) is R_K = (2/√13)·π_x(χ_U(K)). Since
          π_x kills N[x], R_K depends only on the class of K. With X = [x ∈ U], a_j = |U ∩ L_j|, and
          L₁,…,L₁₃ the lines through x minus x:

              ⟨R_K, R_K′⟩ = (4/13)|U ∩ U′| + 13 − 13(X + X′) + 9XX′ − Σ_j a_j a′_j − |U ∩ U′ ∩ N(x)|.

          It reproduces the norms 3, 1, 0, 6 of balanced outer, unbalanced outer, {0,3¹²} and {2³,3¹⁰} lines.
          In the design branch, the 36 outer classes give vectors w_D with ⟨w_D, w_D′⟩ = 4 − (agreement of
          runs D, D′), and y_u = (1/3)Σ_{D∈S(u)} w_D. In Case B, each partner class of the class of a line
          through x gives a norm-1 vector, and Σ_C s(C) R_C R_Cᵀ = 156·I₉.
          For a single vertex u ∈ Δ(x), with b_j = [u meets L_j] and h_u = |N(u) ∩ U ∩ N(x)|:

              ⟨y_u, R_C⟩ = 4[u ∈ U] − 13 + 9X + Σ_j b_j a_j + h_u.
       7. **The design has no point-regular automorphism group (exhaustive; `srg196_base_blocks.c`).**
          - Under a group of order 49 acting regularly on points, no block is fixed (13 is not a multiple of
            7). So the blocks form 4 orbits B_i + G, and each base block needs |B ∩ (B + g)| ∈ {1, 4} for
            all g ≠ 0.
          - A depth-first search over 13-subsets containing 0 and 1 finds no such B, in Z₇² or in Z₄₉. The
            normalisation is valid because GL(2,7), and the units of Z₄₉, act transitively on the relevant
            elements.
          - Local tests also pass. Every OA(36, 3¹³, 2) and every OA(48, 4¹³, 2) satisfies the ternary-rank
            conditions (in examples from generalized Hadamard matrices GH(3,4) and GH(4,3), found by
            backtracking), and the lattice conditions det Λ_x = 2^c with c even and 3P₉ ⊆ S ⊆ P₉.
          - So a contradiction in the design branch has to be global.
       8. **Case B as a signed graph on classes (proved).** Let s(C) be the size of a class, W = diag(s), and
          ε the signed adjacency on classes: +1 for e = 2 pairs, −1 for partners, 0 otherwise.
          - The U-set Gram H′ = [|U(C) ∩ U(D)|/13] equals Q + J with Q = 3I + ε. The frame identity
            Σ_L χ_U(L) χ_U(L)ᵀ = 13(9I − 3A + 4J) becomes

                Q W Q = 39 Q,   rank Q = 49,   Q s = 39·1.

            In the design branch, ε = 0. In Case B the classes give K > 49 norm-3 vectors with inner products
            in {0, ±1}, forming a weighted tight frame Σ s(C) ŷ_C ŷ_Cᵀ = 39 I in R⁴⁹. Their difference lattice
            is an even sublattice of Λ_Γ.
          - Off the diagonal: Σ_F s(F) ε_CF ε_FD = (39 − 3s(C) − 3s(D))·ε_CD.
          - If every class is a single line (s ≡ 1), ε is a signed graph with spectrum {36⁴⁹, (−3)⁵⁸⁸}.
          - *e = 2 pairs.* For a line E and each of its 6 point pairs, the classes C with T(C) ∩ E = that
            pair have total size 13 − s(E). Hence s(C) + s(D) ≤ 13 for every e = 2 pair, and
            |T(C) ∩ T(D)| = 2(13 − s(C) − s(D)).
          - *Trace sizes.* |T(D) ∩ U(C)| equals 0, 26 − 2s(D) or 13 − s(D) for partners, e = 2 pairs, and the
            rest respectively.
          - *A 3-eigenvector per class.* s(D)·χ_T(D) − (13 − s(D))·χ_(lines of D) = −13·P₃χ_(lines of D) lies
            in E₃.
          - *At a vertex.* For each line m through a vertex, the unbalanced classes whose 4-line is m and those
            whose 2-line is m both have total size n₄(m) = 39 − 3s(m).
          - *Partners and the T-graph.* Each partner line of C partitions T(C) into four parts of size
            13 − s(C), and each part induces exactly one T-edge.
       9. **Automorphisms (proved; `srg196_automorphisms.py`).** Every automorphism of prime order p has
          p ∈ {2, 3, 7}, and every automorphism of order 7 fixes no vertex. So |Aut Γ| = 2^a 3^b 7^c.
          - *The tool.* For a vertex x and u, w ∈ Δ(x), project the E₋₁₀ vectors of u and w orthogonally to
            those of N[x], and scale by 52. The Gram matrix is
            M_uw = 9 − 4[u ~ w] − C_uw − L_uw, with M_uu = 3. Here C_uw and L_uw count common points of N(x)
            and common lines through x. This is checked exactly, using only the induced subgraph on
            N[x] ∪ {u, w}.
            - M is positive semidefinite of rank 48 − 39 = 9, so |M_uw| ≤ 3.
            - If g fixes x, the projected vectors satisfy r_{gu} = g·r_u. So every ⟨g⟩-orbit O ⊆ Δ(x) has
              χ_Oᵀ M χ_O ≥ 0.
            - The 9-dimensional span of the r_u is a rational ⟨g⟩-module, so it is trivial when p ≥ 11.
          - *p ≥ 17.* A fixed vertex exists (p ∤ 196). Its 13 lines are fixed, so N(x) is fixed pointwise.
            Then u ≠ gu would give M_{u,gu} = 9 − 4a − 9 − 9 < −3.
          - *p = 13.* There is exactly one fixed vertex x, and g cycles its lines. The module is trivial, so
            M(u, gᵏu) = 3 for k = 1,…,12, i.e. C_k + L_k = 6 (with a_k = 0, since L_k ≥ 5).
            - Σ_k L_k = 9·8 = 72 forces every L_k = 6, and then every C_k = 0.
            - But Σ_k C_k counts ordered pairs of distinct lines in S(u) carrying the same point label. That is
              Σ_a n_a(n_a − 1) ≥ 18, since 9 points get 3 labels.
          - *p = 11.* A fixed vertex exists (196 ≡ 9). Its lines split as 11 + 1 + 1, so no u ∈ Δ(x) is fixed
            (9 is not a sum of orbit sizes). But 11 ∤ 156.
          - *p = 5* (196 ≡ 1, so a fixed vertex exists).
            - Lines 5 + 8·1: exhaustive search over the 715 line sets and 3⁹ point choices finds no moved u
              satisfying |M_k| ≤ 3, the λ-condition and Σ_k M_k ≥ −3. So all of Δ(x) would be fixed. That is
              impossible: a moved point v of N(x) would share all 36 of its blocks with gv, not 8.
            - Lines 5 + 5 + 3: no u can be fixed, and 5 ∤ 156.
          - *p = 7 with a fixed vertex.* Lines 7 + 6·1. Every moved u has Σ_k M_k ≤ −18 < −3, so Δ(x) would be
            fixed pointwise, which is impossible as above.
          - *p = 7 without fixed vertices.* There are 28 orbits, and each induces Cay(Z₇, D_O).
            - The trace of g on E₋₁₀ is (36 − a₁)/13 with a₁ = 7·#{O : 1 ∈ D_O}, so a₁ ∈ {49, 140}.
            - a₁ = 140 would make the fixed space of g on E₋₁₀ zero. Then every orbit sum would vanish, forcing
              210 − 49|D_O| = 0. So a₁ = 49, and the same holds for g² and g³.
            - Since N(v) = 13K₃ forbids |D_O| ∈ {4, 6}, exactly 7 orbits are heptagons with D = {±j} for each
              j = 1, 2, 3, and 7 orbits are cocliques. The orbit matrix B satisfies B² = 30I − 7B + 63J, with
              spectrum 39¹ 3²¹ (−10)⁶.
          - *No group of order 21 of Frobenius type (proved; `srg196_f21.py`).* No element of order 3
            normalises ⟨g⟩ while acting on it as g ↦ g².
            - *Orbit sums.* Put h_O = √13 · Σ_{v∈O} E₋₁₀e_v. Their Gram matrix is H = 9J + 21I − 7B = 91·(a rank-6
              projection). So the 28 vectors h_O lie in V = Fix_g(E₋₁₀), which has dimension 6.
              - Norms are 16 (heptagon) and 30 (coclique), every product is ≡ 2 (mod 7), and Σ h_O = 0.
              - They form a tight frame, Σ h_O h_Oᵀ = 91·I.
              - Cauchy–Schwarz gives B ≤ 3, 4, 5 for heptagon–heptagon, heptagon–coclique and coclique–coclique
                pairs.
            - *The element of order 3.* Call it h. It permutes the orbits by π, and after choosing representatives
              h(O, t) = (πO, 2t).
              - An h-fixed orbit must be a coclique, and h fixes exactly one of its vertices. So the number K of
                fixed orbits is 1, 4 or 7.
              - On V, h acts as a rotation R with R h_O = h_{πO}. Its fixed space F = Fix(E₋₁₀) under the whole
                group has dimension (42 + 14t)/21, where t = tr(h | E₋₁₀) = (36 + 3K − a₁(h))/13. Hence
                t ∈ {−3, 0, 3} and dim F ∈ {0, 2, 4}.
            - *t = −3.* F = 0, but each h-fixed orbit sum lies in F and has norm 30.
            - *t = 0, K = 1.* Write the F-part of each π-cycle c as f_c = (α_c, γ_c) in the frame of h₀.
              - Σ h = 0 and the frame equation give Σ B(O₀, c) = 13, Σ B(O₀, c)² = 31 and Σ b_c = 13.
              - Moreover 3⟨f_c, f_c′⟩ is an integer, so all γ_c² must lie in one rational square class. No
                assignment does this.
            - *t = 0, K = 4 or 7.* Three norm-30 vectors with products in {9, 2, −12, −19} never lie in a plane.
            - *t = 3.* Here F has dimension 4, and its complement is one complex line on which R multiplies by
              e^{2πi/3}.
              - The three orbit-matrix entries between two π-cycles therefore have differences d₁, d₂ with
                d₁² − d₁d₂ + d₂² = n. Here n = (1 + b)(1 + b′), (1 + b)(3 + b′) or (3 + b)(3 + b′) (b counts edges
                between orbits of the same cycle), and n must be a norm of the Eisenstein integers.
              - This fixes the b's: K = 1 gives all b = 0; K = 4 gives one heptagon cycle with b = 2 and the
                coclique cycle with b′ = 1; K = 7 gives three heptagon cycles with b = 2.
              - An exhaustive search of the 4-dimensional F-part (fixed-orbit sums and the f_c, all products
                prescribed, tight frame, zero sum) finds no configuration. It never places more than 8 of the
                10, 12 or 14 vectors.
            - *What remains for order 7.* Groups with no element of order 3 acting on ⟨g⟩ as g ↦ g². For example
              ⟨g⟩ alone, the dihedral group D₇ and cyclic Z₂₁ are not yet excluded.
2. **srg(505,84,3,16), diamond-free (PQ(4,20,16))**: 420 residuals in ℝ¹⁶.
3. **The g = k conjecture for λ ≥ 3** (§5.5). Start with λ = 3 (q = 5), where the only member predicted to
   exist is the ovoid graph srg(625,104,3,20).
4. **Remove condition (1)** from Mohammadian–Tayfeh-Rezaie, and decide the 430-cap in PG(6,4).
5. **The 99-graph by cocliques.** Case A: a 22-coclique, giving a 2-(22,4,2) design with extra structure: 3
   block-only triangles at every block, and adjacent blocks meeting in ≤ 1 point. Case B: α ≤ 21. Case A was
   already worked on in the C1 program (notes 171–172; see §1).
6. ~~Read Wilbrink 1984~~: done (§7a).

## Reproduce

    python3 scripts/pq_tightness.py book.txt         # §6 tables (book.txt: text of the Brouwer–Van Maldeghem PDF)
    python3 scripts/nls_family_count.py 10 30         # §4 count over the g = k family
    python3 scripts/hidden_dim_check.py               # §6 checks on Brouwer–Haemers and the 243-vertex graph
    python3 scripts/srg196_design_branch.py           # §8.1 line-pair moments, the design, Krein conditions
    python3 scripts/srg196_linesum_formula.py         # §8.1 residual line sums as class functions
    gcc -O2 -o bb scripts/srg196_base_blocks.c && ./bb 0 && ./bb 1   # §8.1 no point-regular group (0 found)
    python3 scripts/srg196_automorphisms.py           # §8.1 item 9: residual Gram exactly; prime orders 5, 7, 11, 13
    python3 scripts/srg196_f21.py                     # §8.1 item 9: no Frobenius group of order 21 (about 1 minute)
