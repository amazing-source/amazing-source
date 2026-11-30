# Does the four-vertex condition force symmetry?

Working notes, 30 November 2026.

**Question.** Must every strongly regular graph that satisfies the 4-vertex condition have a
non-trivial automorphism? A stronger version asks for an involution.

**Short answer.**

1. **Part of the question is a problem about something else entirely.** On partial quadrangles the
   condition holds automatically. That class includes all generalized quadrangles, all triangle-free
   graphs, and all graphs with λ = 1 or μ = 1. So a "yes" would prove open rigidity statements:
   - every finite generalized quadrangle has a non-trivial collineation;
   - Conway's 99-graph, if it exists, has a group of order 2 or 3;
   - the missing Moore graph of valency 57, if it exists, has a non-trivial automorphism.

   No argument built from 4-vertex information alone can do this, because there every 4-vertex
   count is fixed by the parameters (§2).
2. **Where the condition carries information, it forces symmetry in the geometric regime.**
   - It forces a block design to be a projective space, for every block size (Theorem 2).
   - It forces a net to be covered by affine subplanes, for every degree (Theorem 3).
   - Together with Neumaier's theorem: for every m, apart from finitely many parameter sets, a
     graph with smallest eigenvalue −m or second eigenvalue m − 1 that satisfies the condition is
     symmetric (Theorem 4). The nets case relies on a published classification that still has to
     be checked.

   The mechanism is the same each time:
   - an integrality identity pushes a free configuration count to its maximum;
   - the maximum is a closure axiom (Veblen–Pasch);
   - the closure axiom produces planes;
   - planes force coordinates over a field, and the field brings the classical group.
3. **Outside both regimes the evidence is strong, but the only mechanism is inheritance.**
   Switching keeps the pointwise stabiliser of the switched set (Lemma 5). Data:
   - In 13.5 million switched relatives of Sp(6,2), 61% are asymmetric. The 280 with the
     4-vertex condition all have groups of order ≥ 4.
   - On 255 vertices, all 531 graphs with the condition that our iterated switchings reached
     have groups of order ≥ 32 (§5).

Status labels: **proved** (proof here or cited), **cited**, **observed** (computation),
**conditional** (depends on an unrefereed preprint).

---

## 1. Set-up and two identities

Γ is an SRG(n,k,λ,μ) with eigenvalues k > r > s. For distinct vertices x, y let ε(x,y) be the
number of edges inside Γ(x) ∩ Γ(y). The **4-vertex condition** (Hestenes–Higman 1971, after Sims)
says that ε(x,y) = α when x ~ y and ε(x,y) = β when x ≁ y. By T7 of LAWS.md this is the same as
requiring every pair-rooted 4-vertex count to depend only on adjacency. The condition is preserved
under complementation.

**Identity 1** (triangles of the local graph). Σ_{y~x} ε(x,y) = 3κ(x), where κ(x) is the number of
K4 on x. Under the condition κ(x) = kα/3 for every x; so 3 | kα and the graph has nkα/12 copies of
K4.

**Identity 2** (mean value; Sims, see Brouwer–Ihringer–Kantor Prop. 2.1). Σ_{y≁x} ε(x,y) =
k·C(λ,2) − 3κ(x) (T7.3). Under the condition this gives

    k (C(λ,2) − α) = (n − k − 1) β,   equivalently   (k − λ − 1) β = μ (C(λ,2) − α).        (1)

**Local window** (proved; computed in `scripts/fourvc_params.py`). The k − 1 non-trivial
eigenvalues θ of a local graph Γ(x) lie in [s, r]. This follows from positive semidefiniteness of
the idempotents E_r and E_s restricted to Γ(x). They also satisfy Σθ = −λ and
Σθ² = kλ − λ², so the triangle count 2kα − λ³ = Σθ³ lies in an interval computed exactly by
enumerating Karush–Kuhn–Tucker points.

**Table** (observed; `scripts/fourvc_params_summary.py` on `results/fourvc/params200.txt`). There
are 330 feasible parameter sets with n ≤ 200 and k ≤ 90. Combining (1), the window and integrality:

| verdict | parameter sets |
|---|---|
| intermediate values of α allowed | 273 |
| only α = C(λ,2): the graph must be a partial quadrangle | 37 |
| only α = 0: the graph must be K4-free | 8 |
| no graph with the condition can exist | 12 |

The K4-free-only sets are (13,6,2,3), (17,8,3,4), (21,10,3,6), (26,10,3,4), (36,14,4,6),
(121,36,7,12), (162,23,4,3) and (162,56,10,24). For (36,14,4,6) the window allows α ∈ {0, 3, 6}.
But α = 3 needs 14 triangles in a local graph, whose maximum is 10.2, and α = 6 fails the same
way. So α = 0. The complete classification of this family (McKay–Spence, 180 graphs) then gives
exactly four graphs with the condition: the rank 3 graph and the three graphs of Klin, Meszka,
Reichard and Rosa (2005), with groups of order 12096, 64, 32 and 24.

---

## 2. The blind regime: partial quadrangles

**Theorem 1** (proved). For a strongly regular graph with the 4-vertex condition the following are
equivalent:
- α = C(λ,2);
- β = 0;
- Γ is the collinearity graph of a partial quadrangle, with lines the maximal cliques of size λ + 2.

Conversely, every partial quadrangle graph satisfies the condition with α = C(λ,2) and β = 0. In
particular it holds for every generalized quadrangle and every graph with λ ≤ 1 or μ = 1.

*Proof.*
- α = C(λ,2) and β = 0 are equivalent by (1), since μ > 0 and k − λ − 1 > 0.
- If every λ-graph is complete, the local graph is λ-regular and every neighbourhood in it is a
  clique, so it is a disjoint union of copies of K_{λ+1}. Every edge then lies in a unique clique of
  size λ + 2, and β = 0 says that the μ-graphs carry no edges. This is Cameron's definition of a
  partial quadrangle.
- Conversely, in a partial quadrangle λ-graphs are the rest of a line and μ-graphs are cocliques.
- If λ ≤ 1, a λ-graph has at most one vertex. Two adjacent common neighbours of a non-edge would
  give an edge with two common neighbours.
- If μ = 1, two non-adjacent common neighbours of an edge would form a non-edge with two common
  neighbours. ∎

On these graphs every pair-rooted 4-vertex count is a function of the parameters. The hypothesis
carries no information, so the question becomes the bare rigidity question for partial quadrangles.

**Corollary 1** (proved, given the cited results). If every strongly regular graph with the
4-vertex condition has a non-trivial automorphism, then:

(a) Every finite generalized quadrangle of order (s,t) has a non-trivial collineation. Its
    collinearity graph satisfies the condition, and its automorphisms are the collineations, since
    lines are the maximal cliques. No rigid generalized quadrangle is known, and no proof that
    there is none is known. (The parallel question for projective planes is listed as open by
    Moorhouse, by K. Thas and as Problem 50.4.4 in Banakh's *Linear Geometry and Algebra*.)

(b) An SRG(99,14,1,2), if it exists, has automorphism group of order 2 or 3. The refereed results
    together allow orders 1, 2 and 3:
    - Behbahani–Lam 2011: prime orders 2 and 3 only;
    - Makhnev–Minakova 2004: the order divides 2·3³·7·11;
    - Crnković–Maksimović 2020: no group of order 6 or 9.

(c) A Moore graph of valency 57, if it exists, has a non-trivial automorphism. Mačaj and Širáň
    (2010) bound the group by 375, and Higman showed it is not vertex-transitive. The trivial group
    is not excluded.

(d) Under the involution version, such a Moore graph has an involution. By Higman's argument it
    would fix exactly 56 vertices.

*Conditional strengthenings.*
- An unrefereed 2026 preprint argues that a 99-graph would have trivial group, conditional on
  companion manuscripts that exclude orders 2, 3 and 7. If it is right, a "yes" implies that **no
  99-graph exists**.
- Ishida (arXiv 2606.29183, unrefereed) argues that a Moore graph of valency 57 has no involution.
  If that is right, the involution version implies that **no such Moore graph exists**.

**What this means for a proof.** A proof of the full statement must include an argument that
produces automorphisms of partial quadrangles from their axioms alone. No such argument is known
in any part of mathematics. This is a property of the problem, not of a technique. For infinite
rank 2 geometries the opposite is known: free constructions give rigid projective planes
(Mendelsohn 1972, Paolini 2018) and Tits's free generalized polygons.

---

## 3. The informative regime: geometric graphs

When α < C(λ,2) the condition constrains the λ- and μ-graphs. In geometric graphs it constrains them
exactly at the configurations that decide whether the geometry closes up into planes.

### Steiner graphs, any block size

**Theorem 2** (proved here; the case m = 3 is Higman 1971 with Kaski–Khatirinejad–Östergård 2012
and Reichard 2015).

*Setting.* 𝒮 is a Steiner system S(2,m,v) with m ≥ 3, r = (v−1)/(m−1) blocks on a point and two
disjoint blocks. Γ is its block graph. Put E = (m−1)²(m−2)²/2.

*Conclusion.* If Γ satisfies the 4-vertex condition, then either
- 𝒮 is the design of points and lines of PG(n, m−1) for some n ≥ 3, or
- (m−1)(r−m) divides m²(E − P) for some integer 0 ≤ P < E; in particular
  r ≤ m + m²(m−1)(m−2)²/2.

For m = 3 the second alternative leaves exactly v ∈ {9, 13, 25}, which is Higman's list.

*Proof.*

*Meeting blocks.* Let B ∩ B′ = {p}, B = {p, a₁,…,a_{m−1}}, B′ = {p, b₁,…,b_{m−1}}.
- Γ(B) ∩ Γ(B′) consists of the r − 2 other blocks on p, which form a clique, and the (m−1)² blocks
  C_ij through a_i and b_j. These are distinct, because a block meets B in at most one point.
- The points of C_ij other than a_i and b_j lie on m − 2 different blocks through p. So C_ij is
  adjacent to m − 2 of the r − 2 blocks on p, and non-adjacent to r − m of them.
- C_ij and C_i′j′ meet if i = i′ or j = j′. Call a pair with i ≠ i′ and j ≠ j′ *eligible*; there
  are E such pairs. Let P(B,B′) be the number of eligible pairs that meet.

So the number of non-adjacent pairs in Γ(B) ∩ Γ(B′) is

    C(λ,2) − α = (m−1)²(r−m) + E − P,      with λ = r − 2 + (m−1)².

*Disjoint blocks.* If B ∩ B′ = ∅, Γ(B) ∩ Γ(B′) consists of the m² blocks C_ab (a ∈ B, b ∈ B′). Let
Q be the number of eligible pairs (a ≠ a′, b ≠ b′) that meet. Then β = m²(m−1) + Q.

*Integrality.* With μ = m² and k − λ − 1 = m(r−1) − λ − 1 = (m−1)(r−m), identity (1) becomes

    (m−1)(r−m) · Q = m² (E − P).                                                    (2)

The condition makes P and Q constant. Either P = E, or (m−1)(r−m) ≤ m²(E − P) ≤ m²E, which is the
second alternative.

*Closure.* If P = E, Veblen's axiom holds. Take blocks L, L′ through p and blocks M, M′ meeting
both L∖{p} and L′∖{p}.
- If M and M′ meet L in the same point, or L′ in the same point, they meet.
- Otherwise {M, M′} is an eligible pair for (L, L′), and P = E says they meet.

A linear space with lines of size ≥ 3 satisfying Veblen's axiom is a projective space
(Veblen–Young). 𝒮 has disjoint blocks, so it is not a plane. Its dimension is therefore ≥ 3, so it
is PG(n,F) for a finite skew field F; by Wedderburn F is a field, and F = GF(m−1). ∎

The line graphs of PG(n,q) (Grassmann graphs J_q(n+1,2)) are rank 3. So in this family the
condition forces the full group PΓL(n+1,q), which contains transvections, hence involutions.

### Nets, any degree

A net of order N and degree m has N² points and m parallel classes of N lines of size N. Lines of
different classes meet in exactly one point. Equivalently it is m − 2 mutually orthogonal Latin
squares. Write ℓ_c(x) for the line of class c through x.

**Theorem 3** (steps 1–2 proved here; the last step cites a classification still to be checked).

*Setting.* 𝒩 is a net of degree m ≥ 3 and order N. Put q = m − 1 and
E = (m−1)(m−2)(m² − 5m + 7)/2.

*Conclusion.* If its collinearity graph satisfies the 4-vertex condition, then either
- (N − m + 1) divides m(E − P) for some integer 0 ≤ P < E, so that N ≤ m − 1 + mE, or
- 𝒩 is *subplane covered*: any two collinear points lie in a unique affine subplane of order q.
  The subplane is a clique, and its q + 1 parallel classes come from the m classes of 𝒩.

By Johnson's classification of subplane covered nets, the second case means:
- q is a prime power and N = q^h;
- 𝒩 is the net of rank-one differences of 2 × h matrices over GF(q);
- the graph is the bilinear forms graph H_q(2,h), which is rank 3.

For m = 3 the second case is Bailey's lemma (1982; Heinrich–Wallis 1981): the Latin square of an
elementary abelian 2-group (T10 of LAWS.md).

*Proof.*

*Step 1: integrality.* Let x, y be collinear, on a line of class c.
- The λ-graph is the other N − 2 points of that line, together with the (m−1)(m−2) points
  z_ab = ℓ_a(x) ∩ ℓ_b(y), for a ≠ b and a, b ≠ c.
- Each z_ab lies on lines of m − 3 classes other than a, b and c. These meet the line xy outside
  {x, y}, so z_ab is non-adjacent to N − m + 1 of its points.
- Two points z_ab and z_a′b′ share a line when a = a′ or b = b′. The other pairs are *eligible*;
  there are E of them. Let P be the number of eligible pairs that are collinear.

So C(λ,2) − α = (m−1)(m−2)(N−m+1) + E − P.

For non-collinear x, y, the μ-graph is the m(m−1) points z_ab (a ≠ b). It has m(m−1)(m−2) forced
edges and Q collinear eligible pairs, so β = m(m−1)(m−2) + Q. With λ = N − 2 + (m−1)(m−2),
μ = m(m−1) and k − λ − 1 = (m−1)(N−m+1), identity (1) becomes

    (N − m + 1) · Q = m (E − P).                                                    (3)

As before, either P = E and Q = 0, or the first alternative holds.

*Step 2: from P = E, Q = 0 to subplanes.* Fix two classes a ("rows") and b ("columns"), and write
points as (row, column).

For distinct rows ρ and σ, join two columns s ≠ t when (ρ,s) and (σ,t) are collinear. Such a line
has a class other than a and b, and every column has exactly m − 2 such partners. Call this graph
R_ρσ.

(i) *R_ρσ is symmetric.* Suppose (ρ,s) ~ (σ,t). The points (ρ,t) and (σ,s) form the eligible pair
    z_ab, z_ba for this collinear pair, so they are collinear by P = E.

(ii) *Neighbourhoods in R_ρσ are cliques.* Suppose (ρ,s) is collinear with (σ,t₁) by class c and
     with (σ,t₂) by class e ≠ c. For the collinear pair (ρ,s), (σ,t₁), the points
     z_ab = (ρ,t₁) and z_ea = (σ,t₂) are eligible. By P = E they are collinear, so t₁ ~ t₂.

     Hence R_ρσ is a disjoint union of cliques of size q. Call its components the *blocks*. For a
     block K the 2q points {ρ,σ} × K are pairwise collinear.

(iii) *An equivalence on rows.* Write ρ ≡_K σ when K is a block of R_ρσ. This relation is
      transitive. Suppose ρ ≡_K σ ≡_K τ with ρ ≠ τ, and take s ≠ t in K. The q points (σ,u),
      u ∈ K, are common neighbours of x = (ρ,s) and y = (τ,t).
      - If x and y were not collinear, two of these points would be collinear along row σ. That
        line passes through neither x nor y, so the pair would be a collinear eligible pair in a
        μ-graph, contradicting Q = 0.
      - So x ~ y for all s, t ∈ K, and K is a block of R_ρτ.

(iv) *Each class has exactly q rows.* Let 𝓡 be the ≡_K-class of ρ. Then 𝓡 × K is a clique.
     - Upper bound. A line of a third class through (ρ,s) meets the other rows of 𝓡 in distinct
       columns of K ∖ {s}, so |𝓡| ≤ q.
     - Lower bound. Take p = (ρ,s) and p′ = (σ,t) collinear by a class c. Consider the
       (q−1)(q−2) points ℓ_e(p) ∩ ℓ_f(p′), for e ≠ f and e, f ∉ {a, c}.
       - By P = E, together with the forced adjacencies, each of them is collinear with all of
         {ρ,σ} × K.
       - So each lies in 𝓡 × K, outside rows ρ and σ, and they are distinct.
       - Hence q(|𝓡| − 2) ≥ (q−1)(q−2), which gives |𝓡| ≥ q.

     So π = 𝓡 × K is a clique of q² points meeting every line through each of its points in q
     points. That makes it an affine plane of order q.

(v) *Uniqueness.* Given collinear x ≠ y on a line of class c, choose a, b ≠ c. This puts x and y
    in different rows and columns, so (iv) gives a plane through them. Any such plane through x and
    y meets the rows of x and y in {ρ,σ} × K, and every further point of it is collinear with all
    of these, so it is π. ∎

*Checks by computer* (`scripts/check_formulas.py`). The formulas give (α, β) = (109, 48) for the
lines of PG(3,3) and (42, 24) for H_3(2,2), matching direct computation. The step-2 lemmas need
P = E and Q = 0, which these rank 3 graphs satisfy.

### Bounded eigenvalues

**Theorem 4** (proved from Theorems 2 and 3 and Neumaier 1979; the nets case awaits the citation
check in Theorem 3).

*Statement.* For every m ≥ 2 there is a finite set F_m of parameter sets with the following
property. Every strongly regular graph that
- has smallest eigenvalue −m, or second eigenvalue m − 1,
- satisfies the 4-vertex condition, and
- has parameters outside F_m

is one of:
- a complete multipartite graph or a disjoint union of cliques;
- the line graph of PG(n, m−1);
- the bilinear forms graph H_{m−1}(2,h);
- the complement of one of these.

All of these are rank 3, and so have involutions.

*Proof.* For m = 2 this is Seidel's classification. Let m ≥ 3.
- If μ ∉ {m², m(m−1)}, Neumaier's claw bound and μ-bound (1979) bound r and μ. That leaves
  finitely many parameter sets.
- If μ = m(m−1), the parameters are those of a net of degree m and order N = r + m.
- If μ = m², the parameters are those of the block graph of an S(2,m,v) with r blocks on a point.
- In the last two cases Bose's geometrisability theorem (1963) shows that, for N or r large enough
  in terms of m, the graph really is the collinearity graph of a net or the block graph of a
  Steiner system.
- Complete multipartite graphs are the remaining primitive-failure case.

Apply Theorems 2 and 3, and use invariance of the condition under complementation. ∎

So an asymmetric graph with the 4-vertex condition, if one exists, must have both −s and r large.
The alternative is one of finitely many parameter sets for each eigenvalue.

---

## 4. Inheritance

**Lemma 5** (proved). Let Γ′ arise from Γ by a sequence of Godsil–McKay or Wang–Qiu–Hu switchings
with switching sets D₁,…,D_t. Then

    Aut(Γ)_{(D₁ ∪ … ∪ D_t)} ≤ Aut(Γ′),

where the left side is the pointwise stabiliser of the union.

For the symplectic graph Sp(2d,2), suppose the D_i span a proper subspace X. Then every transvection
t_v with v ∈ X^⊥ survives, and it is an involution.

*Proof.* Each switching changes only the adjacencies between D_i and the outside vertices.
- In Godsil–McKay switching the new neighbours of an outside vertex x in D_i depend only on its
  trace N(x) ∩ D_i: complement it if it has size |D_i|/2.
- In Wang–Qiu–Hu switching, exchange C₁ and C₂ when the trace is C₁ or C₂.

An automorphism that fixes D_i pointwise preserves traces, so it commutes with the switching.
Induction gives the inclusion.

For the second statement: t_v(x) = x + B(x,v)v fixes v^⊥ ⊇ X pointwise. ∎

Brouwer, Ihringer and Kantor note this for one generator. There the pointwise stabiliser has order
q^{C(d+1,2)}(q−1), which is 1024 for Sp(8,2), and that is exactly the smallest group among their 3374
graphs.

Every known non-rank-3 graph with the 4-vertex condition falls into one of three groups:
- **group-built:** Ivanov's rank 4 graph on 256 vertices, the Brouwer–Ivanov–Klin family and BIK's
  rank 4 families. These are symmetric by construction.
- **switched:** obtained from a rank 3 graph by switching, and symmetric by Lemma 5 and its
  setwise analogue.
  - Klin et al.'s three graphs. `scripts/fourvc_switch.py g6/36-14-4-6.g6 180 3` finds them as the
    complete closure of the G2(2) graph under GM switchings that keep the condition: one step gives
    the graph with |Aut| = 64, two steps the graphs with 32 and 24, and then nothing new.
  - BIK's graphs from Sp(2d,q).
- **partial quadrangles.**

---

## 5. Evidence in the generic regime

| source | graphs | asymmetric | with the 4-vertex condition | smallest group among those |
|---|---|---|---|---|
| Spence's catalogue as used in LAWS.md (12 parameter sets, 25–64 vertices) | 43,718 | 34,661 | 14 | 24 |
| conference graphs on 41, 45, 49 and 65 vertices from the earlier switching censuses (`results/fourvc/scan.log`) | 24,827 | not recorded | 3, all rank 3 (Paley 41, Paley 49, Peisert 49) | 2352 |
| Ihringer's GM-switchings of Sp(6,2), up to 5 steps (BIK §7.4.1) | 13,505,292 | 8,226,588 | 280 non-rank-3, plus the rank 3 graph | 4 |
| BIK, Γ_ϕ from Sp(8,2) | 3,374 | 0 | 3,374 | 1024 |
| this work, iterated generator switchings of Sp(8,2) (`results/fourvc/sp8_*`) | see below | — | all kept graphs | see below |

In Ihringer's population 61% of the graphs are asymmetric. All 280 non-rank-3 graphs with the
condition are symmetric. They are reached through intermediate graphs that do not satisfy it. Their
group orders are:

| order | 4 | 8 | 16 | 32 | 48 | 64 | 96 | 128 | 192 | 256 | 384 | 512 | 768 | 1344 | 1536 | 4608 | rank 3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| graphs | 3 | 16 | 76 | 62 | 1 | 60 | 2 | 30 | 5 | 12 | 3 | 3 | 2 | 1 | 3 | 1 | 1 |

**Sp(8,2), 255 vertices** (`scripts/sp_explore.py`, `results/fourvc/sp8_*`).
- *Method.* We switched at every Delsarte clique (size 15) whose outside traces form a symmetric
  2-(15,7,3) design, each block 16 times, for every pair of blocks. We iterated and kept only graphs
  with the 4-vertex condition.
- *Runs.* Two prioritised explorations, smallest group first, with at most 150 random moves per
  graph.
- *Result.* They found 531 pairwise non-isomorphic graphs with the condition (α = 870, β = 945
  throughout), up to depth 13. All but the starting graph are non-rank-3.

| group order | 47,377,612,800 (Sp(8,2)) | 196,608 | 8192 | 2048 | 1024 | 512 | 256 | 128 | 64 | 32 | smaller |
|---|---|---|---|---|---|---|---|---|---|---|---|
| graphs (both runs) | 1 | 1 | 1 | 1 | 1 | 1 | 7 | 15 | 232 | 271 | 0 |

The groups shrink during the first three to five steps and then stop. From then on most graphs have
a single valid clique left, one that was already used. Switching there only re-permutes its
hyperplanes, which keeps the pointwise stabiliser of the supports used so far (Lemma 5). Three
random walks (`scripts/sp_walk.py`) stopped after 5 to 8 steps at groups of order 32, 32 and 64, when
no move preserving the condition was left. This search follows only paths along which the condition
holds at every step. Ihringer's 280 graphs on 63 vertices with groups down to 4 were reached through
intermediate graphs that fail it. That kind of search at 255 vertices is a needle-in-a-haystack
problem we did not attempt.

**Central reflections** (`scripts/twin_mu.py`). In Sp(2d,2) the transvection t_x is visible in the
graph. It fixes x and Γ(x), and swaps each non-neighbour y with the unique other non-neighbour that
has the same μ-set. This is the Fischer-space mechanism (Buekenhout; conjugation by a
3-transposition). It does not explain the general case:
- the μ-sets of the (36,14,4,6) graphs are pairwise distinct at every vertex;
- four of the nine switched 63-vertex graphs tested have no involution fixing a closed
  neighbourhood.

---

## 6. The mechanisms and what they have in common

| family | how the 4-vertex condition acts | where the automorphisms come from |
|---|---|---|
| Latin square graphs | intercalate count pushed to its maximum (Bailey) | elementary abelian 2-group: translations |
| Steiner graphs, block size m | Pasch-type count pushed to its maximum, giving Veblen's axiom (Theorem 2) | PG(n,q): PΓL, transvections |
| nets, degree m | Pasch-type counts maximal and μ-graphs closed, giving subplanes (Theorem 3) | GF(q)-structure (Johnson): bilinear forms group |
| rank 3 graphs | consequence, not cause | the defining group; arc-transitive implies even order, hence an involution |
| switched graphs | rare and confined to aligned supports (observed) | inheritance (Lemma 5) |
| partial quadrangles | vacuous | unknown in general |

The same pattern appears elsewhere in mathematics:
- Baer: (p,L)-Desargues ⟺ (p,L)-transitivity.
- Gleason: the Fano condition gives an elation for every flag.
- Buekenhout: Hall and Fischer spaces, where local planes give point reflections.
- Tits: thick spherical buildings of rank ≥ 3 are Moufang; rank 2 is free.
- Dembowski–Wagner: parameters alone force nothing; a condition at every pair of points forces
  PG(d,q). Kantor showed that every group is the full group of a design with PG parameters.
- Hall–Rehren–Shpectorov: a Z/2-graded fusion law gives each axis a Miyamoto involution.

**The principle that survives.** The 4-vertex condition never builds an automorphism. It is a
constraint on the λ- and μ-graphs. It forces symmetry only through closure: where those graphs
contain configurations whose number is not fixed by the parameters, integrality drives the number
to its extreme. The extreme is a closure axiom, closure produces rank 3 residues (planes), and rank
≥ 3 forces coordinates with their classical groups. Where the λ- and μ-graphs contain no such
configurations (partial quadrangles), the condition is empty. That is precisely the rank 2
situation, in which Tits's free constructions and the open rigidity problems for planes and
quadrangles live.

**The missing capabilities, stated precisely.**
1. *Blind regime:* a way to produce automorphisms of rank 2 geometries (generalized quadrangles,
   partial quadrangles) from their axioms alone. No branch of mathematics has one. The finite
   rigid-plane problem, the 99-graph and the Moore graph of valency 57 are all instances.
2. *Generic regime:* a local rigidity theorem saying that 4-vertex-preserving perturbations of a
   symmetric graph stay equivariant under a non-trivial subgroup. Lemma 5 gives this only when the
   supports span a proper subspace. The data suggest that the condition forces exactly that
   alignment, but nothing proves it.

---

## 7. Reproduce

    python3 scripts/fourvc_params.py 200 > results/fourvc/params200.txt
    python3 scripts/fourvc_params_summary.py results/fourvc/params200.txt
    python3 scripts/fourvc_scan.py g6/36-14-4-6.g6              # the 4 graphs with the condition
    python3 scripts/twin_mu.py g6/36-14-4-6.g6 177 178 179 180  # no central reflections
    python3 scripts/check_formulas.py                           # PG(3,3) and H_3(2,2) constants
    gcc -O3 -march=native -o scripts/kcliques scripts/kcliques.c
    python3 scripts/sp_explore.py 3 40 1                        # Sp(6,2): the 22 graphs, smallest group 32
    python3 scripts/sp_explore.py 4 3000 7 150                  # Sp(8,2): stopped at 255 classes, smallest group 64
    python3 scripts/sp_explore.py 4 3000 8 150                  # Sp(8,2): stopped at 282 classes, smallest group 32
    python3 scripts/fourvc_switch.py g6/36-14-4-6.g6 180 3      # Klin et al.'s graphs from G2(2)

## Sources

Hestenes–Higman, *Rank 3 groups and strongly regular graphs* (1971); Higman, *Partial geometries,
generalized quadrangles and strongly regular graphs* (1971); Kaski–Khatirinejad–Östergård, Des.
Codes Cryptogr. 62 (2012); Reichard, J. Algebraic Combin. 41 (2015); Klin–Meszka–Reichard–Rosa,
Bayreuther Math. Schr. 74 (2005); Brouwer–Ihringer–Kantor, Combinatorica 43 (2023); Ihringer,
Australas. J. Combin. 84 (2022); Cameron, Quart. J. Math. 26 (1975); Cameron–Goethals–Seidel, J.
Algebra 55 (1978); Neumaier, Arch. Math. 33 (1979); Bailey, J. Austral. Math. Soc. A 33 (1982);
Heinrich–Wallis (1981); Veblen–Young; Johnson, *Subplane Covered Nets* (2000); Behbahani–Lam, Discrete
Math. 311 (2011); Makhnev–Minakova, Discrete Math. Appl. 14 (2004); Crnković–Maksimović, Contrib.
Discrete Math. 15 (2020); Cesarz–Woldar, Algebr. Comb. 8 (2025); Mačaj–Širáň, Linear Algebra Appl.
432 (2010); Ishida, arXiv 2606.29183 (unrefereed); Gleason, Amer. J. Math. 78 (1956); Baer, Amer. J.
Math. 64 (1942); Tits, LNM 386 (1974); Hall–Rehren–Shpectorov, J. Algebra 437 (2015); Kantor, Eur. J.
Combin. 25 (2004); Mendelsohn, J. Geom. 2 (1972); Paolini, Proc. AMS 146 (2018).
