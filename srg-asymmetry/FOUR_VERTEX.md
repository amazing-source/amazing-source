# Does the four-vertex condition force symmetry?

Working notes, 30 November 2026.

**Question.** Must every strongly regular graph that satisfies the 4-vertex condition have a
non-trivial automorphism? A stronger version asks for an involution.

**Short answer.**

1. **On one class the condition is automatic.** It holds for every partial quadrangle, including all
   generalized quadrangles, all triangle-free graphs and all graphs with λ = 1 or μ = 1. So a "yes"
   would imply open rigidity statements:
   - every finite generalized quadrangle has a non-trivial collineation;
   - Conway's 99-graph, if it exists, has a group of order 2 or 3;
   - the missing Moore graph of valency 57, if it exists, has a non-trivial automorphism.

   These are consequences, not prerequisites. They do mean that in this class a proof must use more
   than the 4-vertex counts, because there those counts are fixed by the parameters (§2). Among
   partial geometries the same class appears as exactly the case in which the free configuration
   count E vanishes (§3, Proposition 3′).
2. **Where the condition carries information, it forces symmetry in the geometric regime.**
   - It forces a block design to be a projective space, for every block size (Theorem 2).
   - It forces a net to be covered by affine subplanes, for every degree (Theorem 3).
   - Together with Neumaier's theorem: for every m, apart from finitely many parameter sets, a
     graph with smallest eigenvalue −m or second eigenvalue m − 1 that satisfies the condition is
     symmetric (Theorem 4). The nets case uses Thas–De Clerck's classification of nets satisfying
     the diagonal axiom.

   The mechanism is the same each time:
   - an integrality identity pushes a free configuration count to its maximum;
   - the maximum is a closure axiom (Veblen–Pasch);
   - the closure axiom produces planes;
   - planes force coordinates over a field, and the field brings the classical group.

   §6 analyses why this works and what other mechanisms could do the same job.
3. **Outside these regimes the evidence is strong; the mechanism we can prove there is
   inheritance.** Switching keeps the pointwise stabiliser of the switched set (Lemma 5). Data:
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

**What this means for a proof.** These are consequences of the conjecture, not prerequisites for
proving it. A proof of the general statement would yield them, by whatever route it takes. What
Theorem 1 does say is narrower and definite. On partial quadrangles every 4-vertex count is a
function of the parameters, so in that class a proof must draw on information beyond the 4-vertex
counts. Natural candidates are the incidence structure of the lines and higher pair-rooted counts.
(For infinite rank 2 geometries free constructions do give rigid examples: Mendelsohn 1972, Paolini
2018, and Tits's free generalized polygons. Finiteness is not used there, and nothing comparable is
known for finite ones.)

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

**Theorem 3** (step 1 proved here; the classification step is Thas–De Clerck 1977; step 2 is a
self-contained proof of the subplanes).

*Setting.* 𝒩 is a net of degree m ≥ 3 and order N. Put q = m − 1 and
E = (m−1)(m−2)(m² − 5m + 7)/2.

*Conclusion.* If its collinearity graph satisfies the 4-vertex condition, then either
- (N − m + 1) divides m(E − P) for some integer 0 ≤ P < E, so that N ≤ m − 1 + mE, or
- 𝒩 is *subplane covered*: any two collinear points lie in a unique affine subplane of order q.
  The subplane is a clique, and its q + 1 parallel classes come from the m classes of 𝒩.

The second case means:
- q is a prime power and N = q^h;
- 𝒩 is the net of rank-one differences of 2 × h matrices over GF(q);
- the graph is the bilinear forms graph H_q(2,h), which is rank 3.

The reason is that P = E is exactly the *diagonal axiom*: any two common neighbours of collinear
x, y that are off the line xy are collinear. That is the Pasch axiom for the dual net. Thas and De
Clerck (Simon Stevin 51 (1977); Theorem 7 in De Clerck–Van Maldeghem, *Handbook of Incidence
Geometry*, ch. 10) prove the following. A dual net of order s + 1 and degree t + 1 with t + 1 > s
that satisfies the Pasch axiom is H_q^{n+1}, the points of PG(n+1,q) off a PG(n−1,q) with the lines
skew to it. Its dual is the rank-one matrix net. The condition t + 1 > s says only that 𝒩 is not
an affine plane. De Clerck and Johnson (Discrete Math. 106/107 (1992)) give the same conclusion for
subplane covered nets, which step 2 shows 𝒩 to be.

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
         {ρ,σ} × K. So each lies in 𝓡 × K, outside rows ρ and σ, and they are distinct.
       - The line ℓ_c(p) also has one point in each row of 𝓡 ∖ {ρ,σ} inside 𝓡 × K, by the upper
         bound argument. None of these is one of the points above: a point on both ℓ_e(p) and
         ℓ_c(p) with e ≠ c would be p.
       - Counting the q(|𝓡| − 2) points of 𝓡 × K outside rows ρ and σ:

             (q−1)(q−2) + (|𝓡| − 2) ≤ q(|𝓡| − 2),   i.e.   (q−1)(q−2) ≤ (q−1)(|𝓡| − 2),

         so |𝓡| ≥ q. (The cruder count without the line ℓ_c(p) gives the same conclusion by
         integrality: |𝓡| − 2 ≥ (q−1)(q−2)/q = q − 3 + 2/q > q − 3. The version above needs no
         rounding.)

     So π = 𝓡 × K is a clique of q² points meeting every line through each of its points in q
     points. That makes it an affine plane of order q.

(v) *Uniqueness.* Given collinear x ≠ y on a line of class c, choose a, b ≠ c. This puts x and y
    in different rows and columns, so (iv) gives a plane through them. Any such plane through x and
    y meets the rows of x and y in {ρ,σ} × K, and every further point of it is collinear with all
    of these, so it is π. ∎

*Checks by computer* (`scripts/check_formulas.py`). The formulas give (α, β) = (109, 48) for the
lines of PG(3,3) and (42, 24) for H_3(2,2), matching direct computation. The step-2 lemmas need
P = E and Q = 0, which these rank 3 graphs satisfy.

### All partial geometries: one identity

**Proposition 3′** (proved).

*Setting.* 𝒫 is a partial geometry pg(s,t,α): lines of size s + 1, t + 1 lines on a point, and every
point off a line L collinear with exactly α points of L. Put

    E = t(α−1)(t(α−1) − 2α + 3)/2.

*Eligible pairs.* For collinear x, y the common neighbours off the line xy are t(α−1) points z, each
joined to x and to y by lines other than xy. In t(α−1)(α−2) pairs of them the two points lie on a
common line through x or through y. The remaining E pairs are *eligible*. Let P(x,y) be the number
of collinear eligible pairs. For non-collinear x, y, let Q(x,y) be the number of collinear pairs
among their α(t+1) common neighbours that share no line with x or with y.

*Formulas.* Then

    C(λ,2) − ε(x,y) = t(α−1)(s−α+1) + E − P(x,y)      (x ~ y),
    ε(x,y) = (t+1)α(α−1) + Q(x,y)                     (x ≁ y),

and under the 4-vertex condition

    t(s − α + 1) · Q = α(t + 1) · (E − P).                                           (4)

*Proof.* An off-line common neighbour z sees exactly α points of the line xy, two of which are x
and y, so it misses s − α + 1 of the other s − 1. In (1), k − λ − 1 = t(s − α + 1) and μ = α(t + 1),
and the forced parts of the two sides cancel. ∎

*Consequences.*
- α = t + 1 (Steiner systems) gives (2). α = t (nets) gives (3).
- **E = 0 exactly when α = 1 (generalized quadrangles) or (t, α) = (1, 2) (triangular graphs)**.
  These are precisely the partial geometries on which the condition is automatic. So "blind" has
  a precise meaning: there is no configuration whose number the condition could constrain.
- If α ≥ 2 and t(s − α + 1) > α(t + 1)E, then P = E and Q = 0. That is the diagonal axiom.
- For small s, (4) is an arithmetic obstruction (`scripts/check_pg.py`).
  - For pg(5,5,2) it reads 5Q = 3(10 − P), so P ∈ {0, 5, 10}. The van Lint–Schrijver geometry has
    P = 6 on every edge (Q ∈ {0, 6}), so it fails the condition.
  - For pg(4,17,2) it requires 17 | 136 − P. Haemers' geometry has P = 12, so it fails too.

### Beyond partial geometries: long lines

The same arithmetic needs much less than a partial geometry.

**Proposition 7** (proved).

*Setting.* Γ satisfies the 4-vertex condition and is the collinearity graph of a partial linear
space with lines of size s + 1 and t + 1 lines on each point. (Metsch showed that strongly regular
graphs with λ large compared with μ carry such a structure.) Let ν = λ − s + 1 be the number of
common neighbours of an edge off its line.

*Two quantities.* For collinear x, y let A(x,y) = Σ_z |Γ(z) ∩ L(xy)| over those ν points, and
let nn(x,y) be the number of non-collinear pairs among them.

*Conclusion.* If

    s > ν·C(μ,2) + μν(t + 2) + μ·C(ν,2),

then tβ = μν, and for every collinear pair

    A(x,y) − nn(x,y) = ν(t + ν)/t.

In particular t | ν² and t | μν.

*Proof.*
- The λ-graph of x, y consists of the s − 1 other points of L(xy) and the ν off-line points.
- An off-line point z misses s + 1 − |Γ(z) ∩ L| of the line points, so
  C(λ,2) − α = ν(s+1) − A + nn.
- With k − λ − 1 = ts − ν, identity (1) becomes s(tβ − μν) = νβ + μν − μA + μ·nn.
- The right side is bounded in absolute value by the bound on s above, using β ≤ C(μ,2),
  A ≤ ν(t+1) and nn ≤ C(ν,2).
- So both sides vanish. ∎

For a partial geometry A = να and nn = E − P, and the relation is P = E again. In general it is one
exact constraint on how the off-line common neighbourhood of every edge sees the line and closes up.
It is derived from integrality alone, for graphs that need not be partial geometries. Whether it
forces the diagonal axiom in this generality is the natural next question.

### Bounded eigenvalues

**Theorem 4** (proved from Theorems 2 and 3, Neumaier 1979 and the geometrisability theorems of
Bose and Bruck).

*Statement.* For m = 2 every strongly regular graph with smallest eigenvalue −2 is symmetric
(Seidel). For every m ≥ 3 there is a finite set F_m of parameter sets with the following property.
Every strongly regular graph that
- has smallest eigenvalue −m, or second eigenvalue m − 1,
- satisfies the 4-vertex condition, and
- has parameters outside F_m

is one of:
- a complete multipartite graph or a disjoint union of cliques;
- the line graph of PG(n, m−1);
- the bilinear forms graph H_{m−1}(2,h);
- the complement of one of these.

All of these are rank 3, and so have involutions.

*Proof.* Let m ≥ 3.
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

## 6. Why the mechanism works, and what else could do the same job

### 6.1 Anatomy

The proofs of Theorems 2 and 3 and Propositions 3′ and 7 have five steps of different kinds.

1. **Homogeneity.** The 4-vertex condition makes the free counts constant (P, Q; or A − nn).
2. **Conservation.** Identity (1) is a conservation law (T7.3). Missing edges in λ-graphs and edges
   in μ-graphs are exchanged at the fixed rate μ/(k − λ − 1).
3. **Scale separation.** Once there is a line structure, the parts of both sides forced by the
   lines cancel exactly. What remains relates the free counts, which are bounded independently of
   the line length, to a denominator that grows with it. Integrality then forces an extreme value
   (or, in Proposition 7, an exact relation).
4. **The extreme is a universal axiom.** P = E says that every eligible pair closes. This is a
   statement for all collinear pairs and all their configurations: the diagonal (Veblen–Pasch)
   axiom.
5. **Universal axiom ⟹ automorphisms.** The axiom is what makes canonical local maps well defined
   and adjacency-preserving: perspectivities (Veblen–Young, Baer), the row involutions in Bailey's
   proof, central collineations. Their compositions form a transitive group.

Steps 1–3 are arithmetic. A homogeneous, bounded, integer-valued local count, tied by an exact
averaging identity to a denominator that grows, must sit at an extreme. The same arithmetic drives:
- Feit–Higman (integral multiplicities);
- Bruck–Ryser–Chowla;
- Higman's theorem on Steiner triple systems;
- Bose's and Bruck's geometrisability theorems;
- Wilbrink–Brouwer: semipartial geometries with μ = α(α+1) satisfy the diagonal axiom up to
  finitely many exceptions.

Step 5 is the coordinatisation principle of incidence geometry. Its real content is that a
universally quantified local property makes locally defined maps globally consistent. Closure is
the form this takes in incidence geometry. *It is the only route in the proofs we have; that is a
fact about these proofs, not a theorem about where symmetry can come from.*

So this mechanism needs two things from a graph:
- (a) a split of the λ- and μ-graphs into a part forced by the parameters and a bounded free
  part, so that integrality can act;
- (b) canonical local maps whose consistency follows from the extreme value.

Graphs with long lines supply (a) (Proposition 7), and partial geometries also supply (b).
Partial quadrangles have no free part (E = 0). For a general strongly regular graph, neither (a)
nor (b) is available in any evident form. That is where the general conjecture lives, so §6.2 looks
for mechanisms with different requirements.

### 6.2 Other mechanisms that produce automorphisms from local or numerical data

None of these goes through geometric closure. For each we give what it produces, what it would need
from the 4-vertex condition, and what the data say.

**(a) Linear extension and twin reflections.** This mechanism is pure linear algebra from the
equation A² = kI + λA + μ(J − I − A). It uses no configuration axiom.

*Notation.* Fix a vertex x. Let A₁ be the adjacency matrix of Γ(x), A₂ that of Δ(x) (the
non-neighbours), and N the Γ(x) × Δ(x) incidence matrix. Column y of N is the μ-set
S(y) = Γ(x) ∩ Γ(y).

*Lemma 8* (proved, any strongly regular graph). Comparing the Γ(x) × Δ(x) blocks of A² gives

    N·A₂ = λN + μ(J − N) − A₁N.                                                     (5)

(i) Let φ, ψ be permutations of Γ(x) and Δ(x) with φA₁φᵀ = A₁ and φNψᵀ = N; that is, (φ, ψ) is an
    automorphism of the *local structure* (the local graph together with its family of μ-sets).
    Then N(ψA₂ψᵀ − A₂) = 0.

(ii) If the μ-sets at x are linearly independent in ℝ^{Γ(x)} (N has trivial kernel), every
     automorphism of the local structure extends, fixing x, to an automorphism of Γ. So
     Aut(Γ)_x is the group of automorphisms of the local graph that permute the μ-sets.

(iii) **Twin reflections.** Suppose instead that the non-neighbours of x fall into pairs {y, y′}
      with S(y) = S(y′), and that the distinct μ-sets are linearly independent. Then the involution
      σ_x that fixes x ∪ Γ(x) and swaps each pair is an automorphism of Γ.

*Proof.*

(i) From φNψᵀ = N we get Nψ = φN. Multiply (5) on the left by φ and on the right by ψᵀ, and use
    φA₁φᵀ = A₁. This gives N(ψA₂ψᵀ) = λN + μ(J − N) − A₁N = N A₂.

(ii) This is immediate from (i).

(iii) Let P be the permutation matrix of σ_x on Δ(x) and D = PA₂P − A₂. By (i), with φ = id and
      ψ = P, ND = 0.
      - Under the hypothesis, ker N is spanned by the vectors e_y − e_{y′}. That is exactly the
        (−1)-eigenspace of P, so PD = −D. Transposing (D is symmetric) gives DP = −D, hence
        PDP = D.
      - But PDP = A₂ − PA₂P = −D.
      - So D = 0, and σ_x preserves the adjacency inside Δ(x). It preserves everything else by
        construction. ∎

In Sp(2d,2), σ_x is the transvection at x; this is Fischer's 3-transposition mechanism.

*Lemma 9* (reconstruction from local data; proved, any strongly regular graph). Let K = ker N ⊆ ℝ^{Δ(x)}.

(a) K is A₂-invariant, and A₂ restricted to K has only the eigenvalues r and s.

(b) On K^⊥ = range(Nᵀ), A₂ is determined by A₁ and N through (5).

(c) Hence Γ is determined by the local structure (A₁, N) at x together with one subspace
    R = K ∩ ker(A₂ − rI). Its dimension is fixed by the local data, because tr A₂ = 0.

(d) A local automorphism (φ, ψ) extends to an automorphism fixing x if and only if ψ preserves R.
    In particular it extends whenever ψ acts on K as a scalar, for instance as −1.

*Proof.*
- Every column of N sums to μ, so 1ᵀv = 0 for v ∈ K. Then (5) gives N A₂ v = 0, so A₂ maps K
  into K.
- The Δ(x) × Δ(x) block of A² gives NᵀN + A₂² = (k − μ)I + (λ − μ)A₂ + μJ. On K, both NᵀN and J
  vanish, so (A₂ − rI)(A₂ − sI) = 0 there. This proves (a).
- K^⊥ is invariant because A₂ is symmetric, and N is injective on K^⊥. So (5) determines A₂ on
  K^⊥, which is (b).
- (c) follows from (a) and (b): on K, A₂ is r on R and s on its complement.
- For (d), a local automorphism leaves the determined part invariant by (i) of Lemma 8, and
  ψ maps K to itself. So ψA₂ψᵀ = A₂ exactly when ψ maps R to R. ∎

Lemma 8(iii) is the case ψ|_K = −I. Lemma 8(ii) is the case K = 0.

So the whole "global freedom" of a strongly regular graph beyond its local data at one vertex is a
single subspace R of ker N, and it is tightly constrained. The matrix
(r − s)Π_R = A₂ − (determined part) − sΠ_K must make A₂ a 0/1 matrix with zero diagonal.

Examples (`scripts/local_reconstruction.py`, `results/fourvc/local_reconstruction.log`):
- In the complement of the G2(2) graph, (36,21,12,12), ker N is one-dimensional at every vertex.
  The graph is therefore determined by the local structure at one vertex, up to a choice between
  two eigenvalues on one known vector.
- In the conference graphs on 37 vertices that were checked, ker N = 0 at every vertex: r and s are
  irrational and are not local eigenvalues. Each such graph is determined by its local structure at
  any single vertex. Two vertices lie in one orbit exactly when their local structures are
  isomorphic.
- For a conference graph the complement's local structure at x is (J − I − A₂, J − Nᵀ). Since A₂ is
  a function of (A₁, N), self-complementarity becomes a statement about local structures: the
  local structure at some x′ must be isomorphic to this "dual" of the one at x.

Where the 4-vertex condition can enter: it adds cubic identities in A₂, through the pairs (z, y)
with z ∈ Γ(x), y ∈ Δ(x), and through pairs inside Δ(x). These constrain R. Whether they force R to
be invariant under a non-trivial local symmetry, or force such a symmetry to exist, is a precise
form of the conjecture in this language.

*Data* (`scripts/twin_fast.py`, `scripts/twin_rank.py`, `scripts/twin_catalogue.py`;
`results/fourvc/twins*.log`):
- **Independent μ-sets.** Whenever the μ-sets are independent, σ_x is an automorphism, as (iii)
  says:
  - 94 vertices in the 63-vertex switched graphs and 298 in 60 of the 255-vertex ones;
  - 464 vertices in 377 graphs of Spence's (36,15,6,6) family, only one of which has the 4-vertex
    condition;
  - all 15 vertices of the (15,6,1,3) graph.
- **Dependent μ-sets.** These occur only in the (45,12,3,3) family. There ker N has dimension 22
  rather than 16, and (iii) does not apply.
  - In the one graph with the 4-vertex condition (the generalized quadrangle GQ(4,2)), σ_x is
    still an automorphism at all 45 vertices.
  - In the graphs without the condition it fails at 5 of 40 such vertices (graphs 22 and 24).
- **Partial pairing.** When only some classes are pairs, the partial swap is never an
  automorphism.
- **No twins at all.** The 4-vertex condition does not by itself create twins: in the
  (36,14,4,6) graphs the μ-sets at every vertex are pairwise distinct.

**Question** (where the condition itself may act). If Γ satisfies the 4-vertex condition and the
non-neighbours of x pair up by μ-sets, is σ_x always an automorphism, even with dependent μ-sets?

In the language of Lemma 9 below: split ℝ^{Δ(x)} into σ_x-symmetric and σ_x-antisymmetric vectors,
W₊ ⊕ W₋. The question asks whether the block of A₂ from W₋ to W₊ vanishes. Lemma 8(i) shows that this
block takes values in the space of linear dependencies among the μ-sets, so for independent
μ-sets it vanishes automatically. The (45,12,3,3) data show that the plain strongly regular
condition does not make it vanish in general, while the one graph there with the 4-vertex
condition has it vanish everywhere. That graph is a generalized quadrangle with a large group, so
this is a pointer, not yet evidence that the condition is the cause.

Part (ii) is a general local-to-global principle, and the same computation gives more:

(ii′) If φ: Γ(x) → Γ(x′) and ψ: Δ(x) → Δ(x′) form an isomorphism of local structures and N(x′)
      has trivial kernel, then x ↦ x′, φ, ψ together form an automorphism of Γ.

Two facts make this usable:
- *Ranks are spectral.* Comparing the Γ(x) × Γ(x) blocks of A² gives
  NNᵀ = −(A₁ − rI)(A₁ − sI) + (μ − 1)J. So rank N is the number of eigenvalues of the local graph
  other than r and s, counted with multiplicity, including the trivial eigenvalue λ.
- *Uniform local statistics.* The 4-vertex condition gives every local structure the same
  statistics: diag(A₁³) = 2α everywhere and diag(NᵀA₁N) = 2β everywhere. The local spectrum lies
  in [s, r] by the same identity, which is where the window of §1 comes from.

**A pigeonhole reformulation.** Wherever N(x) has trivial kernel, an asymmetric graph must have
pairwise non-isomorphic local structures at all those vertices. A 4-vertex graph with n vertices
whose local structures (with injective N) fall into fewer than n isomorphism types therefore has a
non-trivial automorphism. The 4-vertex condition makes the local structures agree in their
low-order statistics. The open question is whether that, together with the parameters, ever
limits the number of possible types.

*Data.* In the complements of Klin et al.'s graphs, (36,21,12,12), N(x) is 21 × 14 and has full
rank 14 at 24, 24 and 16 of the 36 vertices. At those vertices (ii) and (ii′) apply. In the rank 3
graph its rank is 13 everywhere, because the local graph has the eigenvalues ±3 once more.

**(b) Antimorphisms.** *Lemma 6* (proved). If an isomorphism σ: Γ → Γ̄ exists, it has order
divisible by 4, and σ^{ord(σ)/2} is an automorphism of Γ of order 2.

*Proof.*
- σ² is an automorphism.
- σ has no 2-cycle, since a 2-cycle {x, σx} would be both an edge and a non-edge.
- Every cycle of σ has length divisible by 4, except at most one fixed point. This is Sachs and
  Ringel's lemma for self-complementary graphs.
- Hence ord(σ) = 4j, and σ^{2j} is an even power of σ: an automorphism of order 2. ∎

Strongly regular self-complementary graphs are conference graphs. For these the 4-vertex condition
removes the first obstruction to self-complementarity: Γ and Γ̄ then have the same constants
(α, β). Paley(49) and Peisert(49) are both self-complementary with different α, so the
complementation map on the constants is the identity.

*Data* (`results/fourvc/selfcomp.log`):
- all 15 conference graphs on 25 vertices: exactly one is self-complementary, and it is the one
  with the 4-vertex condition;
- all 41 on 29 vertices: the same;
- the 6760 known on 37 vertices: two are self-complementary, and the one with the condition is
  one of them;
- Paley(41), Paley(49) and Peisert(49) are self-complementary.

**Question.** Is every conference graph with the 4-vertex condition self-complementary? A yes would
give every such graph an involution, with no closure involved.

**(c) Inheritance.** Lemma 5: switching keeps the pointwise stabiliser of the switched set.

**(d) Fusion laws (axial algebras).** A Z/2-graded fusion law for the axes E_r e_x of a Norton
algebra makes the Miyamoto map an algebra automorphism (Hall–Rehren–Shpectorov). The adjoint of
the axis E_r e_x acts on the eigenspace with spectrum an affine image of the local graph's spectrum,
apart from a few exceptional directions. So a fusion law with few eigenvalues needs local graphs
with few eigenvalues. The 4-vertex condition fixes only the third moment of the local spectrum, so
on its own it does not provide a fusion law.

**(e) Spectral extremality.** For every pair, ‖E_i χ_{S(x,y)}‖² is an affine function of
ε(x,y). Its part orthogonal to span(E_i e_x, E_i e_y) is ≥ 0. Zero would mean a linear identity among
eigenvectors, a "balanced" common neighbourhood, which is the kind of identity behind
Matsuo–Fischer reflections. On the four (36,14,4,6) graphs with the condition these parts are
constant but not zero: 1.0 and 0.8 on edges (for E_r and E_s), 1.33 and 0.67 on non-edges
(`scripts/spectral_extremal.py`). So the condition does not force such identities there.

**(f) Uniqueness with a symmetric model.** Uniqueness alone gives nothing. Uniqueness of the graph
with the condition for given parameters, together with a known symmetric example, gives symmetry.
For example (16,6,2,2), where the condition forces the lattice graph.

### 6.3 Summary by family

| family | how the 4-vertex condition acts | where the automorphisms come from |
|---|---|---|
| Latin square graphs | intercalate count pushed to its maximum (Bailey) | elementary abelian 2-group: translations |
| Steiner graphs, block size m | Pasch-type count pushed to its maximum, giving Veblen's axiom (Theorem 2) | PG(n,q): PΓL, transvections |
| nets, degree m | diagonal axiom forced (Theorem 3) | rank-one matrix net (Thas–De Clerck): bilinear forms group |
| long-line graphs | exact relation A − nn = ν(t + ν)/t forced (Proposition 7) | open |
| rank 3 graphs | consequence, not cause | the defining group; arc-transitive implies even order, hence an involution |
| switched graphs | rare and confined to aligned supports (observed) | inheritance (Lemma 5) |
| conference graphs | removes the level-4 obstruction to self-complementarity | if self-complementary: Lemma 6 |
| partial quadrangles | automatic (E = 0) | needs information beyond 4-vertex counts |

### 6.4 What the present mechanisms do not reach, and the next questions

1. *Partial quadrangles.* The 4-vertex counts are functions of the parameters here. A proof must
   use other information: the incidence structure of the lines, or pair-rooted counts at level 5,
   which LAWS.md shows do vary across the vertices of the switched graphs.
2. *Long-line graphs.* Does the exact relation of Proposition 7 force the diagonal axiom, or
   constancy of |Γ(z) ∩ L|, without assuming a partial geometry?
3. *Conference graphs.* Is a conference graph with the 4-vertex condition self-complementary?
4. *Twin reflections.* Under the 4-vertex condition, is σ_x an automorphism whenever it is
   defined, also when the μ-sets are dependent? For plain strongly regular graphs the answer is
   no, as (45,12,3,3) shows. (§6.2(a))
5. *Local structures.* Lemma 9 reduces the question to the local data at one vertex together with
   one subspace R of ker N. Do the cubic identities the 4-vertex condition imposes on A₂ force R to
   be invariant under some non-trivial local symmetry, or force such a symmetry to exist?
6. *Generic graphs.* Do perturbations that preserve the condition stay equivariant under a
   non-trivial subgroup? Lemma 5 gives this when the supports span a proper subspace. The data
   suggest the condition forces that alignment, but nothing proves it yet.

---

## 7. The reconstruction subspace: what the 4-vertex condition imposes on it

Notation as in Lemma 9:
- x is a vertex, and (A₁, N) is its local data;
- C = A₂ is the exterior matrix and K = ker N;
- P = Π_R is the projector onto the r-eigenspace of C on K;
- C_det is the part of C determined by (A₁, N).

Γ is equivalent to the triple (A₁, N, P).

### 7.1 Completions and a counting principle

Let 𝒮(x) be the set of projectors P′ on K such that C′ = C_det + sΠ_K + (r − s)P′ is a symmetric 0/1
matrix with zero diagonal, and the resulting graph satisfies the 4-vertex condition with the same
(α, β). These are the *completions* of the local data.

The group G_loc of local symmetries acts on 𝒮(x), and Aut(Γ)_x is the stabiliser of P. A local
symmetry ψ extends exactly when ψ(P) = P, and ψ(P) is always another completion. Hence:
- if |𝒮(x)| = 1, every local symmetry extends;
- the orbit of P has size |G_loc : Aut(Γ)_x| ≤ |𝒮(x)|, so |G_loc| > |𝒮(x)| forces Aut(Γ)_x ≠ 1.

### 7.2 Linear equations on P

Two families of G_loc-invariant equations are *linear* in P.

- **Zero diagonal of C.** For every non-neighbour y,
  (Π_K e_y)ᵀ P (Π_K e_y) = −[(C_det)_yy + s(Π_K)_yy]/(r − s).
- **Type 3 of the 4-vertex condition** (pairs z, z′ of neighbours of x). Let U be the set of common
  neighbours of z and z′ among the non-neighbours of x. Then ε(z,z′) = (local data) + ½·1_Uᵀ C 1_U,
  so (Π_K 1_U)ᵀ P (Π_K 1_U) is prescribed by α or β.

**Lemma 10** (linear criterion; proved). Suppose the matrices vvᵀ, with v running over
{Π_K e_y} ∪ {Π_K 1_{U(z,z′)}}, span the symmetric matrices on K. Then P is determined by the local data
and (α, β), and every local symmetry at x extends: Aut(Γ)_x = G_loc.

*Proof.* The equations are linear in P, G_loc-equivariant, and have G_loc-invariant right sides. A
unique solution is therefore G_loc-invariant. ∎

**The twin swap as a case of Lemma 10** (the one-dimensional case was contributed in discussion,
30 November).
- *Setting.* In the twin basis (s_i, t_i = (e_{y_i} ± e_{y_i′})/√2), write
  C = [[F, L],[Lᵀ, H]] and K = Z ⊕ W₋, where Z = ker D sits in the symmetric part. D has one μ-set
  per pair.
- *Two facts.* The defining equation gives DL = 0, and symmetry plus zero diagonal give
  diag(L) = 0.
- *Dimension one.* If ker D = span(z) with every z_i ≠ 0, then L = zaᵀ, and diag(L) = 0 forces a = 0.
- *In the language above.* Subtracting the zero-diagonal equations for y_i and y_i′ gives
  z_i·(P_{Z,t_i}) = 0. So full support kills the whole off-diagonal block P_{Z,W₋}, which is L up to
  scaling.
- *Higher dimension.* For dim Z = d ≥ 2, the diagonal equations give only one condition on each
  column of that block, and the type 3 equations do not see the block at all: they involve only
  σ-symmetric vectors. Linear equations therefore decide the twin swap only when d ≤ 1.

*Data* (`scripts/r_determined.py`, `scripts/local_vs_global.py`, `results/fourvc/reconstruction_tests.log`):
- In the three graphs of Klin et al. and the G2(2) graph tested (#177, #179, #180), the type 3
  equations alone have full rank on Sym(K) at every vertex (28 of 28, 36 of 36). So
  Aut(Γ)_x = G_loc there. A direct comparison of |G_loc| with |Aut(Γ)_x| agrees at all 36 vertices of
  all four graphs, #177–#180.
- In GQ(4,2), (45,12,3,3), the equations have full rank in the complement (d = 2).
- In the symplectic family they are deficient. In Sp(6,2) the type 3 vectors vanish in K at every
  vertex, because K = W₋ there.

### 7.3 The twin block

Lemma 9(a) applied to K = Z ⊕ W₋ gives, with F_Z = F|_Z:

    L Lᵀ = −(F_Z − r)(F_Z − s),     Lᵀ L = −(H − r)(H − s),     F_Z L = L((λ − μ)I − H).

*Consequences.*
- L = 0 ⟺ H has only the eigenvalues r and s ⟺ F_Z does ⟺ the Z-block of P is idempotent.
- rank L equals the number of eigenvalues of H other than r and s, which is at most dim Z.
- L maps the θ-eigenspace of H into the (r + s − θ)-eigenspace of F_Z.

*Entry structure.* For pairs i ≠ j with cross adjacencies a = C(y_i,y_j), b = C(y_i,y_j′),
c = C(y_i′,y_j), d = C(y_i′,y_j′):

    (F_ij, L_ij, L_ji, H_ij) = (a+b+c+d, a−b+c−d, a+b−c−d, a−b−c+d)/2.

*Independent μ-sets (Z = 0).*
- F is determined and L = 0.
- H is a {0, ±1} matrix supported where F_ij = 1, with H² = (λ − μ)H + (k − μ)I: a signing with
  exactly two eigenvalues.
- Swaps inside single pairs act on H by switching.
- So at such a vertex the global freedom is a two-eigenvalue signing of a graph determined by the
  local data.

For Sp(2d,2), F_ij = 1 for all i ≠ j, and H is the Seidel matrix of a regular two-graph on 2^{2d−2}
points with eigenvalues −1 ± 2^{d−1}. This was confirmed at every twin vertex tested, in Sp(6,2) and
in the switched graphs.
- For d = 3 the regular two-graph on 16 points is unique.
- For d = 4 there are many regular two-graphs on 64 points; the 63-vertex graphs with the 4-vertex
  condition lie in such two-graphs.
- The condition must select among them through the type 4 equations below, so the problem is
  recursive in d.

### 7.4 The type 4 equations on the twin block

Take z ∈ Γ(x) and a twin pair i. Let Δ_z = diag(D_z1, …, D_zp), and let ω^z_ij = |Γ₁(z) ∩ S_i ∩ S_j|.
The condition ε(z, y_i) = ε(z, y_i′) reads

    2 Σ_j D_zj ω^z_ij L_ji + [Lᵀ Δ_z F Δ_z F + H Δ_z Lᵀ Δ_z F + Lᵀ Δ_z L Δ_z Lᵀ + H Δ_z H Δ_z Lᵀ]_ii = 0.   (★)

This is odd in L.

*Derivation.* ε(z,y) = e(T) + χ_Tᵀ N P_z C e_y + ½·e_yᵀ C P_z C P_z C e_y, with
P_z = diag(row z of N) and T = Γ₁(z) ∩ S(y). In the twin basis P_z acts as Δ_z on both halves.

The even part, ε(z,y_i) + ε(z,y_i′), gives cubic equations on H when L = 0: (H Δ_z H Δ_z H)_ii is
prescribed. That is a prescribed sum of two-graph triangle signs H_ia H_ab H_bi over a, b ∈ J_z, the
pairs whose μ-set contains z. These equations are switching-invariant, as they must be.

### 7.5 Does the 4-vertex condition remove the obstruction?

The *extension property* at x says that every local symmetry extends modulo swaps inside μ-classes:

    |G_loc| = |Aut(Γ)_x| · |Sw_x| / |Aut(Γ)_x ∩ Sw_x|.

Here Sw_x is the group of swaps inside μ-classes (`scripts/extension_test.py`).

| graphs | extension property |
|---|---|
| (36,14,4,6), all four with the condition | every vertex (Sw_x = 1, so local symmetry = global symmetry) |
| Sp(6,2) | every vertex, graph and complement: G_loc = Aut(Γ)_x × (swaps mod σ), 754,974,720 = 23,040 · 2¹⁵ |
| the 21 switched 63-vertex graphs | 56 to 63 of the 63 vertices; at the others a local symmetry fails to extend even modulo swaps (for example \|G_loc\| = 128 against a stabiliser of 64) |
| their complements | most vertices; at 1 to 7 vertices the local structure is exactly that of the Sp(6,2) complement (\|G_loc\| = 23,040) but the completion differs |
| (45,12,3,3), the graph with the condition | every vertex, graph and complement |
| (45,12,3,3), graphs 22 and 24 (without it) | fails at 4 vertices each, all twin vertices with dependent μ-sets |

In the switched graphs the linear system of §7.2 (zero diagonal plus type 3) is deficient at
*every* vertex (`scripts/linear_vs_extension.py`), yet the extension property holds at most of them.
So where it holds there, it comes from the non-linear equations and from integrality, not from
Lemma 10. In the family of Klin et al. Lemma 10 alone explains it.

So the 4-vertex condition does not force every local symmetry to extend. What the conjecture
needs is weaker: that it forces *some* non-trivial local symmetry to fix P. For example, it
would suffice that Stab_{G_loc}(P) ≠ 1 whenever G_loc ≠ 1, together with G_loc ≠ 1 at some vertex. In
every graph tested the stabilisers stay non-trivial (at least 32 in the switched family), including
at the vertices where the extension property fails.

### 7.6 Next steps

1. Solve the twin-block system for dim Z ≥ 2: DL = 0, diag L = 0, the three spectral identities,
   the entry structure and (★). Does it force L = 0?
2. The symplectic recursion: which regular two-graphs on 2^{2d−2} points satisfy the type 4 even
   equations for the local data of a graph with the 4-vertex condition?
3. Compute 𝒮(x) at the vertices where the extension property fails, to see whether every
   completion there has a non-trivial stabiliser.

## 8. Bent functions of degree ≤ 3: an infinite family with the 4-vertex condition

This section starts from a graph found in discussion (30 November) with |Aut| = 9 and no involution.
It is built from the cubic bent function h₄¹⁰ of Polujan and Pott (*Cubic bent functions outside the
completed Maiorana–McFarland class*, Table 4). The certificate script is
`scripts/verify_4vc_order9.py`. It refutes the involution version of the conjecture. The following
theorem explains why the graph satisfies the condition: nothing about h₄¹⁰ beyond its degree is
needed.

**Setting.** Let n be even, and f: F₂ⁿ → F₂ bent with f(0) = 0. Put F = (−1)^f, F̂(v) = Σ_z F(z)(−1)^{v·z}
and χ(a,b) = F(a+b)F(a)F(b). Let Γ_f be the graph on F₂ⁿ ∖ {0} with

    x ~ y   ⟺   f(x+y) + f(x) + f(y) = 1.

It is the descendant at 0 of the regular two-graph of f, an srg(2ⁿ−1, 2ⁿ⁻¹, 2ⁿ⁻², 2ⁿ⁻²). For quadratic
f it is the complement of the symplectic graph.

**Theorem B** (proved).

(i) Γ_f satisfies the 4-vertex condition if and only if

        S(x,y) = 2⁻ⁿ Σ_v Ĝ_{xy}(v)² F̂(v),     where G_{xy}(z) = F(z)F(z+x)F(z+y),

    depends only on whether x ~ y.

(ii) If deg f ≤ 3, then Ĝ_{xy}(v)² = 2ⁿ for all x, y, v. So S ≡ 2ⁿ, and Γ_f satisfies the 4-vertex
     condition, with the same constants as the symplectic graph (for n = 10, α = 16320 and
     β = 16384).

(iii) Every L ∈ GL(n,2) with f∘L + f linear is an automorphism of Γ_f.

*Proof.*

*Step 1: no boundary terms.* Adjoin 0 as an isolated vertex. The adjacency of the resulting graph is
(1 − χ)/2 everywhere, including the diagonal, because χ(a,a) = χ(a,0) = 1. Hence

    ε(x,y) = ½ Σ_{z,w ∈ F₂ⁿ} Π_e (1 − χ_e)/2,

with e running over the five pairs xz, yz, xw, yw, zw.

*Step 2: expand into 32 character sums.*
- Sums without the factor χ(z,w) split into a z-part times a w-part. Each part is 2ⁿ or an
  autocorrelation of F at a non-zero point, which is 0 because f is bent.
- In the sums with χ(z,w), write the z-part and w-part as P(z)F(z) and Q(w)F(w). Each of these has a
  Fourier transform equal to F̂(v), to ±(−1)^{v·a}F̂(v) with a ∈ {x, y}, or to ±Ĝ_{xy}(v).
- Using F̂(v) = 2^{n/2}(−1)^{f̃(v)}, F̂² = 2ⁿ and Fourier inversion, every such sum equals ±2ⁿ or
  ±2ⁿχ(x,y). The only exception is the product of all five factors, which equals
  Σ_{z,w} G(z)G(w)F(z+w) = S(x,y).

This proves (i).

*Step 3: degree ≤ 3.* If deg f ≤ 3, then D_xD_y f(z) = a·z + c is affine. So
G(z) = (−1)^{a·z+c}F(z+x+y), and |Ĝ(v)| = |F̂(v+a)| = 2^{n/2}. Then
S = 2^{n/2}Σ_v(−1)^{f̃(v)} = 2ⁿ(−1)^{f(0)} = 2ⁿ. This proves (ii).

*Step 4: automorphisms.* If f∘L = f + ℓ with ℓ linear, then f(Lx+Ly) + f(Lx) + f(Ly) differs from
f(x+y) + f(x) + f(y) by ℓ(x+y) + ℓ(x) + ℓ(y) = 0. This proves (iii). ∎

*Checks.*
- Six random cubic Maiorana–McFarland bent functions on F₂¹⁰ give graphs with ε ∈ {16320} on edges
  and {16384} on non-edges at the sampled vertices (`scripts/cubic_bent.py`).
- The identity |Ĝ| = 32 holds at every sampled (x, y, v) for h₄¹⁰.

**Corollary B1** (proved; Maiorana–McFarland functions always have involutions in small dimension).

*Setting.* Let f(x,y) = x·π(y) + g(y) on F₂ᵐ × F₂ᵐ, with π a quadratic permutation and deg g ≤ 3.

*Conclusion.*
- Every R with y ↦ (Ry)·π(y) affine gives an automorphism (x,y) ↦ (x + Ry, y) of order 2.
- This is a linear condition on R: m² unknowns and at most C(m,3) + C(m,2) equations. So these
  automorphisms form an elementary abelian group of rank at least m² − C(m+1,3). That is at least 5
  for m = 5 and at least 1 for m = 6.
- For π a Gold map the rank is 2m, from coincidences of cyclotomic cosets. A random example with
  m = 5 has |Aut(Γ_f)| = 2¹⁰·5, and every generator is linear.

h₄¹⁰ lies outside the completed Maiorana–McFarland class, which is why its group can be as small as 9.

**Lemma F** (proved; fast points give involutions). Let f be bent with f(0) = 0, and suppose a ≠ 0 is
a *fast point*, meaning that D_a f(x) = f(x+a) + f(x) is affine: D_a f = φ + c with φ linear. Then
t_a(x) = x + φ(x)·a is an involution in GL(n,2) and an automorphism of Γ_f.

*Proof.*
- φ ≠ 0, because a bent function has no linear structure.
- c = D_a f(0) = f(a) = D_a f(a) = φ(a) + c, so φ(a) = 0. Hence t_a² = 1.
- f(t_a x) + f(x) equals 0 when φ(x) = 0 and equals 1 + c when φ(x) = 1, so it is (1 + c)φ(x), which is
  linear. By Theorem B(iii), t_a is an automorphism. ∎

**The known cubic bent functions** (all homogeneous; from Polujan–Pott's appendix, arXiv 1908.11271;
`scripts/pp_groups.py`, `results/fourvc/polujan_pott_groups.log`):

| function | n | fast-point dimension (paper) | \|Aut(Γ_f)\| | involution |
|---|---|---|---|---|
| h₁⁶ | 6 | 3 | 1,451,520 (the symplectic graph) | yes |
| h₁⁸, h₂⁸ | 8 | — | 7168, 3072 | yes |
| h₁¹⁰, h₂¹⁰ | 10 | 1 | 192, 192 | yes (Lemma F) |
| h₃¹⁰ | 10 | 1 | 48 | yes (Lemma F) |
| h₄¹⁰ | 10 | 0 | 9 | no |
| h₁¹², h₂¹² | 12 | — | 245,760, 245,760 | yes |

Every function with a fast point has an involution, as Lemma F says. The only function without one,
h₄¹⁰, has odd order. None has a trivial group. All of these functions come from constructions with
built-in symmetry: the invariant theory of Charnes, Rötteler and Beth, and the examples of Meng et al.

*Maiorana–McFarland, beyond the dimension count.* Corollary B1 forces involutions only for m ≤ 6, but
every quadratic permutation tested has R-space of dimension at least m:
- Gold maps: m or 2m;
- random "triangular" quadratic permutations (coordinate i shifted by a quadratic form in earlier
  coordinates, then conjugated by random linear maps), for m = 5, …, 8: dimensions 8 to 12
  (`scripts/rspace_random.py`).

So every Maiorana–McFarland cubic bent graph tested has involutions, in every dimension tested.
Whether every quadratic permutation of F₂ᵐ has non-zero R-space is a clean open question. A yes would
prove the conjecture for the whole Maiorana–McFarland part of the family.

*Search without imposed symmetry.* Simulated annealing over the 165 quadratic and cubic monomials in
10 variables found no bent function in 4 runs of 20,000 steps. Cubic bent functions are too rare for
an unstructured search (`scripts/anneal_cubic_bent.py`).

**What this does to the conjecture.** On this family the four-vertex conjecture becomes a statement
about bent functions: *every bent function of degree ≤ 3 has a non-trivial linear self-equivalence
modulo linear functions, or its graph Γ_f has a non-linear automorphism.*
- For Maiorana–McFarland functions it holds when m ≤ 6, by Corollary B1. There is no such forced
  symmetry from m = 7 on.
- A single cubic bent function with trivial group would refute the conjecture. So would a single
  cubic bent function whose graph has trivial group.

## 9. Reproduce

    python3 scripts/fourvc_params.py 200 > results/fourvc/params200.txt
    python3 scripts/fourvc_params_summary.py results/fourvc/params200.txt
    python3 scripts/fourvc_scan.py g6/36-14-4-6.g6              # the 4 graphs with the condition
    python3 scripts/twin_mu.py g6/36-14-4-6.g6 177 178 179 180  # no central reflections
    python3 scripts/check_formulas.py                           # PG(3,3) and H_3(2,2) constants
    python3 scripts/r_determined.py g6/36-14-4-6.g6 177 179 180      # linear equations determine Pi_R
    python3 scripts/extension_test.py results/fourvc/fourvc63_walk.g6 # extension property at each vertex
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
