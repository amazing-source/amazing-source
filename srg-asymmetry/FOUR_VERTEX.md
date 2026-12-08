# Does the four-vertex condition force symmetry?

Working notes, 30 November 2026; §9.14 updated 1 December 2026.

**Question.** Must every strongly regular graph that satisfies the 4-vertex condition have a
non-trivial automorphism? A stronger version asks for an involution.

**Short answer.**

0. **No (§9).** Put F(x,y) = h₄¹⁰(x) + h₄¹⁰(y) + x₀(y₀ + y₁), a coupled sum of two copies of a cubic bent
   function. Its graph, found in discussion, is an srg(2²⁰−1, 2¹⁹, 2¹⁸, 2¹⁸) with the condition and a
   trivial group.
   - We audited the proof independently.
   - It is one of 6216 such graphs at that order, and chains of couplings give infinitely many.
   - The mechanism is binary. These graphs have A² ≡ 0 (mod 2), so their binary code does not
     determine them: the coupling changes only a symplectic form sitting on top of a symmetric code.
   - When A² ≡ A (mod 2), that is k even, λ odd and μ even, the code determines the graph and
     Aut(Γ) = PAut(C). Then this mechanism is impossible (Theorem 9.3), and every rank-two move
     between graphs with the same parameters is a Siegel transformation of the code (Theorem 9.5).
   - The question stays open in that regime, which contains Conway's 99-graph and, through
     complements, the Moore graph of valency 57 (§9.5).
   - Binary idempotency makes the prime 2 rigid, but every primitive strongly regular graph has a
     *free prime* (one dividing r − s), where code and form separate again (Theorem 9.8). For
     idempotent graphs these primes are odd.
   - Intrinsically, the counterexample is a two-graph with the condition at every point whose group
     acts regularly. For any descendant of a two-graph, the condition is a three-point function of
     the two-graph (Theorem 9.9).
   - Rigidity versus symmetry (§9.10–9.11). If the p-ary code determines the graph (rigidity at p),
     then Aut(Γ) equals the code's permutation group; in general Aut(Γ) is a stabiliser in a fibre
     (Theorem 9.15). The 99-graph and the Moore graph of valency 57 are rigid at every prime
     (Theorem 9.12, found in discussion). Rigidity alone does not force symmetry: thousands of
     asymmetric conference graphs of prime order are rigid at every prime (Theorem 9.14). In every
     rigid family tested, only rank 3 graphs satisfy the condition (Conjecture S).
   - The counterexample's mechanism is impossible for conference two-graphs of every order (§9.14).
     - No conference two-graph on more than 2 points has a regular group, with or without switchings
       (Theorem 9.19).
     - So the descendants of a point-transitive conference two-graph are never asymmetric
       (Corollary 9.20). A counterexample to Conjecture S among conference graphs needs a two-graph
       whose group is intransitive.
     - For prime order p, the restricted conjecture S_conf (the condition forces Paley) is equivalent
       to "the condition forces the p-ary code to be MDS" (Theorem 9.17).
     - In the catalogues, distance from the condition and distance from MDS are uncorrelated. Paley is
       an isolated point, so a proof must be exact rather than a stability argument.
1. **On one class the condition is automatic.** It holds for every partial quadrangle, including all
   generalized quadrangles, all triangle-free graphs and all graphs with λ = 1 or μ = 1. So a "yes"
   on this class would imply open rigidity statements (the last two survive in the idempotent
   regime, §9.5):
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

§9 shows that this is exactly what happens, for a function that is not new but a coupled sum of
two copies of h₄¹⁰.

## 9. The counterexample, and why it needs a self-orthogonal binary code

**The conjecture is false.** The graph of Theorem 9.1 was found in discussion (30 November).
- Certificate: `scripts/verify_asymmetric_4vc.py` (standard library only, 2 s).
- Independent audit, re-deriving every finite fact by a different route:
  `scripts/audit_asymmetric_4vc.py`, log in `results/fourvc/asymmetric_audit.log`.

The sections after the proof explain what makes it work, and why the same mechanism cannot work
for graphs whose adjacency matrix is idempotent modulo 2.

### 9.1 The counterexample and an audited proof

**Theorem 9.1** (proved). Let f = h₄¹⁰, ℓ(x) = x₀ and m(y) = y₀ + y₁ on F₂¹⁰, and put

    F(x, y) = f(x) + f(y) + ℓ(x)·m(y)        on V = F₂¹⁰ × F₂¹⁰.

Then Γ_F (notation of §8):
- is an srg(2²⁰−1, 2¹⁹, 2¹⁸, 2¹⁸);
- satisfies the 4-vertex condition, with α = 2³⁴ − 2¹⁶ and β = 2³⁴;
- has trivial automorphism group.

*Proof.*

*Step 1: F is bent.* This follows from a factorization lemma (proved). Let G on F₂ᵃ and g on F₂ᵇ be
bent, and let ℓ, m be linear, identified with their vectors. Split the Walsh sum of
G(x) + g(y) + ℓ(x)m(y) according to the value of ℓ(x):

    W(u, v) = S₀·W_g(v) + S₁·W_g(v + m),     S₀, S₁ = (W_G(u) ± W_G(u + ℓ))/2.

Since W_G = ±2^{a/2}, exactly one of S₀, S₁ is ±2^{a/2} and the other is 0. So |W| = 2^{(a+b)/2}.

*Step 2: the 4-vertex condition.* deg F = 3 and F(0) = 0, so Theorem B(ii) applies.

*Step 3: a relation, defined from adjacency, that forces additivity.* The row of z is
r_z(w) = F(z+w) + F(z) + F(w), a polynomial of degree ≤ 2 in w.
- Its quadratic part Q(z) is linear in z. Suppose Q is injective. If r_z + r_{z′} is a row r_{z″},
  comparing quadratic parts gives z″ = z + z′.
- r_z + r_{z′} + r_{z+z′} = D_zD_{z′}F + D_zD_{z′}F(0) = T(z, z′, ·), where T is the symmetric
  trilinear form of the cubic part of F.

So

    r_z + r_{z′} is a row   ⟺   T(z, z′, ·) = 0   =:   z R z′

(R is not the subspace R of §7). R is defined from the adjacency matrix alone. So every
automorphism σ preserves R, and σ(z + z′) = σz + σz′ whenever z R z′.

*Step 4: product structure.* The coupling ℓ(x)m(y) is quadratic. So T = T_f ⊕ T_f and
Q = Q_f ⊕ Q_f. Hence R(x, y) = R_f(x) × R_f(y), where R_f(x) = {x′ : T_f(x, x′, ·) = 0} is a
subspace containing 0 and x. Finite facts about f, checked by both scripts:
- Q_f is injective;
- |R_f(x)| = 4, 16 and 64 for 792, 222 and 9 non-zero x;
- H = {x : |R_f(x)| ≥ 16} has 231 points and spans F₂¹⁰;
- the graph "not R_f" on H is connected.

*Step 5: the two factors are intrinsic.* Write X = F₂¹⁰ × 0, Y = 0 × F₂¹⁰, H_X = H × 0 and
H_Y = 0 × H.
- |R(z)| > 4096 exactly on H_X ∪ H_Y. A point with both coordinates non-zero has |R| ≤ 64², and a
  point (x, 0) has |R| = 1024·|R_f(x)|.
- Every point of H_X is R-related to every point of H_Y, and "not R" is connected on each. So H_X
  and H_Y are the components of "not R" on H_X ∪ H_Y.
- X ∖ 0 = {z : z R h for all h ∈ H_Y}. For z = (x, y) the condition says H ⊆ R_f(y). Since H spans,
  this gives R_f(y) = F₂¹⁰, hence y = 0.

So every automorphism maps the pair {X, Y} to itself.

*Step 6: each factor is rigid.* Γ_F induces Γ_f on X and on Y, and (x, 0) ~ (0, y) exactly when
ℓ(x)m(y) = 1. So the points of X with a neighbour in Y form the set {ℓ = 1}, and the corresponding
points of Y form {m = 1}.
- An automorphism that fixes X restricts to an automorphism of Γ_f fixing the ℓ-colouring, and
  to another fixing the m-colouring.
- An automorphism that exchanges X and Y restricts to an automorphism of Γ_f carrying the
  ℓ-colouring to the m-colouring.

Finite facts:
- Aut(Γ_f) has order 9, and every element is linear;
- only the identity fixes ℓ, only the identity fixes m, and no element maps ℓ to m.

So σ is the identity on X and on Y.

*Step 7: everything else.* T is block-diagonal, so (x, 0) R (0, y) always. By Step 3,
σ(x, y) = σ(x, 0) + σ(0, y) = (x, y). ∎

**Audit.** The certificate proves Step 6 by colour refinement on the three relations A, A∩R and
R∖A. The refinement is discrete for both colourings and separates them. The audit re-derived each
finite fact by a different route:

| fact | certificate | audit |
|---|---|---|
| F is bent | f's spectrum, then Step 1 | full Walsh transform on 2²⁰ points: every value is ±1024 |
| Theorem B's identity, for F itself | — | \|Ĝ_{zz′}\| = 2¹⁰ at random pairs in F₂²⁰ |
| R_f | sums of rows looked up among rows | second derivatives D_aD_b f tested for constancy |
| Step 6 | refinement on (A, A∩R, R∖A) | nauty: \|Aut(Γ_f)\| = 9, all linear; ℓ and m have trivial stabilisers; no element maps ℓ to m |

Every value agrees. The nauty route uses only the adjacency of Γ_f, so Step 6 does not even need R.
Neither script computes the 4-vertex counts of the large graph; they follow from Theorem B, which is
proved. *Verdict: the theorem and its proof are correct.*

### 9.2 Not an isolated example

**Proposition 9.2** (proved). Let G = Aut(Γ_f), acting on linear forms.

(i) Let ℓ, m be non-zero linear forms on F₂¹⁰, and F_{ℓ,m} = f(x) + f(y) + ℓ(x)m(y). Its graph is
    asymmetric if and only if Stab_G(ℓ) = Stab_G(m) = 1 and m ∉ Gℓ. Two such graphs are isomorphic
    exactly when their pairs lie in one orbit of (G × G) ⋊ C₂.

(ii) 1008 of the 1023 non-zero forms have trivial stabiliser. So this shape alone gives
     1008·999/162 = **6216 pairwise non-isomorphic asymmetric** srg(2²⁰−1, 2¹⁹, 2¹⁸, 2¹⁸) with the
     4-vertex condition.

(iii) For every t ≥ 2 the chain

          F_t = Σ_{i ≤ t} f(x_i) + Σ_{i < t} ℓ(x_i)·m(x_{i+1})        on (F₂¹⁰)ᵗ

      gives an asymmetric srg(2^{10t}−1, 2^{10t−1}, 2^{10t−2}, 2^{10t−2}) with the 4-vertex condition.
      So there are infinitely many.

*Proof.*

(i) Steps 3–7 apply verbatim to an isomorphism Γ_{F_{ℓ,m}} → Γ_{F_{ℓ′,m′}}, because the cubic part,
and hence R, is the same. Such a map is linear and preserves or exchanges the blocks. On each block
it acts by an element of G that carries colourings to colourings. Conversely, (g, h) ∈ G × G sends
F_{ℓ,m} to F_{ℓ∘g, m∘h} plus linear terms, and the swap sends it to F_{m,ℓ}. Linear terms do not
change the graph.

(ii) is a computation.

(iii)
- F_t = F_{t−1} + f(x_t) + ℓ(x_{t−1})m(x_t), so F_t is bent by Step 1 and induction.
- The threshold in Step 5 becomes 4·1024^{t−1}. "Not R" on the high set has the t blocks' high
  sets as its components, so automorphisms permute the blocks.
- Edges between blocks occur only between consecutive blocks. So the permutation is the identity or
  the reversal of the path.
- The reversal would carry the ℓ-colouring of block 1 to the m-colouring of block t, which is
  impossible. So each block is fixed, and then fixed pointwise because Stab_G(ℓ) = Stab_G(m) = 1.
- Additivity across blocks finishes the proof as in Step 7. ∎

### 9.3 The mechanism: a binary code and a form on top of it

Let C be the row space of A over F₂ (the *binary code* of Γ), and PAut(C) its group of coordinate
permutations.

**Theorem 9.3** (proved; code and form).

(a) If A² ≡ A (mod 2), then C ∩ C^⊥ = 0 and A is the orthogonal projection onto C. So Γ is
    determined by C, and Aut(Γ) = PAut(C).

(b) If A² ≡ 0 (mod 2), then C ⊆ C^⊥. The graphs with A² ≡ 0 and code C correspond one-to-one to
    the non-degenerate alternating forms ω on F₂ⁿ/C^⊥, with A as Gram matrix. So
    Aut(Γ) = PAut(C) ∩ Stab(ω), which can be much smaller than PAut(C).

For a strongly regular graph, A² ≡ (k − μ)I + (λ − μ)A + μJ (mod 2). So (a) is the case k even,
λ odd, μ even, called *idempotent* below. (b) is the case k, λ, μ all even, called *nilpotent*.

*Proof.*
- (a) Since A is symmetric, ker A = C^⊥. Since A is idempotent, F₂ⁿ = C ⊕ C^⊥ and A is the projection
  along C^⊥. That projection depends only on C, and πAπ⁻¹ is the projection onto πC.
- (b) A symmetric matrix with zero diagonal is the Gram matrix of an alternating form, with radical
  ker A = C^⊥. A² = 0 means im A ⊆ ker A, that is C ⊆ C^⊥. Conversely, every non-degenerate
  alternating form on F₂ⁿ/C^⊥ lifts to such a matrix. ∎

**Proposition 9.4** (proved; the cubic bent family in these terms). Let F be bent of degree 3 with
F(0) = 0, and suppose no w ≠ 0 has T(·, ·, w) = 0. Then:
- Γ_F is nilpotent.
- C_F = (linear functions) ⊕ span{quadratic part of D_zF}. This depends only on the cubic part of
  F. So all bent functions with the same cubic part give graphs with the same binary code.
- A linear map L is an automorphism of Γ_F exactly when F∘L + F is linear. Write F = F₃ + q, with
  F₃ the cubic part. The maps that preserve F₃ modulo degree ≤ 2 form a group G₃. G₃ acts affinely
  on the quadratic layer q (modulo linear functions), and the linear automorphisms of Γ_F are the
  stabiliser of q.

*Proof.*
- r_z + r_{z′} + r_{z+z′} = T(z, z′, ·). So C_F contains every T(z, z′, ·), hence every linear
  function.
- Modulo linear functions, r_z is the quadratic part of D_zF, which comes from F₃ alone.
- The last point is Theorem B(iii) together with its converse: B_{F∘L} = B_F if and only if F∘L + F
  is affine. ∎

**What the counterexample does, in these terms.**
- Γ_F and Γ_{f⊕f} have the same binary code. Both have 2-rank 40, and the joint rank is 40 (computed;
  the hypothesis of Proposition 9.4 holds because R_f(x) ≠ F₂¹⁰ for x ≠ 0).
- The coupling changes A by D = ℓmᵀ + mℓᵀ with ℓ, m ∈ C. So it changes only the form ω.
- PAut(C_F) contains Aut(Γ_{f⊕f}) ⊇ (G × G) ⋊ C₂, a group of order 162. The code of the asymmetric
  graph is symmetric; the asymmetry lies entirely in the form.
- All 6216 graphs of Proposition 9.2 share this one code.

This description is intrinsic; it does not depend on regarding Γ_f ⊕ Γ_f as an ancestor. Γ_F is
asymmetric while [PAut(C_F) : Aut(Γ_F)] ≥ 162, and Theorem 9.3(a) says that this index is always 1
when A² ≡ A.

So four properties let the coupling destroy symmetry without touching the 4-vertex condition:
1. *A self-orthogonal binary code.* A form with image in C can be added without changing the code
   or the identity A² ≡ 0.
2. *An integral lift that ignores the quadratic layer.* Being strongly regular with the 4-vertex
   condition depends only on bentness and degree ≤ 3, and a cross term between independent summands
   keeps both.
3. *A relation forcing linearity.* R makes every automorphism linear and block-preserving. The
   group then becomes a stabiliser inside the small group (G × G) ⋊ C₂.
4. *A base function whose group has free orbits on linear forms.*

### 9.4 Rank-two moves in the two regimes

**Theorem 9.5** (proved). Let A and A′ = A + D be symmetric with zero diagonal over F₂, with
rank D = 2. Then D = uvᵀ + vuᵀ; put U = ⟨u, v⟩.

(a) *Idempotent.* Suppose A² = A, A′² = A′ and rank A = rank A′. Then:
    - U = ⟨c, d⟩ with c ∈ C, d ∈ C^⊥ and c·c = d·d = c·d = 0;
    - s = I + D is an orthogonal involution (a Siegel transformation), and A′ = sAs;
    - C′ = s(C) ≠ C. *No rank-two move keeps the code.*

(b) *Nilpotent.* Suppose A² = A′² = 0. Then U is totally isotropic and A-invariant, and A|_U is
    nilpotent. The code is kept (C′ = C) exactly when U ⊆ C and rank A′ = rank A; the move then
    changes only ω, by adding u∧v. Conversely, for any u, v ∈ C the matrix A + uvᵀ + vuᵀ again
    squares to 0 and has its code inside C.

(c) For strongly regular graphs in the idempotent regime, rank₂ A is the multiplicity of the
    eigenvalue among r, s that is a 2-adic unit (the odd one, when r and s are integers). So the
    rank hypothesis in (a) holds for any two graphs with the same parameters.

(d) Exchanging two vertices p and q is the move in (a) with c = A(e_p + e_q) and
    d = (I + A)(e_p + e_q).

*Proof.*

(a) From (A + D)² = A + D and A² = A:

    AD + DA + D² = D,   that is,
    a⊗v + v⊗a + b⊗u + u⊗b + (u·v + 1)(u⊗v + v⊗u) + (v·v) u⊗u + (u·u) v⊗v = 0,

where a = Au and b = Av.
- Suppose a ∉ U. Apply φ ⊗ id with φ(a) = 1 and φ(U) = 0. This gives v + φ(b)u = 0, which is
  impossible. So a ∈ U, and likewise b ∈ U.
- Comparing coefficients in U ⊗ U gives u·u = v·v = 0 and tr(A|_U) = 1 + u·v. A|_U is idempotent,
  so its trace is its rank mod 2.
- If u·v = 1, then U is a hyperbolic plane, D is the projection P_U, and A|_U is 0 or I. Then
  A′ = P_{C⊕U} or P_{C∩U^⊥}, which changes the rank by ±2. This is excluded.
- So u·v = 0, A|_U has rank 1, and U = ⟨c, d⟩ with Ac = c and Ad = 0. A change of basis of U
  leaves uvᵀ + vuᵀ unchanged, so D = cdᵀ + dcᵀ.
- D² = 0, so s = I + D satisfies sᵀs = s² = I. Also AD = cdᵀ, DA = dcᵀ and DAD = 0, so
  sAs = A + D = A′.
- If C′ = C, then A′ = P_C = A by Theorem 9.3(a), which contradicts D ≠ 0.

(b) The same computation with A² = 0 (and without the term D on the right) shows a, b ∈ U,
u·u = v·v = 0 and tr(A|_U) = u·v. A|_U is nilpotent, so u·v = 0.
- If U ⊆ C ⊆ C^⊥, then AU = 0 and D² = 0. So A′² = 0 and C′ ⊆ C, and equal rank gives C′ = C.
- Conversely, C′ = C forces U = im D ⊆ C + C′ = C.

(c) Here r + s = λ − μ is odd and the discriminant (λ − μ)² + 4(k − μ) is ≡ 1 mod 8. So r and s are
2-adic integers, exactly one of them, say r, is a unit, and (r − k)(r − s) is a unit. Hence
Z₂ⁿ = ker(A − r) ⊕ ker((A − k)(A − s)). Modulo 2, A acts as 1 on the first summand. On the second,
0 = (A − k)(A − s) ≡ A² ≡ A.

(d) Put e = e_p + e_q and w = Ae. The transposition matrix I + eeᵀ conjugates A to
A + ewᵀ + weᵀ, since eᵀAe = 0. This equals cdᵀ + dcᵀ with c = w ∈ C and d = e + w ∈ C^⊥. ∎

*Integral content.* The pairs flipped by a rank-two move form a complete tripartite graph on the
three classes supp c ∖ supp d, supp d ∖ supp c and supp c ∩ supp d. A transposition is the case in
which one class has two vertices and another is empty.

Theorem 9.5 is the F₂ part of the rank-two rigidity theorem for λ = 1, μ = 2, and it holds for every
idempotent parameter set: every rank-two difference between realizations is a Siegel move of the
code. The theorem for λ = 1, μ = 2, k ≥ 14 adds the integral part: the Siegel move must be a
transposition.

**Proposition 9.6** (proved; higher rank). Let A and A′ be idempotent, and let D = A + A′ have any
rank. Put U = im D.
- U is invariant under A and A′, because AD + DA + D² = D gives A(Dx) = Dx + D(Ax) + D(Dx).
- A and A′ agree on U^⊥ = ker D. So C ∩ U^⊥ = C′ ∩ U^⊥.
- If D maps C into C^⊥ and C^⊥ into C, then D² = 0 and A′ = (I + D)A(I + D) is a conjugation by an
  orthogonal involution.
- Otherwise the move also removes and adds non-degenerate pieces of the code. For example,
  exchanging a hyperbolic plane in C with one in C^⊥ is a rank-four move that keeps the rank.
- In the nilpotent regime, the moves that keep the code are D = Σ (uᵢvᵢᵀ + vᵢuᵢᵀ) with all
  uᵢ, vᵢ ∈ C, of any rank. A cross term xᵀMy between two summands with rank M = r is such a move,
  of rank 2r. Bentness then has to be checked; Step 1 covers r = 1.

### 9.5 What the contrast proves, and what stays open

**Corollary 9.7** (proved). For strongly regular graphs with k even, λ odd and μ even:
1. Γ is asymmetric if and only if its binary code is: Aut(Γ) = PAut(C).
2. No move that keeps the code changes the graph. Every rank-two move between graphs with the same
   parameters is a Siegel move s = I + cdᵀ + dcᵀ of the code, with c ∈ C and d ∈ C^⊥. So the
   mechanism of §9.3 (keep a symmetric code, change the form) does not exist in this regime.
   Symmetry can only be broken in the code itself.
3. No graph Γ_F of §8, and no complement of one, lies in this regime: Γ_F has all parameters even,
   and its complement has μ odd.

**Is the idempotent version true?** Open. What is known:
- *Geometric graphs.* Theorems 2–4 do not depend on the regime. For example, the Latin square
  graphs LS_m(n) with n odd are idempotent, and for each m the condition forces H_q(2, h) outside
  finitely many orders.
- *Known idempotent partial quadrangles.* srg(9,4,1,2), srg(81,20,1,6), srg(243,22,1,2),
  srg(729,112,1,20) and the n × n grids with n odd are all symmetric.
- *Open cases inside this version.*
  - Conway's 99-graph srg(99,14,1,2) is an idempotent partial quadrangle. Its group is known to have
    order 1, 2 or 3 (Cesarz–Woldar; Behbahani–Lam; Crnković–Maksimović). So the idempotent version
    would still imply that a 99-graph has a group of order 2 or 3.
  - The complement of a Moore graph of valency 57 is idempotent and satisfies the condition, since
    the condition passes to complements. So the idempotent version would still imply that such a
    Moore graph has a non-trivial automorphism.

*Partial quadrangles are not a natural dividing line.* An earlier draft proposed restricting to
β > 0, that is, excluding partial quadrangles. That restriction removes nothing:
- the complements (99, 84, 71, 72) and (3250, 3192, 3135, 3136) are idempotent, satisfy the
  condition and have β > 0;
- complementation preserves the group.

Being a partial quadrangle is not invariant under complementation, while the condition and the
group are. So it is not an intrinsic distinction for the asymmetry problem, and no parameter family
is set aside below.

Every idempotent graph with the condition that we know of is symmetric: rank 3 graphs (for instance
the Paley graphs P(q) with q ≡ 1 mod 8, the bilinear forms graphs H_q(2,h) with q odd, and the
affine polar graphs VO^±(2m,q) with q odd), the known partial quadrangles and their complements,
and the geometric graphs of Theorems 2–4. The bent family, which produced the counterexample, never
enters this class.

So the contrast does not prove the idempotent version. It proves where an asymmetric example would
have to come from:
- it must have an asymmetric binary code, whose projection is a strongly regular graph with the
  condition;
- it cannot come from a symmetric code with a perturbed form;
- any graph with the same parameters at rank-two distance has a code that differs from its own by a
  Siegel transformation. For λ = 1, μ = 2 that transformation is a transposition, so the two graphs
  are isomorphic.

These statements concern the prime 2. The next two sections show that the code–form split is a
phenomenon at every prime dividing r − s, and that the counterexample is, intrinsically, a
statement about a two-graph.

### 9.6 Rigid primes and free primes

**Theorem 9.8** (proved). Let Γ be a connected strongly regular graph with integral eigenvalues
k > r > s, let p be a prime, and let j be the all-one vector.

(a) *Rigid primes.* Suppose p ∤ (r − s). Choose θ ∈ {r, s} with θ ≢ k (mod p), and let θ′ be the
    other eigenvalue. Let U ⊆ F_pⁿ be the reduction of the lattice ker(A − θ) ∩ Z_pⁿ (p-adic
    integers). Then U is non-degenerate and

        A ≡ (θ − θ′)·P_U + θ′·I + γ·J   (mod p)

    for a constant γ, where P_U is the orthogonal projection onto U. Hence Aut(Γ) = PAut(U).

(b) *Free primes.* Suppose p | (r − s), and put M = A − sI. Then M² ≡ μJ (mod p). M maps j^⊥ to
    itself and squares to 0 there, so C = M(j^⊥) is totally isotropic. M is the Gram matrix of a
    non-degenerate symmetric form on j^⊥/(j^⊥ ∩ C^⊥), with image C. Suppose j ∉ C. Then for every
    symmetric D with Dj = 0 and D(j^⊥) ⊆ C, the matrix M + D satisfies the same identities and has
    image inside C. So the code does not determine Γ modulo p.

*Proof.*

(a)
- (θ − θ′)(θ − k) is a p-adic unit. So the projection onto the θ-eigenspace is p-integral, and
  Z_pⁿ = L_θ ⊕ L′ with L′ = ker((A − θ′)(A − k)). These lattices are orthogonal.
- Modulo p, F_pⁿ = U ⊥ W. So U is non-degenerate, and A ≡ θ on U.
- On W, suppose first θ′ ≢ k. Then W = W_θ′ ⊥ ⟨j⟩, with A ≡ θ′ on W_θ′ and A ≡ k on j, so
  A ≡ θP_U + θ′P_{W_θ′} + kJ/n.
- If instead θ′ ≡ k, then over Z_p, (A − θ′)x = (k − θ′)(x·j/n)·j for x ∈ L′. So A − θ′ maps W
  into ⟨j⟩, and being symmetric it is a multiple of J there.
- Either way A ≡ θP_U + θ′(I − P_U) + γJ.
- A permutation preserving U preserves P_U, I and J, hence A modulo p. Since A has entries 0 and 1,
  it then preserves A. Conversely, every automorphism preserves L_θ, hence U.

(b)
- (A − rI)(A − sI) = μJ and A − rI = M − (r − s)I give M² = (r − s)M + μJ ≡ μJ.
- Mj = (k − s)j, and M is symmetric, so M preserves j^⊥.
- For x, y ∈ j^⊥, (Mx)·(My) = x·M²y = μ(x·j)(j·y) = 0. So C is totally isotropic, and C ⊆ ker M on
  j^⊥.
- Let D be as in the statement. For y ∈ C, Dy is orthogonal to j^⊥ (because z·Dy = Dz·y ∈ C·C = 0),
  so Dy ∈ ⟨j⟩ ∩ C = 0. Hence MD = DM = D² = 0 on j^⊥. ∎

*Consequences.*
- Theorem 9.3 is the case p = 2. The idempotent class (k even, λ odd, μ even) has r − s odd, so 2 is
  rigid. The all-even class has 2 | r − s and 2 | μ, so 2 is free and M ≡ A.
- r − s is unchanged by complementation, so the set of free primes is an invariant of the
  complementary pair.
- A primitive strongly regular graph with integral eigenvalues has r ≥ 1 and s ≤ −2, so r − s ≥ 3:
  *every such graph has a free prime.* In the idempotent class the free primes are odd. Examples:

| graph or family | r − s | free primes |
|---|---|---|
| the bent family Γ_F (§8, §9.1) | 2^{n/2} | 2 |
| srg(99,14,1,2) and its complement | 7 | 7 |
| Moore graph of valency 57 and its complement | 15 | 3, 5 |
| Paley(q²), VO^±(2m,q), H_q(2,h), q odd | a power of q | the characteristic |

So binary idempotency does not remove the code–form split: it moves it to odd primes. The
difference is the lift. At p = 2 every symmetric zero-diagonal matrix is a graph. At an odd prime, a
move inside the fibre of the code must stay {0,1}-valued, and must still give a strongly regular
graph with the condition.

### 9.7 The counterexample as a two-graph

Let T be a regular two-graph on Ω with triple function t (t = ±1 on 3-sets, and
t(abc)t(abd)t(acd)t(bcd) = 1). The *descendant* Δ_v is the graph on Ω ∖ {v} with x ~ y exactly when
t(v,x,y) = −1. Γ_f of §8 is the descendant at 0 of the two-graph of the bent function f.

**Theorem 9.9** (proved; the 4-vertex condition of a descendant is a three-point function).

(a) Aut(Δ_v) = Aut(T)_v.

(b) Put

        Ψ(x, y, v) = Σ_{z,w} t(x,z,w)·t(y,z,w)·t(v,z,w),

    summed over ordered pairs of distinct z, w outside {x, y, v}. For any Seidel matrix S of T this
    is uᵀSu with u = S_x ∘ S_y ∘ S_v (S_x is row x of S, ∘ the entrywise product). Ψ is symmetric in
    x, y, v and does not depend on the choice of S. Then

        ε_{Δ_v}(x, y) = c(t(x,y,v)) − Ψ(x, y, v)/64,

    with constants c(±1) that depend only on the parameters. So Δ_v satisfies the 4-vertex condition
    if and only if Ψ(x, y, v) depends only on t(x, y, v).

(c) Replacing t by −t (the complementary two-graph) complements every descendant and changes Ψ
    to −Ψ.

*Proof.*
- (a) Δ_v determines t: t(x,y,z) = t(v,x,y)·t(v,x,z)·t(v,y,z).
- (b) Normalize S at v, so that Δ_v together with an isolated vertex v has Seidel matrix S. Put
  χ = I + S and expand ε = ½ Σ_{z,w} Π (1 − χ_e)/2 over the five pairs xz, yz, xw, yw, zw, as in
  Step 1 of Theorem B.
  - Every term except the product of all five factors is fixed by S² = (ρ₁ + ρ₂)S − ρ₁ρ₂I, the row
    sums and S_xy.
  - The five-fold term equals −Ψ/64 plus terms of the same kind.
  - The identity t(xzw)t(yzw)t(vzw) = u_z u_w S_zw gives the triple form of Ψ, and switching
    S ↦ DSD sends u to ±Du, which leaves uᵀSu unchanged.
- (c) Negate S. ∎

*Check.* The identity ε + Ψ/64 = c(adjacency) holds exactly on 62 descendants, with and without the
condition: all graphs of 9-4-1-2, 17-8-3-4 and 25-12-5-6, samples on 41 and 49 vertices, and 22
graphs on 63 vertices. Theorem B is the case of a bent two-graph and v = 0.

**What the counterexample is, intrinsically.** T_F, the two-graph of F on F₂²⁰, satisfies the
condition at every point (Theorem B and translation invariance), and translations act on it
transitively. Aut(Δ₀) = 1 by Theorem 9.1, so by (a) Aut(T_F) is exactly the translation group: a
*regular* group. The counterexample is a two-graph with the condition at every point whose group is
transitive but has trivial point stabilisers.

**Which descendants are idempotent.** Let the Seidel eigenvalues be ρ₁ > 0 > ρ₂ (convention:
adjacent = −1, as in Theorem 9.9). The descendants have r = −(1 + ρ₂)/2, s = −(1 + ρ₁)/2, μ = −rs,
k = 2μ and λ = μ + r + s. Since ρ₁ + ρ₂ = −2(r + s + 1), they are idempotent if and only if
ρ₁ + ρ₂ ≡ 0 (mod 4) and μ is even.
- The bent two-graphs have ρ₁ + ρ₂ = −2 (for the Seidel matrix of Γ_f with 0 adjoined), so their
  descendants are never idempotent.
- Conference two-graphs (ρ₁ = −ρ₂) on v ≡ 2 (mod 8) points always give idempotent descendants. Their
  free primes are the primes dividing ρ when ρ is an integer.

*Data* (observed; from the earlier scan, `results/fourvc/scan.log`, and the check above). Conference
graphs are exactly the descendants of conference two-graphs. Among 18440 conference graphs on 41
vertices, 1233 on 49 and 32 on 65 in the catalogues, and the 15 graphs srg(25,12,5,6), the only ones
with the condition are rank 3. So in these catalogues, every point at which a conference two-graph
satisfies the condition has a transitive stabiliser.

### 9.8 A wider sufficient condition in the bent family

**Proposition 9.10** (proved). Let f be bent on F₂ⁿ with f(0) = 0. If f + D_aD_b f is bent for all
a, b, then Γ_f satisfies the 4-vertex condition, with S ≡ 2ⁿ in Theorem B.

*Proof.* G_{ab}(z) = (−1)^{f(z+a+b) + D_aD_bf(z)}, and D_aD_b f is invariant under translation by a
and by b. So G_{ab} is a translate of (−1)^{f + D_aD_bf}, and Ĝ_{ab}² ≡ 2ⁿ. ∎

*Cases.*
- deg f ≤ 3: D_aD_b f is affine (Theorem B(ii)).
- Maiorana–McFarland f(x, y) = x·π(y) + g(y) with deg π ≤ 2 and *any* g. Here
  D_{(a,b)}D_{(a′,b′)} f = x·c + φ(y) with c constant, so f + D D f = x·(π(y) + c) + g′(y) is again
  Maiorana–McFarland. Degrees up to n/2 occur.

*Observed* (F₂⁸, `scripts/bent_degree_test.py`):
- With π linear and deg g = 4, the graphs have degree 4, satisfy the condition, and have 2-rank 14
  (versus 8 for the degree-3 controls).
- With π a random permutation (f of degree 4), none of four examples satisfies it. S then takes 8
  to 10 values, and the 2-rank is 24 to 28.

So in the bent family the condition is not a degree condition. It is closure of f under the twists
f ↦ f + D_aD_b f. The involutions of Corollary B1, (x, y) ↦ (x + Ry, y), do not involve g, so they
persist in the new graphs whenever the R-space is non-zero.

### 9.9 Where the idempotent question stands

Open, for every idempotent parameter set, including partial quadrangles and their complements. What
the mathematics now says:
- *At 2:* rigid. Aut(Γ) = PAut(C₂), and no rank-two move keeps the binary code (Theorems 9.3, 9.5).
- *At odd free primes:* the code–form split exists (Theorem 9.8(b)). An asymmetric example could
  come from a form-layer move there, provided the move keeps the matrix {0,1}-valued and keeps both
  the strongly regular property and the condition. This is the precise odd-prime analogue of the
  counterexample's coupling. No such move is known.
- *Through two-graphs:* the counterexample's own structure reaches the idempotent class only via
  two-graphs with ρ₁ + ρ₂ ≡ 0 (mod 4), chiefly conference two-graphs on v ≡ 2 (mod 8) points. The
  question there is whether some point has a Ψ-regular descendant and a trivial stabiliser. The
  catalogued cases have none.

Two concrete next questions:
1. Construct a form-layer move at an odd free prime that keeps the strongly regular property, or
   show that the {0,1} lift prevents it.
2. Find a conference two-graph with a point where Ψ is regular and the stabiliser is trivial, or
   show that Ψ-regularity at a point of a conference two-graph forces a non-trivial stabiliser.

Question 1 is answered negatively for the 99-graph and the Moore graph of valency 57 in §9.10.

### 9.10 Rigidity at free primes: the counting criterion, audited and generalized

*Notation.* Let p | r − s, and θ ∈ Z with θ ≡ r ≡ s (mod p). The *code* of Γ at p is
C_p(Γ) = im(A − θI) over F_p. The *fibre* F_p(Γ) is the set of strongly regular graphs with the same
parameters on the same vertex set and the same code. Γ is *rigid at p* if F_p(Γ) = {Γ}, and *rigid up
to complementation* if F_p(Γ) ⊆ {Γ, Γ̄}. At primes p ∤ r − s, Γ is always rigid (Theorem 9.8(a)).

**Lemma 9.11** (proved). Let Γ′ ∈ F_p(Γ), and let d be column v of A′ − A. Its negative support
S ⊆ N(v) consists of removed neighbours and its positive support T ⊆ V ∖ N[v] of added ones, with
|S| = |T| = h. Then (A − θI)d ≡ −h·j (mod p). If p ∤ n or p | μ, then h ≡ 0 (mod p) and Ad ≡ θd.

*Proof.* d ∈ C_p, so (A − θI)d ∈ im((A − θI)²) = im(μJ) ⊆ ⟨j⟩ modulo p, because
(A − θI)² ≡ (A − rI)(A − sI) = μJ. Its v-th coordinate is −h. Its coordinates also sum to
(k − θ)·Σd = 0, so nh ≡ 0. If p | μ, then (A − θI)d ≡ 0 directly. ∎

**Theorem 9.12** (the criterion was found in discussion; the general form and the parity statement
are proved here). Let p be an odd prime with p | r − s, and p ∤ n or p | μ. Put
L = min{z ∈ Z : z ≥ −λ, z ≡ −θ (mod p)}. If L > μ, then every column of A is the only {0,1}-vector of
weight k, vanishing at v, in its coset of C_p. In particular Γ is rigid at p. Moreover, since
2θ ≡ r + s = λ − μ (mod p):
- if λ − μ is even, L ≤ (μ − λ)/2 ≤ μ, so the criterion never applies;
- if λ − μ is odd, L > μ ⟺ p > λ + μ.

Codes of Γ and Γ̄ agree (after adjoining j if necessary), so rigidity is invariant under
complementation. The criterion may therefore be applied to whichever of Γ, Γ̄ has the smaller
λ + μ; λ − μ has the same parity for both.

*Proof.*
- For i ∈ S, (Ad)_i = |N(i) ∩ T| − |N(i) ∩ S|. This is ≥ −λ (S ⊆ N(v) and i ~ v) and ≡ −θ, so it is
  ≥ L. Hence |N(i) ∩ T| ≥ L, and e(S, T) ≥ Lh.
- Each t ∈ T is a non-neighbour of v, so |N(t) ∩ S| ≤ μ, and e(S, T) ≤ μh. If L > μ, then h = 0.
- The congruence −θ ≡ (μ − λ)/2 is what the count must meet: each local value lies in the window
  [−λ, μ].
  - If μ − λ is even, the residue is represented by (μ − λ)/2, the centre of the window.
  - If it is odd, the residue is represented by (μ − λ ± p)/2. Both lie outside the window exactly
    when p > λ + μ. ∎

*The arithmetic behind it.* Rigidity at an odd free prime is decided by where the residue of θ falls
relative to the window [−λ, μ]. The parity of λ − μ, that is, whether 2 is a rigid prime, decides
whether the residue is the centre of the window or its antipode.

The criterion gives the two cases found in discussion, (99,14,1,2) at p = 7 (L = 4 > 2) and
(3250,57,0,1) at p = 3 (L = 2 > 1), and also (10,3,0,1) at p = 3.

**Proposition 9.13** (proved; the case p | n, p ∤ μ). For two realizations with the same code, write
D = A′ − A.
- (A − θI)D = j·wᵀ with w ≡ 0 or w ≡ −2μ·j. So either every column has h ≡ 0 (mod p), and the count of
  Theorem 9.12 applies, or every column has h ≡ 2μ (mod p).
- For (50,7,0,1) and (3250,57,0,1) at p = 5 the second branch is impossible, so both graphs are rigid
  at 5.

*Proof.*
- The columns of D lie in C_p, so D = (A − θI)Y. Then (A − θI)D = μJY = j·wᵀ, D(A − θI) = w·jᵀ and
  D² = w·wᵀ/μ.
- Comparing (A′ − θI)² ≡ μJ ≡ (A − θI)² gives j·wᵀ + w·jᵀ + w·wᵀ/μ ≡ 0. The diagonal gives
  w_i ∈ {0, −2μ}, and the off-diagonal entries give (μ + w_i)(μ + w_l) ≡ μ², so w is constant.
  Row v gives w_v ≡ −h.
- *Moore graphs at 5, second branch.* The residues are 1 on S and 3 on N(v) ∖ S. Summing (Ad)_u over
  N(v), which totals (μ − λ)h = h, forces h = k: every neighbour is removed. Then each vertex w of the
  block P(u) = N(u) ∖ {v} outside T has |N(w) ∩ T| ≡ 4 (mod 5). But the whole block meets T in only
  h − 1 = k − 1 edges, so 4(k − 2) ≤ k − 1. That is impossible for k = 7, 57. ∎

**Theorem 9.14** (proved; conference graphs of prime order). Let Γ be a conference graph on a prime
number p of vertices.
- F_p(Γ) = {Γ, Γ̄}, with the code im(A + I/2) over F_p.
- Γ is rigid at every other prime.

*Proof.*
- (A + I/2)² = (p/4)I + μJ ≡ μJ, and p | n with p ∤ μ, so Proposition 9.13 applies.
- If h ≡ 0, then h = 0, because h ≤ k < p.
- If h ≡ 2μ = k, then h = k at every vertex: every column is complemented, and Γ′ = Γ̄. Conversely
  Γ̄ ∈ F_p(Γ), because j ∈ C_p.
- At ℓ ≠ p, r − s = √p is an ℓ-adic unit, and Theorem 9.8(a) applies over Z_ℓ[√p]. ∎

*Example.* For Paley(p), A + I/2 has entries (1 + (j − i)^{(p−1)/2})/2. So C_p is the Reed–Solomon code
of polynomials of degree ≤ (p − 1)/2, of dimension (p + 1)/2. AGL(1, p) preserves it. AGL(1, p) has
order p(p − 1) = 2|Aut(Paley(p))|, so by Theorem 9.15 below PAut(C_p) = AGL(1, p), and the extra half
maps Γ to Γ̄.

*Checks* (`scripts/rigid_decode.py`, column-wise decoding by meet in the middle):
- Petersen at 3: unique at every vertex.
- Paley 13 at 13, Paley 17 at 17, and all 41 conference graphs on 29 vertices at 29: the column or its
  complement, at every vertex. So does Paley 9 at 3, which neither theorem covers.

**Which parameter sets are certified** (`scripts/rigid_param_table.py`, feasible primitive parameter
sets with n ≤ 1300, one per complementary pair).
- Of 2168 parameter sets, 121 are certified rigid at every prime by Theorems 9.8 and 9.12–9.14:
  - 104 are conference parameter sets of prime order;
  - 17 are integral: (10,3,0,1), (50,7,0,1), (57,14,1,4), (85,14,3,2), (99,14,1,2), (196,39,2,9),
    (232,33,2,5), (342,33,4,3), (364,33,2,3), (430,39,8,3), (507,46,5,4), (630,68,1,8),
    (676,45,2,3), (856,95,6,11), (1086,155,4,25), (1156,77,6,5), (1236,95,10,7).
- Of the 17 integral ones, the Petersen and Hoffman–Singleton graphs exist. (57,14,1,4) does not
  (Wilbrink–Brouwer 1983), and (85,14,3,2) does not (Shpectorov–Zhao, 2025 preprint). For the others
  we know of no construction.
- At the free primes where certification fails, the reasons are: λ − μ even (2652 instances), p ≤ λ + μ
  (1240), or an unresolved second branch of Proposition 9.13 (5).
- (3250,57,0,1) lies beyond the table and is certified at 3 and 5.

### 9.11 Rigidity and symmetry: the exact relationship

**Theorem 9.15** (proved). For every strongly regular graph Γ and prime p, PAut(C_p(Γ)) acts on the
fibre F_p(Γ), and Aut(Γ) is the stabiliser of Γ. Hence

    |PAut(C_p(Γ))| = |Aut(Γ)|·|PAut(C_p(Γ))·Γ| ≤ |Aut(Γ)|·|F_p(Γ)|.

In particular:
- (a) If Γ is rigid at p, then Aut(Γ) = PAut(C_p(Γ)).
- (b) If Γ is rigid up to complementation, then [PAut(C_p) : Aut(Γ)] ≤ 2, with equality exactly when Γ
  is self-complementary. Then Γ has an involution (Lemma 6).
- (c) If Aut(Γ) = 1, then |F_p(Γ)| ≥ |PAut(C_p(Γ))| at every prime.

*Proof.* If π ∈ PAut(C_p), then πΓ is a strongly regular graph with the same parameters and code
πC_p = C_p. ∎

Call p a *gap prime* of Γ when PAut(C_p(Γ)) ≠ Aut(Γ). A graph whose asymmetry is not visible in some
code needs a gap prime there. By Theorems 9.8 and 9.12–9.13:
- gap primes divide r − s;
- if r − s is odd, a gap prime p satisfies p ≤ min(λ + μ, λ̄ + μ̄), or p | n and p ∤ μ with the second
  branch of Proposition 9.13 occurring.

*Data.*
- The counterexample has the gap prime 2 (r − s even), with [PAut(C₂) : Aut] ≥ 162.
- In srg(36,14,4,6), r − s = 6 (`scripts/code_gap.py`):

| graph | 4-vertex condition | \|Aut\| | \|PAut(C₂)\| |
|---|---|---|---|
| #177 | yes | 32 | 262144 |
| #178 | yes | 24 | 147456 |
| #179 | yes | 64 | 2048 |
| #180 (rank 3) | yes | 12096 | 12096 |
| #1, #2, #3 | no | 4 | 4096, 2048, 4096 |

**Rigidity at every prime does not force symmetry.** By Theorem 9.14 the conference graphs of prime
order are rigid at every prime, up to complementation at p. Many are asymmetric
(`scripts/aut_batch.py`):

| vertices | graphs | trivial group | with the 4-vertex condition |
|---|---|---|---|
| 29 | 41 | 18 | Paley(29) only |
| 37 | 6760 | 6726 | Paley(37) only |
| 41 | 18440 | 11288 | Paley(41) only |

Their asymmetry is visible in every code: PAut(C_p) = Aut = 1 at every prime.

So Theorem 9.15 is the exact relationship. Rigidity does not produce symmetry; it moves the question
into the code. Rigidity at one prime already gives Aut = PAut(C_p), and non-free primes are always
rigid. What rigidity at every prime adds is that Γ has no gap prime. Then Γ is symmetric if and only
if C_p(Γ) is symmetric for some prime, equivalently for every prime. This removes every
code-preserving deformation (the counterexample's mechanism) but not asymmetry of the codes
themselves.

**Parity, observed** (column-wise decoding, `results/fourvc/rigid_decode.log`).
- *λ − μ odd:* decoding is unique (column or complement for conference parameters) at every free
  prime tested, including where Theorem 9.12 does not apply:
  - (25,12,5,6) at 5: all 15 graphs, all vertices;
  - (26,10,3,4) at 5: all 10 graphs, all vertices;
  - (21,10,3,6) at 5, (25,8,3,2) at 5 and (36,14,7,4) at 7.
- *λ − μ even, at p = 2:* non-unique in every family tested: (15,6,1,3), (16,5,0,2), (16,6,2,2),
  (27,10,1,5), (28,12,6,4) and (36,14,4,6).
- *λ − μ even, at odd p:* mixed. (27,10,1,5) and (28,12,6,4) are unique at 3, but in (36,14,4,6)
  every graph has 14 other decodings per column at 3.

> **Conjecture R.** If λ − μ is odd, every strongly regular graph is rigid at every prime (up to
> complementation for conference parameters).

Proved for free primes p > min(λ + μ, λ̄ + μ̄) with p ∤ n or p | μ, and for the cases of
Proposition 9.13 and Theorem 9.14.

**The 4-vertex condition in rigid families.** In every family tested in which all graphs are rigid at
every prime, the only graphs with the condition are rank 3:
- the conference graphs on 29, 37 and 41 vertices;
- (25,12,5,6) and (26,10,3,4), by the observed decoding (none in the latter).

Every 4VC graph with a small group that we know (the counterexample, #177–#179) has a gap prime.

> **Conjecture S.** A strongly regular graph that satisfies the 4-vertex condition and is rigid at
> every prime has a non-trivial automorphism.

Neither hypothesis can be dropped: the counterexample has the condition and a gap prime, and the
conference graphs above are rigid and asymmetric. With Conjecture R, Conjecture S says that every
graph with the condition and λ − μ odd is symmetric. This class is closed under complementation and
contains the idempotent class.

### 9.12 Partial quadrangles and the window

The restoration of rigidity is arithmetic, not geometric. Theorem 9.12 needs λ − μ odd and every
odd free prime larger than λ + μ (on the side of the complementary pair where this is smaller).
- The Moore graphs (λ = 0, μ = 1) satisfy this at every free prime: (10,3,0,1) at 3, (50,7,0,1) at 5
  (Proposition 9.13), and (3250,57,0,1) at 3 and 5.
- In the family λ = 1, μ = 2:
  - (99,14,1,2) is certified at its only free prime, 7;
  - (6273,112,1,2) and (494019,994,1,2) are certified at 7 but not at 3 = λ + μ;
  - (243,22,1,2), whose only free prime is 3, is not certified.
- Most generalized quadrangles have λ − μ = s − t − 2 even (s ≡ t mod 2). For them 2 is a free prime
  and the count is vacuous. The collinearity graphs of GQ(2,2) and GQ(2,4) decode non-uniquely at 2.
- Families that cannot be partial quadrangles are certified too: all conference graphs of prime order,
  and integral sets where λ + 1 does not divide k, such as (85,14,3,2), (342,33,4,3) and
  (430,39,8,3).
- Partial-quadrangle parameter sets are nevertheless over-represented: 11 of the 17 certified integral
  sets have them, for example (196,39,2,9) = PQ(3,12,9) and (364,33,2,3) = PQ(3,10,3). Their k = s(t + 1)
  is large compared with λ + μ, so their free primes, which have size about 2√k, tend to exceed the
  window.

What the 99-graph and the Moore graphs share with the other rigid families is a narrow local window
[−λ, μ] relative to the free primes, together with λ − μ odd.

### 9.13 Connections

- *Orbit counting.* Σ_{Γ up to isomorphism} 1/|Aut(Γ)| = N/n!, where N counts labelled graphs with the
  parameters. Rigidity at p bounds N by the number of labelled codes that occur, and symmetry is
  forced when that number is below n!. In the families above it is far larger, so this route gives
  nothing there. It is the graph analogue of the Smith–Minkowski–Siegel mass formula, where class
  number one fixes |Aut| from local data.
- *Peeters (1995):* graphs of minimal p-rank are determined by it in several families. This is a
  uniqueness statement at a free prime about isomorphism classes, not about fibres.
- *Brouwer–van Eijl (1992):* p-ranks are determined by the parameters when p ∤ r − s. This is the rank
  shadow of Theorem 9.8(a).
- *Codes with forced symmetry.* For Paley(p), the code is a Reed–Solomon code, whose symmetry
  AGL(1, p) comes from its algebraic definition (as in Gleason–Prange for quadratic residue codes).
  Rigidity transfers it to the graph.
- *Lattices.* For a column difference d ⊥ j, Lemma 9.11 says (A − sI)d ≡ 0 (mod p) when p ∤ n or
  p | μ. That
  is, the component of d in the r-eigenspace has denominator dividing (r − s)/p instead of r − s: the
  p-part of the glue between the eigenlattices L_r and L_s is trivial. Rigidity at p means that no
  column-difference vector has trivial p-glue. Conjecture R asks for this whenever λ − μ is odd.

### 9.14 The GF(7) code of a putative 99-graph

The reconstruction direction is continued in [CODE99.md](CODE99.md). It covers:
- the code as the Seidel code modulo 7;
- uniqueness and symmetry from the fractional theorem (convexity);
- the code as the 7-glue of the eigenlattices, of even dimension, carried by an elliptic quadratic
  space;
- an equivalent partial-ovoid problem over GF(7);
- the lower bound on the code dimension (Theorem 4.3), and a comparison with the Golay and
  Berlekamp–van Lint–Seidel constructions.

### 9.14 Conjecture S for conference graphs of prime order

Conference graphs of prime order p are the only populated family known to be rigid at every prime
(Theorem 9.14). When p ≡ 1 (mod 8) they also have A² ≡ A (mod 2) and λ − μ odd: the 99-graph's regime.
Conjecture S restricted to them reads:

> **Conjecture S_conf.** A conference graph of prime order that satisfies the 4-vertex condition is a
> Paley graph.

(A conference graph of prime order with a non-trivial automorphism of order p is a circulant, hence Paley;
so S_conf is equivalent to S on this family once asymmetric and non-Paley symmetric cases are excluded.)
It holds on the complete catalogues for 29 and 37 vertices and on Spence's catalogue of 18440 graphs on 41
vertices, which we do not know to be complete (§9.11). Three new facts follow.

**Proposition 9.16** (proved). The counterexample's mechanism cannot produce conference graphs of prime
order. A two-graph developed over a group G acting regularly on its v points (Seidel matrix
S_{x,y} = f(x⁻¹y), as for bent two-graphs) gives F = Σ f(g)g ∈ Z[G] with F² = (v − 1)·1 when S is a
conference matrix. The trivial character gives (Σ_g f(g))² = v − 1, so v − 1 must be a perfect square. For
prime-order descendants v − 1 = p. (Theorem 9.19 below removes both restrictions: no regular group at all, for
any v > 2, with or without switchings.)

**Proposition 9.18** (proved). The untwisted form of that mechanism fails for conference two-graphs of
every order over abelian and dihedral groups. There is no F = Σ f(g)g ∈ Z[G] with f(1) = 0, f(g) = ±1
otherwise, f(g⁻¹) = f(g) and F² = (v − 1)·1 when |G| = v > 2 and G is abelian or dihedral. So no conference
two-graph admits a regular abelian or dihedral group acting without switching.

*Proof.* The trivial character gives v − 1 = q², so q is odd and v = 2m with m odd. A group of order 2m with
m odd has a normal subgroup N of index 2. The two characters trivial on N give Σ_{N∖1} f ± Σ_{G∖N} f = ±q;
the first sum is even, so it is 0 and the second is ±q.
- *Abelian, G = Z₂ × H.* Let F₀, F₁ ∈ Z[H] be the restrictions of F to H and to the other coset. For each
  character ψ ≠ 1 of H the two extensions to G give ψ(F₀) ± ψ(F₁) = ±q, so exactly one of ψ(F₀), ψ(F₁) is
  ±q and the other is 0. Parseval for F₁ (m coefficients ±1) gives q² + b·q² = m², with b the number of
  ψ ≠ 1 with ψ(F₁) = ±q. Hence q | m. But q² = 2m − 1 is coprime to m, so q = 1.
- *Dihedral, G = D_m.* In a 2-dimensional irrep ρ, the rotation part of F is a scalar cI (F is symmetric)
  and the reflection part is a traceless symmetric R. Then ρ(F)² = (c² + |R|²)I + 2cR = q²I forces cR = 0,
  so c ∈ {0, ±q}. Parseval for the rotation part (m − 1 coefficients ±1, total 0) gives 2a·q² = m(m − 1),
  with a the number of irreps where c = ±q. Since gcd(q², m) = 1, q² must divide m − 1 = (q² − 1)/2, which
  is impossible for q ≥ 3. ∎

Brute force agrees (no solutions): Z_v for every even v ≤ 30, and D₃, D₅, D₁₃, which include the square
cases v − 1 = 9 and 25.

**Theorem 9.19** (proved). No conference two-graph on v > 2 points has a group of automorphisms acting
regularly on its points, with or without switchings. The order v need not be prime.

*Proof.* Let G act regularly. Then |G| = v ≡ 2 (mod 4), so G = N ⋊ ⟨τ⟩ with N of odd order v/2 and τ an
involution.
- *Switchings can be removed.* The switchings attached to the elements of G form a class in H¹(G, M), with
  M = {±1}^Ω/{±1}.
  - Because the action is regular, {±1}^Ω is a coinduced module. So H¹(G, M) ≅ H²(G, Z₂).
  - Restriction to the Sylow 2-subgroup ⟨τ⟩ is injective on H²(G, Z₂), so it suffices to untwist τ alone.
  - Suppose S(τx, τy) = d(x)d(y)S(x, y). Apply this to a 2-cycle (x, τx): symmetry of S gives d(x)d(τx) = 1.
    Put d′ = 1 on one point x of each 2-cycle and d′(τx) = d(x). The switched matrix d′Sd′ is then
    τ-invariant.
  - So some Seidel matrix of T is G-invariant: S_{x,y} = f(x⁻¹y) with f(1) = 0, f = ±1 elsewhere and
    f(g⁻¹) = f(g). Then F = Σ f(g)g satisfies F² = q²·1 in Z[G], with q² = v − 1 (Proposition 9.16).
- q is odd, and gcd(q, |G|) = gcd(q, q² + 1) = 1.
- *Coset sums.* For K ⊴ G put s(h) = Σ_{x∈hK} f(x) for h ∈ G/K, and F̄ = Σ s(h)h ∈ Z[G/K]. Then F̄² = q²·1,
  s(h⁻¹) = s(h), and:
  - *(Parseval)* The coefficient of 1 in F̄² gives Σ_h s(h)² = q².
  - *(Divisibility)* If G/K is abelian, then q | s(h) for every h. Indeed ψ(F̄) = ±q for every character ψ.
    The signs are Galois-invariant, so Σ_ψ ψ(F̄)ψ(h⁻¹) is q times a rational integer. Fourier inversion then
    gives |G/K|·s(h) ∈ qZ.
  - *(Parity)* If |K| is odd and hK ≠ K, then s(h) is a sum of |K| terms ±1, so it is odd.
- *Step 1: G/[G, G] = Z₂.*
  - Take K = [G, G]. It lies in N, so |K| is odd.
  - Every coset hK ≠ K has s(h) odd and divisible by q, so |s(h)| ≥ q. Parseval allows at most one such
    coset.
  - Now G/[G, G] ≅ A^τ × Z₂, where A = N/[N, N] and A^τ is its τ-fixed part. So A^τ = 1: τ inverts A.
- *Step 2: A = 1.*
  - Take K = [N, N]. Then G/K = A ⋊ ⟨τ⟩ is generalised dihedral.
  - Write F̄ = F̄₀ + F̄₁τ with F̄₀, F̄₁ ∈ Z[A]. Since τ inverts A and F̄₀ is symmetric,
    F̄² = (F̄₀² + F̄₁F̄₁*) + 2F̄₀F̄₁τ. So F̄₀F̄₁ = 0 and F̄₀² + F̄₁F̄₁* = q².
  - For every character ψ of A, ψ(F̄₀) is real and ψ(F̄₀)ψ(F̄₁) = 0. Hence ψ(F̄₀) ∈ {0, ±q}.
  - The Galois argument, applied to F̄₀, gives q | s(a) for every a ∈ A. For a ≠ 1, s(a) is odd, so
    |s(a)| ≥ q, and Parseval gives |A| ≤ 2. So A = 1.
- So N is a group of odd order with N = [N, N]. By Feit–Thompson it is solvable, hence trivial, and v = 2. ∎

Step 1 alone covers the abelian case of Proposition 9.18, and Step 2 alone covers the dihedral case. A direct
search over all five groups of order 50 (v − 1 = 49, the first order not settled by brute force before)
agrees: no admissible f (`scripts/regular50_all.py`; `scripts/regular50_conference.py` for Z₅ × D₅, the one
group of order 50 that is neither abelian nor generalised dihedral). For each group the Fourier reduction
was checked against the eigenvalues of S on random symmetric f.

**Corollary 9.20.** Let T be a conference two-graph on v > 2 points. If Aut(T) is transitive on points, every
descendant has a non-trivial automorphism. So every asymmetric conference graph, of any order, is a descendant
of a conference two-graph with an intransitive automorphism group.

*Proof.* |Aut(T)| = v·|Aut(Δ_v)| by Theorem 9.9(a). If Aut(Δ_v) = 1, then Aut(T) is transitive with trivial
point stabilisers, i.e. regular, which Theorem 9.19 forbids. ∎

**Proposition 9.21** (proved). Let T be a conference two-graph on v points with v − 1 not a perfect square (for
example v − 1 prime). Every involutory automorphism of T fixes f ≡ 2 (mod 4) points, in particular at least
two. Equivalently: an involution of a conference graph of non-square order fixes 1 (mod 4) vertices, and
exactly half of its 2-cycles are edges.

*Proof.*
- Write S(tx, ty) = d(x)d(y)S(x, y). Then M = D·P_t commutes with S.
- Since √(v − 1) is irrational, tr(M S) = √(v − 1)·(tr M|_{V₊} − tr M|_{V₋}) must vanish: the traces are
  algebraic integers in Q(i), and √(v − 1) ∉ Q(i).
- A fixed point x contributes S(x, x) = 0 to tr(MS). For a 2-cycle (x, tx), symmetry of S gives
  d(x)d(tx) = 1, so the 2-cycle contributes 2d(x)S(x, tx) = ±2.
- So the number of 2-cycles, (v − f)/2, is even. For a descendant (d = 1 at the fixed point v) this says
  that half of the 2-cycles are edges. ∎

*Check.* All 7020 involutions among the generators of the automorphism groups in the 37- and 41-vertex
catalogues fix 1 (mod 4) vertices and have half of their 2-cycles on edges.

*Consequences* (for v − 1 not a square, so for every prime order):
- *Theorem 9.19 again, without Feit–Thompson.* A regular group has even order, so it contains a fixed-point-free
  involution, which Proposition 9.21 forbids.
- *Transitive groups give involutions.* If Aut(T) is transitive, then |Aut(T)_v| is even, so every descendant
  has an involution. Indeed |Aut(T)| = v·|Aut(T)_v| with v ≡ 2 (mod 4). If |Aut(T)_v| were odd, a Sylow
  2-subgroup would be generated by one involution t. By Proposition 9.21, t fixes some point x, so it lies
  in the stabiliser Aut(T)_x, which has the same odd order: a contradiction.

**Proposition 9.22** (proved). Let T be a non-Paley conference two-graph on p + 1 points, p prime.
- (a) p ∤ |Aut(T)|.
- (b) Let G ≤ Aut(T) be abelian and have a regular orbit O. Assume G has odd order, or G is cyclic. Then
  |G| ≤ (p + 1)/2, with equality exactly when G acts semiregularly with two orbits.

*Proof.*
- (a) An element of order p fixes one point and is a p-cycle on the rest, so that descendant is a circulant
  conference graph of prime order. Its connection set D has character values in Q(√p), so it is fixed by the
  squares of Z_p^*; hence D is the set of squares or of non-squares, and T is Paley.
- (b) Switch so that S is G-invariant up to a cocycle that is trivial in H²(G, C^*). This is automatic for
  these G: for odd order H²(G, Z₂) = 0, and a cyclic group has trivial Schur multiplier. So every irreducible
  representation of the twisted algebra is one-dimensional, with values in Q(ζ_N) for some N with p ∤ N.
  - S² = pI on O gives F² + R = p, with F = S_{O,O} and R = S_{O,O^c}S_{O^c,O}, both in that algebra.
  - For each character ψ, ψ(F)² = p − ψ(R). Here ψ(R) = 0 is impossible, since √p ∉ Q(ζ_N).
  - So R has rank |G|, while rank R ≤ |O^c| = p + 1 − |G|.
  - At equality, |G| = (p + 1)/2 is odd (p ≡ 1 mod 4), so G acts without switchings. The modules of the
    G-orbits in O^c have dimensions adding up to |G| = rank R, so every character occurs in exactly one of
    them. The trivial character occurs in every orbit's permutation module, so O^c is a single orbit, and it
    is regular. ∎

*Corollary.* If T is a non-Paley conference two-graph of prime order p, every automorphism g with a cycle of
length o(g) has o(g) ≤ (p + 1)/2. Indeed ⟨g⟩ is cyclic and that cycle is a regular orbit. In particular every
prime dividing |Aut(T)| is at most (p + 1)/2: an element of prime order r with (p + 1)/2 < r < p would have
exactly one r-cycle, and r = p forces Paley.

A descendant with trivial stabiliser sits at a point of a regular orbit of Aut(T) (when Aut(T) ≠ 1). So, for
abelian symmetry of odd order or cyclic symmetry, the two-orbit families are the extremal case of a symmetric
two-graph with an asymmetric descendant. Those are the torus families searched completely below for p ≤ 53:
the cyclic nonsplit family, Z₃² and Z₃ × Z₉. For nonabelian G of odd order the same argument gives the weaker
bound |O^c| ≥ Σ_ρ dim ρ, since a kernel of ρ(R) carries ±√p in equal numbers and so has even dimension.

So the counterexample's mechanism cannot occur for conference two-graphs of any order. That mechanism is a
two-graph with the condition at every point and a transitive group with trivial point stabilisers (§9.7). A
counterexample to S_conf, or to Conjecture S among conference graphs of any order, needs a two-graph whose group
is intransitive.

*Correction.* An earlier version of this section said that Paley two-graphs contain regular dihedral groups
(normalisers of nonsplit tori) acting with switchings. That is false. For p ≡ 1 (mod 4), every involution of
PSL(2, p) has two fixed points on PG(1, p), so no subgroup of even order acts regularly. The nonsplit torus of
order (p + 1)/2 is semiregular with two orbits, and its dihedral normaliser is not regular. The torus families
searched below are therefore not "regular groups with switchings". They are the next case: a group with two
regular orbits, at whose points the descendants are pairwise isomorphic.

**Theorem 9.17** (proved, using Ball's classification of MDS codes over prime fields). Let p ≡ 1 (mod 4) be
prime and T a conference two-graph on p + 1 points with Seidel matrix S. The rows of S span modulo p a
self-dual code C_T of length p + 1 and dimension (p + 1)/2. Then T is the Paley two-graph if and only if
C_T is MDS.

*Proof.*
- S² = pI and det S = ±p^{(p+1)/2}. Every elementary divisor of S over Z_p divides p, so exactly
  (p + 1)/2 of them equal p. Hence rank_p S = (p + 1)/2, and C_T = C_T^⊥.
- *Paley ⇒ MDS.* For the Paley conference matrix S_{ab} = χ(x_b − x_a) ≡ (x_b − x_a)^{(p−1)/2}, and the
  row of ∞ is constant. So C_T is the doubly extended Reed–Solomon code of binary forms of degree
  (p − 1)/2, which is MDS.
- *MDS ⇒ Paley.* For k = (p + 1)/2 ≤ p, Ball (JEMS 2012) proved that an MDS code of length p + 1 over F_p
  comes from a normal rational curve. So after a bijection of the points with PG(1, p) (standard
  representatives) and scalars v_b ≠ 0, every codeword is (v_b F(β_b))_b for a binary form F of degree
  d = (p − 1)/2.
  - Write row a of S as S_{ab} = v_b F_a(β_b). Then F_a(β_a) = 0, and F_a(β_b)² = v_b⁻² for b ≠ a.
  - F_a² is a form of degree p − 1. Evaluations of such forms at the p + 1 points make up a [p + 1, p]
    code whose dual is spanned by the all-ones vector (Σ_{x∈F_p} x^j = 0 for j < p − 1, and −1 for
    j = p − 1). Hence Σ_{b≠a} v_b⁻² = 0 for every a, so v_a⁻² = Σ_b v_b⁻² = Λ is independent of a.
  - A form of degree p − 1 is determined by its values at the p + 1 points. F_a² takes the value Λ off β_a
    and 0 at β_a, so F_a² = Λ·L_a^{p−1}, where L_a = x − x_a y (or y if β_a = ∞). Unique factorization
    gives F_a = ±√Λ·L_a^{(p−1)/2}.
  - Therefore S_{ab} = ε_a δ_b P_{ab}, with ε, δ = ±1 and P the Paley conference matrix (Legendre symbol,
    bordered by ones). Since S and P are symmetric, ε = ±δ, so S is a switching of P. ∎

So, through rigidity (Theorem 9.14), S_conf is equivalent to: *the 4-vertex condition forces the p-ary code
of a conference graph of prime order to be MDS.* Non-Paley codes are nowhere near MDS
(`scripts/conf_code_mds.py`, `scripts/conf_code_mds_catalog.py`). A random set of (p + 1)/2 columns is
singular with frequency about 1/p, as for a random code:
- on 29 vertices, in 1000 samples, Paley shows 0 singular sets and the other 40 graphs show 27–51;
- on 37 vertices, in 300 samples, Paley and two others show 0. The two others show 86 and 93 in 3000
  samples, so their zeros were sampling luck. The other 6757 graphs show 1–22.
- on 41 vertices (all 18440 catalogued graphs), in 300 samples, seven show 0. In 3000 samples Paley (#3276,
  group 820) shows 0 and the other six show 65–91.

Since Theorem 9.17 is a proof, these counts check it rather than add evidence for S_conf. What they add
is that the codes of all other conference graphs, symmetric or not, look like random codes, not like
near-MDS ones.

**The other family with the 99-graph's eigenvalues.** srg(50,21,8,9) has eigenvalues 3 and −4 and
λ − μ = −1, and there λ = 8, so the 4-vertex condition carries information. None of the 18 known graphs
satisfies it; two of them are asymmetric. In all catalogued families the only graphs with the condition
that are not rank 3 remain #177–#179 on 36 vertices, which have the gap prime 2 (`results/fourvc/scan.log`).

**How S_conf relates to the 99-graph.** For the 99-graph, Conjecture S is the partial-quadrangle case.
There λ = 1 makes the 4-vertex condition automatic, so the statement is "rigid at every prime implies
symmetric". The only populated family in that regime is the Moore graphs on 10 and 50 vertices, which are
symmetric. Conference graphs of prime order are where the condition carries information, so they test
whether "condition plus rigidity" can force symmetry at all. A proof of S_conf would not settle the
99-graph by itself; its mechanism would have to transfer. The step S_conf ⟸ (4-vertex condition ⇒ MDS)
is specific to prime-order conference graphs.

**Searches for a counterexample** (observed; `scripts/paley_switch_4vc.py`, `scripts/dc_conference_sat.py`,
`scripts/dc2_conference_sat.py`):
- Paley(p) has no Godsil–McKay 4-set at all for p = 29, 37, 41, 53, so switching cannot even start.
- *Split-torus family.* Two-graphs invariant under a cyclic group of order (p − 1)/2 fixing two points.
  The conditions reduce to ±1 sequences (a, b) with P_a + P_b ≡ −2. Complete CP-SAT enumeration for p ≤ 53:
  only Paley, except one non-Paley two-graph at p = 37 (groups 18 at the fixed points, 1 elsewhere) without
  the condition.
- *Nonsplit-torus family.* Two-graphs invariant under a cyclic group of order (p + 1)/2 acting
  semiregularly, with Seidel matrix [[A, B], [Bᵀ, −A]] and P_a + P_b ≡ 0. Complete for p ≤ 53: only Paley,
  except two non-Paley two-graphs at p = 37 (descendant groups 1 and 3) without the condition.
- The non-Paley examples miss the condition by a spread, not a shift. On 37 vertices Paley has ε = 10 on
  every edge and 18 on every non-edge; the non-Paley ones have 9–13 and 15–19, with the same means, as
  identity (1) forces. For conference parameters (1) reads α + β = C(λ, 2), so the 4-vertex condition is
  exactly zero variance of ε on edges and on non-edges.
- *Two regular orbits, any group N of odd order* (`scripts/group_torus_mitm.py`, exhaustive by meet in the middle
  in Z[N]: A² + BB* = p on integer autocorrelations; `scripts/abelian_torus_conference.py` for abelian N). The
  Seidel matrix is [[A, B], [Bᵀ, D]] over N. **Complete for every group of odd order (p + 1)/2 at every prime
  p ≤ 53**:
  - p = 17, N = Z₃²: none.
  - p = 41, N = Z₇ ⋊ Z₃: 2 two-graphs (descendant groups 1 and 4).
  - p = 53:
    - N = Z₃ × Z₉: 1 (group 6);
    - N = Z₃³: 1 (group 3);
    - N = Z₉ ⋊ Z₃: 9 (five with asymmetric descendants);
    - N = 3^{1+2}₊: 3 (two with asymmetric descendants).
  - Cyclic N: the nonsplit family above.
  - None has the condition.
- *The conference matrix of order 86* (arXiv:2610.08893, 2026; `scripts/conf86_check.py`). Rebuilt from the
  printed data, with C² = 85I and both stated automorphisms checked. Its group C₇ ⋊ C₃ has orbits of sizes
  1, 1, 7 (six times) and 21 (twice).
  - The descendants (srg(85, 42, 20, 21)) have groups of order 21, 3 and 1. The two orbits of size 21 give
    asymmetric conference graphs; as Corollary 9.20 requires, the group is intransitive.
  - None of the ten descendants has the condition: ε ranges over 79–94 on edges and 96–108 on non-edges.
- *Square orders* (`scripts/abelian_torus_square.py`). For p = q², a character may have B̂(ψ) = 0, and then
  D = −A is not forced, so the pure searches above were not complete a priori.
  - p = 49: no solution with B̂(ψ) = 0 occurs for N = Z₂₅ or Z₅². The two-graphs are Paley(49) (from Z₂₅) and
    one with descendant group 6 (from Z₅²), as before.
  - For N cyclic of prime order m (p = 25, 81, 121), B̂(ψ) = 0 is impossible. The nontrivial characters form
    one Galois orbit, so B̂ = 0 at one of them forces Â(ψ) = ±q at all of them. Then A(0) = 0 gives
    |Σ A| = (m − 1)q > m − 1.
- *No stability* (`scripts/eps_vs_mds.py`). For each graph in the catalogues, the spread of ε (its
  distance from the condition) was compared with the frequency of singular (p + 1)/2-minors of C_T (its
  distance from MDS).
  - 29 vertices, 1000 samples: Spearman 0.18 (p-value 0.27, 40 graphs).
  - 37 vertices, 600 samples: Spearman 0.008 (p-value 0.49, 6759 graphs). The mean singular count is 16.6–16.8
    in every decile of the spread, against 16.2 for a random code. Even the graphs closest to the condition (ε
    in 10–13 and 15–19) have random-looking codes.
  - 41 vertices (Spence's catalogue), 400 samples: Spearman 0.039 (p-value 10⁻⁷, 18439 graphs). The effect is
    detectable but tiny: the mean singular count rises from 10.1 in the nearest sixth to 10.5 in the farthest,
    against 9.8 for a random code and 0 for Paley.
  - Paley is an isolated point. So a proof of S_conf cannot go through "almost the condition implies almost
    MDS". It has to be exact and algebraic.
- *The closest approaches are symmetric* (`scripts/eps_vs_aut.py`). The non-Paley graphs nearest the condition
  have non-trivial groups far more often than chance.
  - 37 vertices, where 34 of 6760 graphs are symmetric: 5 of the 7 nearest are symmetric (groups 9, 9, 9, 9
    and 2), and 13 of the nearest 50. Symmetric graphs are nearer overall (Mann–Whitney p-value 5·10⁻⁷).
  - 41 vertices, where 7152 of 18440 graphs are symmetric, mostly with |Aut| = 2: the 12 nearest are all
    symmetric (groups 2 and 6).
    - Graphs with an automorphism of order 3 are nearer than typical: median variance rank 2718 for |Aut| = 6
      and 4306 for |Aut| = 3, out of 18440.
    - Graphs whose group is a 2-group are typically farther: median rank 13958 for |Aut| = 2.
    - Among the 6874 graphs with |Aut| = 2, distance from the condition grows with the number of fixed
      vertices of the involution (median rank out of 18440):
      - 5 fixed vertices: 4742 (2274 graphs, including the nearest);
      - 9 fixed vertices: 9529 (56 graphs);
      - 13 fixed vertices: 15856 (4544 graphs).

      Paley's involutions fix exactly one vertex. Traces alone cannot explain this: under the condition,
      tr(E·P_σ) reproduces the same identity for every number of fixed vertices. The trend may also reflect how
      the catalogue was generated.
  - So the condition is approached through symmetry, though not through every kind, and not through the code
    at all (previous item). A proof would have to build automorphisms, as in the geometric regime (§3), rather
    than show that the code is MDS.
- *Transitive two-graphs* (`scripts/transitive_twographs.py`). The number of point orbits of Aut(T) equals the
  number of non-isomorphic descendants, because a descendant determines T.
  - 26 points: 4 two-graphs, with 1, 2, 4 and 8 orbits.
  - 30 points: 6 two-graphs, with 1, 4, 4, 6, 8 and 18 orbits.
  - 38 points: 191 two-graphs. 173 of them have trivial group (38 orbits) and two have 2 orbits.
  - 42 points (Spence's catalogue): 752 two-graphs. Every one has a non-trivial group (at most 28 orbits), so
    the catalogue consists of descendants of two-graphs with non-trivial automorphisms. The orbit counts are 1
    (twice), 2, 4 (×4), 6 (×4), 10 (×7), 12 (×41), 18 (×17), 24 (×348), 26 (×4) and 28 (×324).
    - The two-graph with 2 orbits (catalogue graphs #6807 and #16174) has group Z₇ ⋊ Z₃, acting with two
      regular orbits of size 21. So it lies in the nonabelian two-orbit family searched above. Its descendants
      are asymmetric and do not have the condition.
  - On 26, 30 and 38 points the only transitive two-graph is Paley. **On 42 points there is a second one**,
    the two-graph of catalogue graph #6565.
    - Its group is PSL(2, 7), of order 168, acting transitively but imprimitively on the 42 points. The point
      stabiliser is cyclic of order 4, and the element orders are 2 (21 elements), 3 (56), 4 (42) and 7 (48).
    - Its descendants have group Z₄ and do not satisfy the condition (variance rank 15533 of 18440).
    - It agrees with the results above. Each involution fixes 2 points, the stabiliser has even order,
      41 ∤ 168, every prime is at most 21, and PSL(2, 7) has no subgroup of order 42.
  - So "a transitive group forces Paley" is false, and S_conf cannot be reduced to "the condition at one point
    forces a transitive group". What survives:
    - It is a theorem that a transitive group whose order is divisible by p forces Paley: an element of order
      p fixes one point and makes that descendant a circulant.
    - When p ∤ |Aut(T)|, the action involves switchings: a G-invariant S would have constant row sum c with
      c² = p.
    - Every automorphism fixes an even number of points. With M_g a monomial lift commuting with S,
      tr(M_g|V₊) − tr(M_g|V₋) = tr(M_g S)/√p must vanish because √p ∉ Q(ζ_{2o(g)}).

**Where Conjecture S stands for conference graphs of prime order p** (1 December 2026).

Let Δ = Δ_v be a counterexample: asymmetric, with the condition, descendant of the two-graph T. Then:
- Aut(T) is intransitive (Corollary 9.20), and p ∤ |Aut(T)| (Proposition 9.22(a)).
- Either Aut(T) = 1, or v lies in a regular orbit of Aut(T).
- If Aut(T) is abelian of odd order, or cyclic, that orbit holds at most half the points. Equality holds
  exactly for the two-orbit (torus) families (Proposition 9.22(b)), which were searched completely for
  p ≤ 53.
- The code C_T is not MDS (Theorem 9.17).

What is proved is that the one mechanism known to produce asymmetric graphs with the condition (a regular
group on the two-graph) is impossible here, for every order (Theorem 9.19). What the data adds:
- generic two-graphs miss the condition by a spread that does not shrink as their codes approach MDS;
- the graphs with the smallest spread tend to be symmetric, but none is close to the condition (§9.15).

What is missing is a way to turn the five-point regularity of the condition into an automorphism or into the
MDS property. No stability argument can do it, because Paley is an isolated point in both measures.

### 9.15 How symmetry and the condition coexist, and whether Conjecture S is provable

**Symmetry gives the condition only through rank 3.** Rank 3 implies the t-vertex condition for every t. For
conference graphs of prime order nothing weaker does the job:
- A vertex-transitive graph of prime order is a circulant, and a circulant conference graph of prime order is
  Paley. So every non-Paley conference graph of prime order has an intransitive group, and its pairs fall into
  at least p(p − 1)/(2|Aut|) orbits. The condition would need ε to take one value on every edge orbit and
  another on every non-edge orbit, so all but two of these agreements are coincidences that no symmetry
  explains.
- The data shows these coincidences do not happen even approximately (`scripts/eps_vs_aut.py` and the checks
  below). On 37 vertices a non-Paley graph has the Paley value of ε on 22% of its pairs on average and on at
  most 34.5%. The graphs with the smallest spread are not the ones with the most hits: #21 (group of order 9)
  has the Paley value on only 10 of its 74 pair orbits (13.5% of pairs), and #19 (group of order 18) on 14 of
  38. So "the closest approaches are symmetric" (§9.14) should be read as "symmetric graphs miss by smaller
  amounts". No non-Paley graph approaches the condition; it is all or nothing.
- Transitivity without rank 3 is not enough either. The pseudo-Paley graph of Dickson's commutative semifield
  of order 81 (`scripts/pseudo_paley_4vc.py`) is a vertex-transitive conference graph with |Aut| = 10368, not
  rank 3. It fails the condition: ε is 73 or 80 on edges (Paley(81): 81) and 91 or 98 on non-edges (90).

**The only source of the condition outside rank 3 is binary.** The counterexample family gets the condition from
a Cayley-type algebraic identity: bent functions of degree ≤ 3 have affine second derivatives (Theorem B,
Proposition 9.10). The asymmetric graph is then a descendant of the two-graph of such a function. Both steps are
tied to characteristic 2:
- Two-graphs are ±1 objects. The asymmetric descendant needs a group acting regularly on the two-graph, and for
  conference two-graphs, whose codes live at odd primes, that is impossible in every order (Theorem 9.19).
- The standard constructions of strongly regular Cayley graphs from p-ary bent functions need f(−x) = f(x).
  For odd p this removes every odd-degree term, so the degree-3 mechanism has no direct analogue.
- At prime order the algebraic route collapses to Paley anyway: the only Paley-type partial difference set in
  Z_p is the set of squares.

So within the rigid families every known instance of the condition comes from rank-3 symmetry, and the one
known exception lives exactly where rigidity fails (the gap prime 2). Conjecture S says this is not a
coincidence. That is the core of how the two coexist.

**Is Conjecture S provable?**
- *In full it is at least as hard as Conway's problem.* The 99-graph satisfies the condition automatically
  (λ = 1, μ = 2) and is rigid at every prime (§9.12 at 7, Theorem 9.8(a) elsewhere). So Conjecture S implies it
  has a non-trivial automorphism. A 99-graph has at most 3 automorphisms (refereed; Corollary 1(b)), and an
  unrefereed 2026 preprint argues that it has none. If that is right, Conjecture S implies that no 99-graph
  exists. It likewise implies that a Moore graph of valency 57 is not asymmetric, which is open.
  Conjecture S is therefore a strictly stronger statement than these problems, not an easier route to them.
- *Its partial-quadrangle case has no mechanism.* There the condition is automatic, and Conjecture S reduces to
  "rigid at every prime implies symmetric". Rigidity alone does not imply symmetry: thousands of asymmetric
  conference graphs of prime order are rigid at every prime (§9.11). The only evidence for that case is the two
  known Moore graphs, so this part rests on analogy alone.
- *Its conference case S_conf is self-contained and probably true, but out of reach of the methods available.*
  - Every computation supports it.
  - It asks that a system of about p²/2 equations (ε constant on edges and on non-edges) have no "accidental"
    solution, that is, no solution not forced by a rank-3 group. Statements of that kind are proved only when
    an algebraic structure can be exploited, and both natural ones are blocked.
  - The code route is blocked. Near-misses have random codes. Self-duality gives exactly Castelnuovo's
    condition on quadrics (dim C*C = 2k − 1), but with one point too few (p + 1 = 2k points in PG(k − 1, p),
    where Castelnuovo needs 2k + 1), so only Ball's theorem applied to an exactly MDS code reaches Paley.
  - The symmetry route needs automorphisms built from the condition. Since no non-Paley graph comes close and
    there is no intermediate structure to bootstrap from, there is nothing to grow them from.
  - A proof would be a new characterisation of the Paley graphs of prime order by five-point regularity.
  - The extremal case (two regular orbits, Proposition 9.22) is the realistic proved target: a character-sum
    proof for all primes. It is checked exhaustively for every group at every prime p ≤ 53.

## 10. Reproduce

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
    python3 -I scripts/verify_asymmetric_4vc.py                 # Theorem 9.1: the certificate (2 s)
    python3 scripts/audit_asymmetric_4vc.py                     # independent audit, shared code, 6216 count
    python3 scripts/descendant_psi_check.py results/fourvc/g6/*.g6 results/fourvc/fourvc63_walk.g6
                                                                # Theorem 9.9 on 62 descendants
    python3 scripts/bent_degree_test.py                         # Proposition 9.10: degree is not the criterion
    python3 scripts/rigid_decode.py results/fourvc/g6/29-14-6-7.g6 29 14 29   # Theorem 9.14: column or complement
    python3 scripts/rigid_decode.py results/fourvc/g6/26-10-3-4.g6 5 2 26     # Conjecture R data (see the log)
    python3 scripts/rigid_param_table.py 1300                   # 121 parameter sets certified at every prime
    python3 scripts/aut_batch.py results/fourvc/g6/37-18-8-9.g6.gz             # 6726 of 6760 asymmetric
    python3 scripts/code_gap.py results/fourvc/g6/36-14-4-6.g6 177,178,179,180  # gap primes at 2
    python3 scripts/regular50_conference.py                     # Theorem 9.19 check: no Z5 x D5 development
    python3 scripts/regular50_all.py                            # Theorem 9.19 check: all five groups of order 50
    python3 scripts/conf86_check.py                             # order-86 conference matrix: no descendant with 4VC
    python3 scripts/pseudo_paley_4vc.py                         # transitive, not rank 3, no 4VC (81 vertices)
    python3 scripts/abelian_torus_square.py 5 5                 # p = 49, general D (also: 1 25)
    python3 scripts/eps_vs_mds.py results/fourvc/g6/37-18-8-9.g6.gz 37 600     # no stability
    python3 scripts/transitive_twographs.py results/fourvc/g6/37-18-8-9.g6.gz  # 38 points: only Paley transitive
    python3 scripts/transitive_twographs.py results/fourvc/g6/41-20-9-10-all.g6.gz  # 42 points: also PSL(2,7)
    python3 scripts/eps_vs_aut.py results/fourvc/g6/37-18-8-9.g6.gz            # closest approaches are symmetric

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
Combin. 25 (2004); Mendelsohn, J. Geom. 2 (1972); Paolini, Proc. AMS 146 (2018); Peeters, J. Combin.
Theory Ser. A 69 (1995); Wilbrink–Brouwer, Indag. Math. 45 (1983); Shpectorov–Zhao, arXiv 2025
(srg(85,14,3,2) does not exist); Polujan–Pott,
*Cubic bent functions outside the completed Maiorana–McFarland class*, Des. Codes Cryptogr. 88
(2020), arXiv 1908.11271; Carlet, *Boolean Functions for Cryptography and Coding Theory* (2021);
Brouwer–van Eijl, J. Algebraic Combin. 1 (1992).
