# Asymmetry in strongly regular graphs: one principle, five coordinates

Notes of 29 November 2026. LAWS.md (Parts I and II) collects the findings of the census; this file
asks whether they are separate phenomena or faces of one thing, and proves what can be proved.
Every statement is labelled **proved**, **observed** (true in every case computed, with counts) or
**heuristic** (an argument, not a proof). Scripts and tables are listed in section 10.

## 0. Question and answer

Five phenomena were found:

1. asymmetry does not need a symmetric parent;
2. counts at pairs of vertices detect asymmetry, counts at single vertices may not;
3. the p-rank and the automorphism group are correlated;
4. near-symmetries are rare and expensive (the Erdős–Rényi asymmetry equals the vertex-swap cost);
5. some structures seem to prevent asymmetry.

**Answer.** They are one phenomenon seen in five coordinate systems. Strong regularity is a system of
local equations on the C(n,2) adjacency bits, and its set of solutions behaves *generically* with
respect to the action of the symmetric group: the solutions fixed by a permutation σ form a set of
the size one would predict from the number of free bits σ leaves (section 2); the local quantities
that the equations do not fix vary freely, while a precise list of quantities is conserved
(section 3); and the arithmetic of the eigenspaces is generic unless something forces it not to be
(section 4). An automorphism is a coincidence between a solution and its image. Asymmetry is the
absence of coincidences, which is the generic state. Each phenomenon measures genericity in one
coordinate, and the exact relations between the coordinates are identities, proved below:

| phenomenon | coordinate | exact statement behind it | status |
|---|---|---|---|
| 1. no parent needed | moduli: the set of labelled graphs with given parameters | fixed loci have the expected size (dimension law) | observed in 10 complete families |
| 2. pairs beat vertices | local statistics | conservation laws fix the amount of irregularity; vertex counts are a low-entropy projection | proved (T13, T14) |
| 3. rank versus symmetry | arithmetic of the eigenlattices | p-ranks = discriminant group of the eigenlattice; symmetry forces discriminant loss on isotypic grounds | proved (T15–T17) |
| 4. rigidity | metric: trades | trade sizes are quantised; a returning trade is a coincidence of probability about 1/(number of classes) | proved (T2, T3) and heuristic |
| 5. obstructions | each of the above | symmetry is forced exactly where genericity fails in one coordinate | proved in the listed cases |

So asymmetry is not the consequence of a particular structural arrangement, and not of an
incompatibility between structures. It is what remains when no mechanism forces a coincidence. But
"absence of a mechanism" has positive content, made precise in section 7: an asymmetric strongly
regular graph spreads a fixed amount of local irregularity with no invariant arrangement, has (in
almost all cases) the generic arithmetic of its eigenlattices, and is not a cover of any smaller
structure.

## 1. Setting

Fix feasible parameters (n,k,λ,μ) with eigenvalues k > r > s and multiplicities m_r, m_s. Let 𝓕 be
the set of *labelled* strongly regular graphs on {1,…,n} with these parameters, N = |𝓕|. The
symmetric group S_n acts on 𝓕; orbits are isomorphism classes, the stabiliser of G is Aut(G), and
G is asymmetric exactly when its orbit is regular. Burnside's lemma gives, for a complete
catalogue, N = n!·Σ_G 1/|Aut G| and, for any permutation σ,

    F(σ) := #{G ∈ 𝓕 : σ ∈ Aut G} = Σ_G a_G(σ)/|Aut G| · |C_S_n(σ)|,

where a_G(σ) counts elements of Aut G conjugate to σ in S_n. Both are exact.

## 2. Moduli coordinate: the equivariant dimension law

For σ of prime order q with c cycles of length q and f fixed points, let
o(σ) = f(f−1)/2 + fc + q·c(c−1)/2 + c(q−1)/2 be the number of orbits of σ on vertex pairs: the
number of free bits of an arbitrary σ-invariant graph. For arbitrary graphs log₂F(σ)/log₂N equals
o(σ)/C(n,2) trivially. For strongly regular graphs there is no reason for this, yet:

**Observation (dimension law).** In all ten complete families of the catalogue (25 to 64 vertices),
for every prime order type σ that occurs,

    log₂ F(σ) ≈ (o(σ)/C(n,2)) · log₂ N.

| family | log₂N | q = 3, few fixed points | q = 5 | q = 7 | fixed-point-free involutions |
|---|---|---|---|---|---|
| (25,12,5,6) | 86.1 | 0.339 / 0.333 | 0.161 / 0.200 | | |
| (26,10,3,4) | 90.0 | 0.334 / 0.335 | 0.180 / 0.200 | | |
| (28,12,6,4) | 92.0 | 0.340 / 0.333 | 0.193 / 0.206 | 0.141 / 0.143 | |
| (29,14,6,7) | 107.5 | 0.351 / 0.350 | | 0.136 / 0.143 | |
| (35,18,9,9) | 144.4 | 0.343 / 0.335 | 0.204 / 0.200 | 0.142 / 0.143 | |
| (36,14,4,6) | 144.2 | 0.336 / 0.333 | | 0.142 / 0.143 | 0.515 / 0.500 |
| (36,15,6,6) | 152.9 | 0.327 / 0.333 | 0.208 / 0.200 | | 0.493 / 0.500 |
| (40,12,2,4) | 161.0 | 0.338 / 0.333 | 0.196 / 0.200 | | 0.489 / 0.500 |
| (45,12,3,3) | 190.9 | 0.332 / 0.333 | 0.201 / 0.200 | | |
| (64,18,2,6) | 300.6 | 0.336 / 0.333 | 0.184 / 0.202 | | 0.514 / 0.500 |

Each cell is log₂F/log₂N against o/C(n,2). Involutions with many fixed points fall below the
prediction (for example 0.588 against 0.659 for 16 fixed points at 28 vertices); every row is in
`results/theory/fixedlocus_FAMILY.csv`.

**Reading (heuristic).** The law is what one gets if the equations of strong regularity are spread
uniformly over the pair orbits of every σ: a σ-invariant graph has o(σ) free bits and has to satisfy
the equations of o(σ) orbits, so the proportion of solutions is the same as for all graphs. It is the
analogue of the dimension count for curves. By Cornalba's parameter count the curves with an
automorphism of prime order q, quotient genus h and b branch points form a locus of dimension
3h − 3 + b, and Riemann–Hurwitz turns this into about 1/q of 3g − 3 when b is small. It is also the
analogue of the mass formulas for lattices and codes, where the weighted count Σ 1/|Aut| is dominated
by objects without symmetry.

**Prior work and a second family.** The closest argument in the literature is Cameron's: he counted
the Latin squares and Steiner triple systems fixed by a permutation through its orbits, deduced that
almost all strongly regular graphs with least eigenvalue ≥ −3 are asymmetric, and asked whether this
holds without the restriction on the eigenvalue (manuscript of about 1980, arXiv 1507.02190; see also
"Random strongly regular graphs?", Discrete Math. 273 (2003)). The dimension law is an empirical,
quantitative answer for the catalogue families. A test outside strongly regular graphs uses the
published counts of Steiner triple systems of order 19 by automorphism type (Colbourn et al. 2010),
with the 3-subsets as coordinates:

| type | observed log₂F/log₂N | orbit prediction |
|---|---|---|
| order 3, one fixed point | 0.356 | 0.337 |
| order 3, seven fixed points | 0.328 | 0.360 |
| involution, one fixed point | 0.377 | 0.505 |
| involution, three fixed points | 0.457 | 0.513 |
| involution, seven fixed points | 0.476 | 0.540 |

(F is estimated assuming each listed class has a group of order 2 or 3; on a log scale larger groups
change little.) Elements of order 3 follow the law; involutions fall far below it, much further than
in strongly regular graphs. The reason is the one given below. A fixed point of an involution of a
Steiner triple system forces every block through it to be {f, x, σx}, a large forced structure that the
orbit count does not see. So the law is not universal. What holds in both settings is that symmetric
loci shrink below the orbit count by the structure their fixed points force.

**Why fixed points cost more (proved).** If σ fixes x, then N(x) is a union of σ-orbits, so
|N(x) ∩ Fix σ| ≡ k (mod q); if σ fixes x and y, then |N(x) ∩ N(y) ∩ Fix σ| ≡ λ or μ (mod q). The
graph induced on the fixed points is therefore subject to congruences that the orbit count does not
see, one per fixed vertex and one per pair of fixed vertices. Together with Spencer's small-support
bound (T5: a permutation moving at most D points mismatches at least 2D pairs), this is why the
law fails near the identity, where F(σ) = 0.

**Consequences.**

* *Phenomenon 1 explained.* Symmetric graphs form a thin locus of predictable size inside 𝓕, and
  asymmetric graphs are the bulk. Nothing in the law refers to how a graph was constructed, so no
  parent is needed; a symmetric parent is one of several ways of landing on the thin locus or near
  it, and T6 says exactly when its descendants leave it.
* *A threshold for asymmetry (heuristic).* The expected number of automorphisms of type σ of a random
  member of 𝓕 is |σ^{S_n}|·F(σ)/N ≈ |σ^{S_n}|·N^{o(σ)/C(n,2) − 1}. Asymmetric members dominate when
  log₂N exceeds max_σ log₂|σ^{S_n}|/(1 − o(σ)/C(n,2)) over the types that can occur. For
  involutions this threshold is about 2·log₂|σ^{S_n}|. At (25,12,5,6) it is 77 to 86 bits against
  log₂N = 86.1: the family sits on the threshold, and 2 of its 15 graphs are asymmetric. At
  (36,15,6,6) the threshold is 135 bits for fixed-point-free involutions but 146 to 152 bits for
  involutions with 2 or 4 fixed points, right at log₂N = 152.9; accordingly 21% of the graphs have a
  non-trivial group, almost always of order 2, and 79% are asymmetric.
  The spectral window (T11, section 7) also opens at 25: both conditions first hold at the same
  order.

## 3. Local coordinate: conserved irregularity

Write N(x₁,…,x_t) for the number of common neighbours of the vertices x₁,…,x_t.

**T13 (conservation laws). Proved.** For every strongly regular graph and all m, t ≥ 1,

    Σ over t-tuples (x₁,…,x_t) of N(x₁,…,x_t)^m  =  Σ over m-tuples (w₁,…,w_m) of N(w₁,…,w_m)^t ,

and both sides depend only on the parameters as soon as min(m,t) ≤ 2. In particular

    Σ_{x,y,z} N(x,y,z)²  =  Σ_{w,w′} (A²)_{ww′}³  =  n(k³ + kλ³ + (n−k−1)μ³).

*Proof.* N(x₁,…,x_t) = Σ_w Π_i A_{x_i w}. Raise to the m-th power, expand the m sums over w and
exchange the order of summation. For m ≤ 2 the right-hand side involves only N(w) = k and
N(w,w′) ∈ {k, λ, μ}, whose frequencies are fixed. ∎

**T14 (the amount of irregularity is a function of one integer). Proved.** Classify ordered triples
of distinct vertices by the number e ∈ {0,1,2,3} of edges among them, and let V(G) be the sum over
the four classes of the squared deviations of N(x,y,z) from the class mean. Then

    V(G) = C − Σ_e (α_e + β_e·K₄(G))² / n_e ,

a concave quadratic in the number K₄(G) of 4-cliques, with constants depending only on the
parameters (n_e is the number of triples in class e).

*Proof.* By T13 the sum of N² over all ordered triples is fixed, and degenerate triples contribute
fixed amounts. The class sums S_e = Σ N(x,y,z) count induced 4-vertex configurations, and in a
strongly regular graph every such count is affine in K₄. Finally V = Σ_e Σ N² − Σ_e S_e²/n_e. ∎

Checked exactly (residual below 10⁻¹⁰) on all graphs of (25,12,5,6), (26,10,3,4), (29,14,6,7),
(36,14,4,6) and (40,12,2,4).

Consequences.

* **Symmetry is not regularity.** Graphs with the same K₄ count have exactly the same triple
  irregularity, whatever their groups. In (36,14,4,6) all K₄-free graphs have V = 20,160, with groups
  of order 4, 16, 24, 32, 48, 64 and 12,096. In (25,12,5,6) the asymmetric graphs (K₄ = 89) have
  V = 5,156 and Paley(25), with 600 automorphisms, has V = 5,280, near the maximum of the quadratic.
  A symmetric graph arranges a conserved amount of irregularity invariantly; an asymmetric one
  arranges the same amount without invariance. This is why the size of the 4-vertex defect does not
  correlate with |Aut| (LAWS.md section 9).
* **Krein parameters measure the same irregularity in spectral form.** With x̂ = E_r e_x and
  M₃ = Σ_x x̂⊗x̂⊗x̂, tr((E_r∘E_r)E_r) = Σ_{x,y} ⟨x̂,ŷ⟩³ gives q^r_rr = (n/m_r)·‖M₃‖². Each triple
  count N(x,y,z) is an affine function of M₃(x̂,ŷ,ẑ) within a class. So q^r_rr = 0 forces V = 0,
  hence the 4-vertex condition (Cameron, Goethals and Seidel), and the vertices then form a spherical
  3-design. The design strength of the eigenspace configuration is the local coordinate's notion of
  extra regularity.
* **Phenomenon 2 explained: detection is entropy.** By T7 every vertex-rooted 4-vertex count is
  affine in κ(x), the number of K₄ at x, and κ takes few values: at most 12 distinct values in
  any catalogue graph (median 3 to 9 per family) against 25 to 64 vertices. By pigeonhole, vertex counts at level 4 cannot individualise the vertices of
  *any* graph with more vertices than κ has values. Their failure in 2,537 asymmetric graphs says
  nothing about asymmetry. Pair counts give each vertex the multiset of n − 1 values ε(x,·), a
  statistic with enough room to fingerprint the arrangement. It does so in all 310,852 asymmetric
  graphs examined. A low-entropy projection can collapse by arithmetic accident (no Pasch
  configurations, no K₄) without the arrangement becoming invariant.

## 4. Arithmetic coordinate: the rank law is the arithmetic of the eigenlattice

**T15 (Smith group). Proved.** Let X = A − sI and Λ′ = Z^n ∩ 1^⊥. Then X maps Λ′ to itself,
X² = (r − s)X on Λ′, and the torsion subgroup of Λ′/XΛ′ is annihilated by r − s. If r − s is
squarefree,

    torsion(Λ′/XΛ′)  ≅  ⊕_{p | r−s} (Z/p)^{e_p},     e_p = m_r − ρ_p,

where ρ_p is the rank of X on Λ′ over GF(p). So for squarefree r − s the p-ranks for p | r − s are a
complete invariant of the Smith group, and p^{e_p} is the p-part of the determinant of the lattice
spanned by the vertex vectors of the r-eigenspace (scaled to be integral).

*Proof.* X is symmetric and X1 = (k − s)1, so X preserves 1^⊥. From A² = (k−μ)I + (λ−μ)A + μJ and
rs = μ − k one gets X² = (r − s)X + μJ, and J vanishes on 1^⊥. For y ∈ Λ′ put z = (r − s)y − Xy; then
Xz = 0. If Xw ∈ ker X then (r − s)Xw = X²w = 0, so XΛ′ ∩ ker X = 0. Now let my ∈ XΛ′. Then
mz = (r − s)my − X(my) lies in XΛ′ (because X(XΛ′) = (r − s)XΛ′) and in ker X, so mz = 0, z = 0 and
(r − s)y = Xy ∈ XΛ′. If r − s is squarefree, a finite Z/(r−s)-module is a sum of elementary abelian
p-groups. The number of invariant factors of X|Λ′ divisible by p is its rational rank minus its
p-rank, and the rational rank is m_r because X = (r − s)E_r on 1^⊥. ∎

The graph's p-rank, as used in LAWS.md, is ρ_p or ρ_p + 1 (the all-ones direction). The Smith normal
forms confirm T15 on all 25 graphs of (25,12,5,6) and (26,10,3,4): apart from the factor from the
all-ones direction, every nontrivial invariant factor is 5, and their number is the 5-rank
deficiency. The determinant of the eigenlattice is 3·5^(1+d) on 25 vertices and 5^(1+d) on
26 vertices, with d the deficiency and the 5-free part constant. With r − s = 6 the same holds at
both primes. In (36,15,6,6) the only invariant factors above 1 are 2, 6 and one factor from the
all-ones direction, and their numbers reproduce the 2-rank and 3-rank exactly. The graph with 51,840
automorphisms (2-rank 7) has nine factors divisible by 2, one with 32 automorphisms (2-rank 10) has
six, and an asymmetric graph of 2-rank 16 has none.

So the rank law of LAWS.md (O5) is a statement about the discriminant group of the eigenlattice
E_r ∩ Z^n, equivalently about how far the lattice spanned by the projected vertices is from being
integral. Low p-rank means a large p-part of that lattice's determinant. After scaling by 1/√p a
large part of the lattice becomes integral, so the graph lives in a finer arithmetic structure:
root lattices and finite classical geometries for the most symmetric graphs. At the bottom this is
Peeters' theorem (1995): minimal p-rank characterises the classical graphs. It covers the symplectic
and orthogonal graphs over GF(2), the G₂(2) graph (36,14,4,6) by 2-rank 8 (in our table: the single
rank-8 graph, |Aut| = 12,096), and the two GQ(3,3) graphs on 40 vertices (our rank-10 graph has
|Aut| = 51,840). Hamada's conjecture is the analogue for designs; its "only if" part fails
(Jungnickel and Tonchev 2009). Max rank is the
generic case, and that is where almost all asymmetric graphs sit.

**T16 (symmetry forces rank loss). Proved.** Let H ≤ Aut(G) have order prime to p, where p | r − s.
For each complex irreducible character χ of H let m_χ(E_θ) be its multiplicity in the eigenspace E_θ.
Then

    rank_p(A − rI)  ≤  1 + Σ_χ χ(1) · min( m_χ(E_r), m_χ(E_s) ).

The multiplicities are computable from fixed points alone: for h ∈ H with f fixed points and
a = #{x : h(x) ~ x}, tr(h|E_r) = (a − k − s(f − 1))/(r − s) and tr(h|E_s) = f − 1 − tr(h|E_r).

*Proof.* A − rI ≡ A − sI (mod p) kills the reductions L_r, L_s of the lattices E_r ∩ Z^n and
E_s ∩ Z^n, which have dimensions m_r and m_s. Hence rank_p(A − rI) ≤ n − dim(L_r + L_s) =
1 + dim(L_r ∩ L_s). (The weaker bound 1 + min(m_r, m_s) is Brouwer and van Eijl's, 1992; the
isotypic refinement is the new part.) Since p ∤ |H|, L_r ⊗ F̄_p and L_s ⊗ F̄_p are semisimple F̄_pH-modules whose
Brauer characters are the ordinary characters of E_r and E_s, so the χ-isotypic parts have
dimensions χ(1)m_χ. An intersection of two modules lies isotypic part by isotypic part in both. ∎

Tested against the actual rank of every symmetric graph in the families with integral eigenvalues,
using all cyclic p′-subgroups and, where the group is small enough to list, the full group and its
vertex stabilisers (`scripts/rankchar.py`, `results/theory/rankchar_*.csv`):

* the bound is never violated;
* it is exact for the four rank-11 graphs of (25,12,5,6), whose loss of one is forced by an
  automorphism of order 3; for graph 2 of (26,10,3,4); and for half of the graphs below maximal rank
  in (50,21,8,9), where it forces 62 to 80% of their deficiency;
* it is silent for most graphs when p = 2 or 3: their groups are 2-groups or 3-groups (T16 needs
  p ∤ |H|), or the multiplicities happen to be ordered. Most rank loss at p = 2 is therefore arithmetic
  in the sense of T15, not representation-theoretic. A modular version of T16 for p | |H| is open.

The mechanism is the same as in the decomposition theory of self-dual codes with an automorphism
(Huffman, Yorgov). A symmetry splits each eigenspace into isotypic pieces, and pieces of different
type cannot coincide modulo p. Maximal rank needs the two eigenspaces to coincide mod p as much as
their dimensions allow, which a group with unevenly distributed characters forbids.

**T17 (a local–global coupling). Observed on all 25 graphs; mechanism identified.** For
(25,12,5,6) and (26,10,3,4), A² ≡ A (mod 2), so GF(2)^n = ker A ⊕ W with W = im A of dimension 12,
and the edge-count form q(x) = Σ_{i<j} A_ij x_i x_j restricts to a nondegenerate quadratic form on W.
Its Arf invariant satisfies

    Arf(q|W) ≡ d + c (mod 2),     d = 5-rank deficiency,  c = 0 for n = 25,  c = 1 for n = 26.

On 25 vertices: deficiency 0, 1, 3 give Arf 0, 1, 1. On 26: deficiency 0, 1, 3 give 1, 0, 0. The
mechanism is the determinant. By T15 the eigenlattice has determinant c′·5^(1+d) with c′ fixed. Since
5 ≡ 5 (mod 8) is not a square in Z₂, the 2-adic square class of the determinant flips with the
parity of d, and for an even 2-adic form that class is the Arf invariant. So two invariants at
different primes are locked together by one global integer, as in the product formula for
quadratic forms. Making the identification of q|W with the 2-adic part of the lattice explicit
would turn T17 into a theorem.

The Arf invariant is constant on each parent two-graph (0 on T26.1 and T26.2, 1 on T26.3 and T26.4)
and is preserved by all 82 sixteen-pair trades on 25 vertices. On 26 vertices it is again constant
on parent two-graphs, with the values exchanged, and every sixteen-pair trade there preserves it.
This explains why the trade graph on 25 vertices falls into components. It does not explain the bipartition inside a component, which
complementation reverses. That second Z/2 is invisible to every subgraph count on at most five
vertices: the edge histograms of all 5-sets are identical for the two sides and palindromic. It
remains unexplained.

## 5. Metric coordinate: trades and rigidity

The proved part is in LAWS.md: a near-symmetry is a trade that returns a graph to a copy of itself
(T2). Trades exchange the two eigenvalue types and have size (r − s)²Σ sin²θ_i. Rank-2 trades are
set swaps of quantised size (r − s)² − (2α − λ + μ)² (T3), and in 8 of 11 catalogue parameter sets,
and in (57,24,11,9) and (64,21,8,6), none is smaller than a vertex swap (T3′).

What remains is to explain why returning trades of higher rank are rare. Genericity gives a
quantitative answer (heuristic). If the target of a small trade from G is a random member of 𝓕,
weighted by labelled mass n!/|Aut H|, the expected number of small trades that return to G's own
class is about (number of small trades from G) × (mass fraction of G's class). Using the complete
trade spectra:

| family | classes | class pairs joined by a trade below the vertex swap | returning, expected | returning, observed |
|---|---|---|---|---|
| (25,12,5,6) | 15 | 14 | 1.5 | 0 |
| (26,10,3,4) | 10 | 7 | 1.2 | 1 (the asymmetric graph) |
| (29,14,6,7) | 41 | 5 | 0.1 | 2 (graphs 28 and 29, both with an automorphism of order 3) |

* On 26 vertices the hidden near-symmetry of the asymmetric graph is the coincidence one should
  expect in a family of only 10 classes.
* On 29 vertices the two returning trades are far more than chance allows, and both have a reason.
  They occur in graphs with an automorphism of order 3, and each trade is invariant under it.
  Symmetry produces near-symmetries; genericity does not.
* On 25 vertices none is observed against 1.5 expected. Returns are forbidden by the bipartition of
  section 4.
* In a family with thousands of classes the expected number is far below 1. That is the regime of
  the census: every asymmetric graph checked so far is swap-tight. This covers all of
  (35,18,9,9) (2,240) and (36,15,6,6) (25,634), the asymmetric (64,18,2,6) graph, 400 random
  anti-Pasch Steiner triple graphs of order 19 and one Latin square graph of order 8. A(G) equals
  the vertex-swap cost D in all of them.

So rigidity is generic too: an asymmetric graph is as far from symmetric as its parameters allow
because nothing brings a copy of itself close.

## 6. What forces symmetry

Each obstruction found is a failure of genericity in one coordinate:

| coordinate | obstruction | status |
|---|---|---|
| spectral | s = −2 or r = 1: Seidel's classification, all graphs known and symmetric (T11 below) | proved |
| moduli | the family is too small: log₂N below the threshold of section 2 (all parameter sets below 25 vertices, (28,12,6,4)) | observed |
| local | extra conserved quantities: λ ≤ 1 fixes every ε; q^r_rr = 0 makes the eigenspace configuration a 3-design and fixes all triple counts; the 4-vertex condition | proved: these imply δ = 0. Symmetry is proved for least eigenvalue −3 up to finitely many parameter sets (LAWS.md section 8) and observed in the catalogue |
| arithmetic | minimal p-rank: the graph is a configuration in a small finite geometry or lattice (Peeters 1995); a large p′-group forces rank loss (T16) | proved in the cited cases |
| inheritance | a parent two-graph whose group has no regular orbit on points (T6) | proved |

The list explains the earlier observation that "certain structural properties prevent asymmetry".
Each property is extra regularity or smallness in one coordinate, and each removes the room in which
generic arrangements live.

## 7. What an asymmetric strongly regular graph has, and what it lacks

**T11 (spectral window). Proved.** An asymmetric strongly regular graph has r ≥ 2 and s ≤ −3, hence

    n ≥ (√(−rs) + √((r+1)(−s−1)))² + 1 ≥ 25.

(LAWS.md section 10.) Asymmetric graphs exist at the first two parameter sets the window allows,
(25,12,5,6) and (26,10,3,4). These are also the first parameter sets that clear the moduli
threshold of section 2.

**It has:**

* eigenvalues in the window (proved);
* pair counts that vary, δ ≠ 0. This is proved for least eigenvalue −3 and its complements, up to
  finitely many parameter sets, and observed in all 310,852 asymmetric graphs examined. In the
  language of section 3, the conserved irregularity cannot be concentrated in the class means;
* a non-invariant arrangement of that irregularity: the refinement of pair counts separates every
  vertex, at the first level where the data can do so (observed, all 310,852);
* outside small families, the generic arithmetic of its eigenlattices: no asymmetric graph occurs at
  the lowest p-ranks of its family (observed in every family; the largest gap is 4 below the
  maximum).

**It lacks a quotient.** A symmetric graph with an automorphism σ is a cover of its orbit matrix: an
equitable partition into σ-orbits whose quotient matrix has spectrum inside {k, r, s}. The
character constraints of T16 and the congruences of section 2 apply to it. An asymmetric graph is
not a cover of anything. This is the honest positive answer to "what is asymmetry". It is the
absence of every quotient structure, the combinatorial analogue of a curve that is not a Galois
cover of another curve, or a lattice whose only automorphisms are ±1. As in those settings, the
absence is the generic state, and its measurable shadows are the coordinates above.

**Necessary conditions, independent of construction, parameters and history:**

1. the spectral window, T11 (proved);
2. a family large enough to hold generic members (heuristic threshold, section 2);
3. non-vanishing pair irregularity (proved for least eigenvalue −3; observed generally);
4. no parent with too much symmetry, if the graph is a descendant or section of a two-graph (T6,
   proved).

Nothing else found is necessary. A symmetric parent is not needed, varying vertex counts are not
needed, and maximal p-rank is not needed: asymmetric graphs occur up to 4 below the maximum.

## 8. The same mechanisms elsewhere, and what transfers

In several fields an object with rigid internal structure is still, generically, without symmetry.
Each field has a way of measuring this and a way of controlling it. The table records what was
transferred here and what remains analogy.

| field | rigid objects, generically asymmetric | how asymmetry is quantified or controlled | transferred here |
|---|---|---|---|
| algebraic curves | curves of genus g ≥ 3 have trivial automorphism group generically (Baily 1961); every genus-2 curve has the hyperelliptic involution | curves with an automorphism of prime order, quotient genus h and b branch points form a locus of dimension 3h − 3 + b (Cornalba 1987); with Riemann–Hurwitz this is about 1/q of 3g − 3 for small b, and the hyperelliptic locus (codimension g − 2) is the largest | the dimension law of section 2 is the same count, with orbits on pairs in place of the quotient curve; small families play the role of genus 2 |
| lattices | weighted by mass, almost all unimodular lattices of large rank have automorphism group {±1} (Etsuko Bannai 1990); one with trivial group exists exactly in dimensions above 28 | Smith–Minkowski–Siegel mass Σ 1/\|Aut L\| over a genus | Burnside's Σ 1/\|Aut G\| is the mass of a parameter family; T15 makes the rank law a statement about the genus (discriminant) of the eigenlattice; T17 is a product-formula coupling between primes |
| self-dual codes | almost all self-dual codes are rigid (Oral and Phelps 1992); mass formula of Pless and MacWilliams–Sloane–Thompson | Huffman–Yorgov decomposition: an automorphism of prime order splits a code into fixed and isotypic parts with self-duality conditions on each | T16 is the same decomposition applied to the two eigenspace codes |
| designs and Latin squares | almost all Steiner triple systems are asymmetric (Babai 1980); the proportion of Latin squares with a non-trivial autoparatopism is at most n^(−3n²/8+o(n²)) (McKay and Wanless 2005) | counting arguments; trades between designs with the same parameters | trades (T2, T3) are the strongly regular analogue of design trades; the anti-Pasch systems are trade-free in the smallest size |
| spherical codes and designs | tight spherical designs are unique and highly symmetric (Delsarte, Goethals, Seidel; Bannai, Damerell) | design strength: vanishing moments | q^r_rr = (n/m_r)‖M₃‖² (section 3): Krein tightness is design strength 3, an extra conservation law that forces regularity |
| dynamics | a C¹-generic diffeomorphism has trivial centraliser (Bonatti, Crovisier, Wilkinson 2009) | Baire genericity; symmetry is a closed condition of positive codimension | analogy only: genericity as the source of rigidity |
| random integer matrices | cokernels of random matrices follow Cohen–Lenstra-type laws in which a group occurs roughly inversely to its number of automorphisms (Wood 2017 for sandpile groups, with a weight that also counts pairings) | probability of a given group | analogy: T15 shows the Smith group of A − sI is the arithmetic invariant behind the p-ranks; its distribution over a parameter family is untested |

What does not transfer: those fields work with continuous moduli or with probability on infinite
families, and a single parameter family of strongly regular graphs is finite. The dimension law is
therefore an observation, not a theorem, and the threshold of section 2 is a heuristic. What does
transfer exactly is the algebra: isotypic decomposition (T16), the arithmetic of the discriminant
(T15, T17) and conservation laws for moments (T13, T14).


## 9. Open problems, stated precisely

1. **Prove a one-sided dimension law.** Show log₂F(σ) ≤ (o(σ)/C(n,2) + ε)·log₂N for prime-order σ
   with few fixed points, for some class of parameter sets; or find the structure (orbit matrices)
   that makes the law hold.
2. **Modular T16.** Bound the p-rank when p divides the order of the symmetry, above all for
   involutions at p = 2, where most of the observed rank loss lies.
3. **Make T17 a theorem.** Identify the Arf invariant of q on im A with the 2-adic invariant of the
   eigenlattice, then derive the coupling from the oddity formula for all parameter sets with A²
   idempotent mod 2. Find the second Z/2 that makes the trade graph on 25 vertices bipartite. It is
   invisible to all subgraph counts on at most five vertices.
4. **An asymmetric graph with δ = 0?** A strongly regular graph satisfying the 4-vertex condition
   with trivial group would break the pair-rooted law in general. The smallest known group among
   such graphs is 4. The candidates of T12 (λ ≤ 1, Krein-tight) are the Moore graph of valency 57 and
   the (99,14,1,2) graph.
5. **Predict the asymmetric fraction.** Turn the threshold of section 2 into a formula for the
   proportion of asymmetric graphs in terms of log₂N and the conjugacy class sizes, and test it on
   (37,18,8,9) once that family is complete.

## 10. Reproduce

    python3 scripts/fixedlocus.py 36-15-6-6        # dimension law: F(sigma) for every prime type
    python3 scripts/rankchar.py 25-12-5-6          # T16 bound against the actual p-rank
    python3 scripts/arf.py 25-12-5-6               # T17: Arf invariant of q on im A (mod 2)
    python3 -c "import sys; sys.path.insert(0,'scripts'); import snf; print(snf.smith([[2,1],[1,2]]))"
                                                   # Smith normal form helper used for T15
    python3 scripts/levels_tables.py               # data behind T14 and section 3

Helpers: `scripts/autgroup.py` (generators and elements of Aut(G) via dreadnaut),
`scripts/chartable.py` (character tables of small permutation groups, Burnside–Dixon).
Results: `results/theory/fixedlocus_*.csv`, `results/theory/rankchar_*.csv`.

## Sources

* W. L. Baily, On the automorphism group of a generic curve of genus > 2, J. Math. Kyoto Univ. 1 (1961/62) 101–108.
* M. Cornalba, On the locus of curves with automorphisms, Ann. Mat. Pura Appl. 149 (1987) 135–151.
* E. Bannai, Positive definite unimodular lattices with trivial automorphism groups, Mem. Amer. Math. Soc. 85 (1990), no. 429.
* H. Oral, K. T. Phelps, Almost all self-dual codes are rigid, J. Combin. Theory Ser. A 60 (1992) 264–276.
* L. Babai, Almost all Steiner triple systems are asymmetric, Ann. Discrete Math. 7 (1980) 37–39.
* B. D. McKay, I. M. Wanless, On the number of Latin squares, Ann. Comb. 9 (2005) 335–344.
* P. J. Cameron, Asymmetric Latin squares, Steiner triple systems, and edge-parallelisms, arXiv:1507.02190; Random strongly regular graphs?, Discrete Math. 273 (2003) 103–114.
* C. J. Colbourn et al., Properties of the Steiner triple systems of order 19, Electron. J. Combin. 17 (2010) R98.
* C. Bonatti, S. Crovisier, A. Wilkinson, The C¹ generic diffeomorphism has trivial centralizer, Publ. Math. IHÉS 109 (2009) 185–244.
* M. M. Wood, The distribution of sandpile groups of random graphs, J. Amer. Math. Soc. 30 (2017) 915–958.
* A. E. Brouwer, C. A. van Eijl, On the p-rank of the adjacency matrices of strongly regular graphs, J. Algebraic Combin. 1 (1992) 329–346.
* R. Peeters, Uniqueness of strongly regular graphs having minimal p-rank, Linear Algebra Appl. 226–228 (1995) 9–31.
* D. Jungnickel, V. D. Tonchev, Polarities, quasi-symmetric designs, and Hamada's conjecture, Des. Codes Cryptogr. 51 (2009) 131–140.
* P. J. Cameron, J. M. Goethals, J. J. Seidel, Strongly regular graphs having strongly regular subconstituents, J. Algebra 55 (1978) 257–280.
* P. Delsarte, J. M. Goethals, J. J. Seidel, Spherical codes and designs, Geom. Dedicata 6 (1977) 363–388.
* W. C. Huffman, Automorphisms of codes with applications to extremal doubly even codes of length 48, IEEE Trans. Inform. Theory 28 (1982) 511–521; V. Y. Yorgov, A method for constructing inequivalent self-dual codes with applications to length 56, IEEE Trans. Inform. Theory 33 (1987) 77–82.

---

# Part III. Switching classes: where the theory becomes exact

Added 29 November 2026, after refereeing an independent package (REVIEW_switching_package.md). That
package proves extremal asymmetry for generic *switchings* of conference and Hadamard matrices. Its
mechanism lives in switching classes, and switching classes are linear: a class is an affine space
over F₂ on which relabelling acts through signed permutations. In that setting the principle of
Part I becomes a set of theorems, and comparing with the strongly regular members shows exactly what
is special about them.

Notation. Ω is a two-graph on n points with Seidel matrix S (zero diagonal, ±1 off it). Its
switching class consists of the 2^{n−1} graphs with Seidel matrices D_s S D_s, s ∈ {±1}^n modulo ±1.
Γ = Aut(Ω) ≤ S_n is the group of permutations preserving the class. For p ∈ S_n, c(p) is its number
of cycles on points, fixed points included.

**S1 (the dimension law is exact in a switching class). Proved.** A member is fixed by p only if
p ∈ Γ. For p ∈ Γ there is a sign vector u, unique up to ±1, with S_{p(i)p(j)}S_ij = u_i u_j. The
members fixed by p are then exactly the s with s_{p(i)} = u_i s_i (or with −u), a solution set of
2^{c(p)} sign vectors or none. Hence the number of members fixed by p is 0, 2^{c(p)−1} or 2^{c(p)},
out of 2^{n−1}:

    log₂(members fixed by p) / log₂(members) = (c(p) − 1)/(n − 1)   (or c(p)/(n − 1)).

*Proof.* D_s S D_s is fixed by p iff s_{p(i)} s_{p(j)} S_{p(i)p(j)} = s_i s_j S_ij for all i ≠ j, that
is, iff S_{p(i)p(j)}S_ij = u_i u_j with u_i = s_i s_{p(i)}. This makes p preserve the class, and it
determines u up to sign. Around a cycle of p the equations s_{p(i)} = u_i s_i are consistent iff the
product of u over the cycle is 1, and then each cycle leaves one free sign. Replacing u by −u
multiplies the product over a cycle of length l by (−1)^l. ∎

This is the empirical law of Part I, section 2, with points in place of pairs and cycles in place of
pair orbits, and with no error term. The empirical law for whole parameter families says that those
families behave as if they were linear. Since c(p) ≤ n − supp(p)/2, every non-trivial fixed locus has
codimension at least supp(p)/2 − 1.

**S2 (symmetry in a switching class has one source, and is rare). Proved.** For every member G,
Aut(G) = Stab_Γ(G). The proportion of members with a non-trivial automorphism is at most

    Σ_{1 ≠ p ∈ Γ of prime order} 2^{c(p)+1−n}  ≤  2|Γ| · 2^{−μ(Γ)/2},

where μ(Γ) is the minimal degree of Γ. If the descendants of Ω are non-graphic strongly regular
graphs, Babai's motion theorem (2014: a non-identity automorphism fixes at most 7/8 of the vertices,
for large n) and the bound of Babai, Chen, Sun, Teng and Wilmes (2013) on |Aut| make the right-hand
side tend to 0. Almost every member of such a switching class is asymmetric.

*Proof.* An automorphism of G preserves G's switching class, so it lies in Γ. The bound is the union
bound over S1. ∎

Exact values on 26 points (`scripts/switchclass.py`): the proportion of symmetric members is 0.29%,
0.02%, 1.80% and 16.04% for T26.1 to T26.4. These agree with an independent search on every sampled
member.

**S3 (near-symmetries are rare too). Proved by the package, refereed here.** If every pair of
vertices has at least δn agreements and δn disagreements, then almost every switching has Erdős–Rényi
asymmetry equal to its smallest vertex-swap cost (Theorem C of the package). The mechanism has two
parts:
* *Compression.* A permutation with fewer than 2n mismatches is determined by O(log n) anchors, their
  images and signs, and O(log n) exceptions. The resulting list is quasi-polynomial and does not
  depend on the switching.
* *Elimination.* For each such permutation, the switchings that make it a near-automorphism lie in at
  most 8n⁴ affine subspaces of codimension at least supp/2.

This is the near-symmetry version of S1, and it turns the random-target heuristic of Part I,
section 5, into a theorem for switching classes. At n = 26 the conclusion already holds for every
asymmetric random switching tested: 137 of 160 switchings were asymmetric, and every one of them has
A = 12 = n/2 − 1.

**S4 (the downstream principle). Proved.** Let R be any Γ-invariant set of members, for instance the
descendants or the regular members of a given degree. A member of R is asymmetric iff its Γ-orbit is
regular. Consequently:

1. asymmetric members of R exist iff Γ has a regular orbit on R; in particular this requires
   |R| ≥ |Γ|;
2. the descendants form a Γ-set isomorphic to the points, which recovers T6, and they need |Γ| ≤ n;
3. the regular members of degree k are the sign vectors in the eigenspace E_ρ of S with
   ρ = n − 1 − 2k. By Odlyzko's lemma, |R| ≤ 2^{dim E_ρ − 1}. The members of R fixed by p ∈ Γ lie in
   E_ρ ∩ Fix(U_p P), whose dimension is the multiplicity of the trivial character of the signed
   permutation U_p P on E_ρ, computable from traces as in T16;
4. if Γ = 1, every member is asymmetric: asymmetry passes from a parent to all its children.

On 26 points the bound in 3 is exact when the fixed space is 0, which happens for many elements of
order 2, 3, 4, 6 and 13. Otherwise it is loose: an involution of T26.1 whose fixed space in E_ρ has
dimension 8 fixes 4 regular sign vectors, against a bound of 256.

*Proof.* By S2, Aut(G) = Stab_Γ(G). For 3: D_s S D_s has constant row sums iff S s = ρ s. ∎

On 26 points the principle decides everything:

| two-graph | \|Γ\| | point orbits | regular members of degree 10, by orbit size | asymmetric SRG members |
|---|---|---|---|---|
| T26.1 | 6 | 1, 1, 3, 3, 3, 3, 6, 6 | 14: 1, 1, 3, 3, 6 | 2 descendants, 1 section (one per regular orbit) |
| T26.2 | 39 | 13, 13 | 14: 1, 13 | none, since 14 < 39 |
| T26.3 | 72 | 1, 1, 12, 12 | 30: 12, 18 | none, since 30 < 72 |
| T26.4 | 15,600 | 26 | 130: 130 | none, since 130 < 15,600 |

**The general form (proved).** For any finite family X with a group G acting, a member is asymmetric
within G iff its stabiliser is trivial. Möbius inversion on the subgroup lattice gives

    #{x ∈ X : Stab_G(x) = 1}  =  Σ_{H ≤ G} μ(1, H) · |X^H| ,

where X^H is the set of members fixed by H. So the asymmetric part of a family is the coefficient of
the regular G-set in its class in the Burnside ring, computed from the fixed-point counts alone (the
table of marks). Asymmetry is unavoidable exactly when this sum vanishes. In a switching class every
|X^H| is 0 or a power of 2 (S1). For strongly regular members, |R^H| counts sign vectors in
E_ρ ∩ Fix(H). For a whole parameter family, the dimension law of Part I is an empirical estimate of
the |X^H| for cyclic H.

**The principle across the catalogue.** For every regular two-graph with strongly regular members in
the catalogue, R was computed from the members' group orders, |R| = Σ |Γ|/|Aut G| over the members of
one role:

| points | role | two-graphs | \|R\| < \|Γ\| (symmetry forced) | \|R\| ≥ \|Γ\| | of these, with an asymmetric member | Γ = 1 (all members asymmetric) |
|---|---|---|---|---|---|---|
| 30 | descendants (29,14,6,7) | 6 | 1 | 5 | 3 | 0 |
| 36 | descendants (35,18,9,9) | 227 | 35 | 192 | 114 | 46 |
| 36 | sections (36,15,6,6) | 227 | 5 | 222 | 205 | 46 |
| 38 | descendants (37,18,8,9) | 191 | 2 | 189 | 189 | 173 |
| 50 | sections (50,21,8,9) | 18 | 16 | 2 | 2 | 2 |

There are no violations, as there cannot be. The necessary condition |R| ≥ |Γ| is close to sufficient
for sections (207 of 224 two-graphs) and for 38-point descendants (all 189). It is weaker for
36-point descendants (114 of 192), where groups of order up to 36 often have no regular orbit on the
36 points.

## What the combination makes accessible

1. **A setting where the principle is a theorem.** Two of the coordinates of Part I become rigorous
   in switching classes: the moduli coordinate (S1, S2) and the rigidity coordinate (S3).
   The obstruction coordinate becomes an exact criterion (S4). Neither investigation had this alone:
   the census had the laws but no linear setting, and the package had the linear mechanism but no
   comparison with the strongly regular members.
2. **The exact location of the gap between "generic" and "strongly regular".** Strongly regular
   members are the ±1 points of a Seidel eigenspace, a Γ-invariant set that is typically tiny (14 to
   130 among 33 million on 26 points). Among them asymmetry is decided by orbit counting, |R| against
   |Γ|, not by genericity. Several earlier observations follow:
   - the first asymmetric strongly regular graphs (25 and 26 vertices) sit in the one 26-point
     two-graph with a small group;
   - a symmetric parent with a large group forces symmetric strongly regular children;
   - an asymmetric parent forces asymmetric children: the 1,656 asymmetric (35,18,9,9) graphs with
     asymmetric parents, and the majority at 36 and 37 vertices (LAWS.md O6).

   Unavoidable symmetry has a necessary and sufficient form: Γ has no regular orbit on R.
3. **A bridge to the arithmetic coordinate.** The regular members of degree k are the ±1 vectors of
   norm n in the lattice E_ρ ∩ Z^n. Counting strongly regular members of a two-graph is therefore
   counting special vectors of an eigenlattice, the object behind the rank law (T15). A lower bound
   on |R| relative to |Γ|, the missing step for transferring Theorem C, is a question about vectors of
   a lattice.
4. **Near-symmetries in the same language.** For a member s and any permutation p, put
   u_i = s_i s_{p(i)} and Q = U P. Then Q s = s, and (QᵀSQ)_ij differs from S_ij exactly at the pairs
   p mismatches. When s is a regular member, QᵀSQ has s as an eigenvector too, so the trade
   QᵀSQ − S annihilates s. This is the parity law T1 (gains equal losses at every vertex), and the
   package's sign vector u is the same object as the trades of T2.

## Open, in the light of Part III

* **Transfer.** Show that the regular members of large regular two-graphs are numerous compared
  with the group, or find a structural reason for regular orbits on them. This would turn S3 into
  generic swap-tightness for strongly regular graphs.
* **The dimension law beyond linear families.** Derive the pair-orbit law for parameter families from
  S1 applied fibre by fibre: a parameter family is a union, over labelled two-graphs, of their
  regular members.
* **Counting R by lattice theory.** Relate |R| to the theta series of the eigenlattice E_ρ ∩ Z^n.

---

# Part IV. Strengthened results

Added 30 November 2026. Each item below replaces a weaker statement made earlier, either in this
file or in the refereed package. Status labels are as before.

## IV.1 The exact maximum of A on an interval of orders

Let A(n) = max A(G) over graphs on n vertices. Erdős and Rényi proved A(n) ≤ ⌊(n−1)/2⌋, and stated
without proof that equality is impossible for n ≡ 3 (mod 4). Their claim has a two-line proof.
Equality for odd n forces every degree to be (n−1)/2 and every pair to be separated by exactly
(n−1)/2 vertices. In a regular graph |N(i) Δ N(j) ∖ {i,j}| is even, so (n−1)/2 must be even. Hence:

    A(n) ≤ U(n) := ⌊(n−1)/2⌋ − [n ≡ 3 (mod 4)].

**Theorem IV.1 (proved: upper bound by the argument above, lower bound by certified examples).**
A(n) = U(n) for every n with 23 ≤ n ≤ 31, and for n = 37, 38, 39, 42 and 50.

| n | n mod 4 | U(n) | construction of a graph with A(G) = U(n) |
|---|---|---|---|
| 23 | 3 | 10 | an asymmetric (25,12,5,6) graph minus two vertices |
| 24 | 0 | 11 | an asymmetric (25,12,5,6) graph minus one vertex |
| 25 | 1 | 12 | the asymmetric (25,12,5,6) graphs |
| 26 | 2 | 12 | the asymmetric (26,10,3,4) graph; or random switchings of any conference matrix of order 26 |
| 27 | 3 | 12 | a switched conference graph on 26 vertices plus one vertex (construction below) |
| 28 | 0 | 13 | an asymmetric (29,14,6,7) graph minus one vertex |
| 29 | 1 | 14 | all 18 asymmetric (29,14,6,7) graphs |
| 30 | 2 | 14 | a random switching of the Paley conference matrix of order 30 |
| 31 | 3 | 14 | a switched Paley conference graph on 30 vertices plus one vertex |
| 37 | 1 | 18 | every asymmetric (37,18,8,9) graph checked so far (hundreds; census running) |
| 38 | 2 | 18 | a random switching of the Paley conference matrix of order 38 |
| 39 | 3 | 18 | a switched Paley conference graph on 38 vertices plus one vertex |
| 42 | 2 | 20 | a random switching of the Paley conference matrix of order 42 |
| 50 | 2 | 24 | both known asymmetric (50,21,8,9) graphs |

The upper bound U(n) is attained in every residue class mod 4, including n ≡ 0 (mod 4), where no
conference matrix exists. Erdős and Rényi's exclusion of n ≡ 3 (mod 4) is sharp: the bound one below
is attained.

Certificates for the new orders: `scripts/extremal_interval.py n` builds the graph, computes the
smallest separation t (which bounds A from above), and runs `nearsym` to list every permutation with
at most 2t − 2 mismatches. None was found in any case, so every permutation costs at least t and
A = t = U(n). For the non-regular graphs `nearsym` is the only engine available; it was validated
against brute force on random non-regular graphs, and it gives the exact automorphism counts on the
164 control switchings of section S3.

**Lemma IV.2 (separations under deletion and extension). Proved.**
1. If G is a conference graph on N vertices, every pair of G − y is separated by at least
   (N−1)/2 − 1, and every pair of G − {y,z} by at least (N−1)/2 − 2.
2. Let C be a symmetric conference matrix of order N, let z ∈ {±1}^N be arbitrary, and put
   s_i = −sign((Cz)_i), which is never 0 since (Cz)_i is odd. Switch C by s and add a vertex v whose
   Seidel row is y_w = s_w z_w. Then every old pair is separated by at least (N−2)/2, and v is separated
   from every old vertex by at least N/2.

*Proof.* 1. Deleting a vertex lowers a separation by at most one. 2. Old pairs: switching preserves
the conference property, and adding a vertex never lowers a separation. For v and an old vertex i,
the separation is (N − 1 − (S′y)_i)/2 with S′ the switched matrix. And (S′y)_i = s_i (Cz)_i =
−|(Cz)_i| ≤ −1. ∎

So every order adjacent to a conference order has graphs whose separations already meet U(n). What
remains in each case is to rule out a hidden near-symmetry, and that is the certified search.

**Where the interval stops.** No construction of this kind reaches U(n) at n = 22, 32, 33 or 34:
* there are no conference matrices of orders 22 and 34, since 21 and 33 are not sums of two squares;
* there is no conference graph of order 33.

So A(n) = U(n) there is open. At n = 33 the bound U(33) = 16 is certainly not attained, because
equality would need a conference graph, so A(33) ≤ 15. At odd orders 41 to 61, new conference graphs
would be needed. The Paley graphs there have no 4-vertex switching sets at all, which rules out the
easy route; other constructions, such as Mathon's, are needed.

## IV.2 Theorem B, sharpened: A = n/2 − 2 exactly, and why −2 cannot be improved

**Proposition IV.3. Proved.** Let H be a symmetric Hadamard matrix of order n ≥ 10. For every diagonal
switching D, the graph read off the off-diagonal entries of DHD has a pair separated by exactly
n/2 − 2, so A ≤ n/2 − 2. The same holds for the Sylvester matrices of order n ≥ 8.

*Proof.* The rows of H′ = DHD are orthogonal and diag H′ = diag H. Counting agreements outside {i,j}
gives

    sep(i,j) = n/2 − 2 + [H_ii = H′_ij] + [H′_ij = H_jj].

So sep(i,j) = n/2 − 2 iff H_ii = H_jj = −H′_ij. Take a class C = {i : H_ii = ε} of size ≥ n/2, and
suppose no such pair lies in C. Then H′_ij = ε for all i, j ∈ C, and since H′_ij = s_i s_j H_ij this
means H_ij = ε s_i s_j on C. Two rows of C with s_i = s_j then agree on all of C:
* if |C| > n/2 this contradicts orthogonality;
* if |C| = n/2 they must disagree everywhere off C, and three rows of C with equal sign (which exist
  once |C| ≥ 5) give H_{iC′} = −H_{jC′} = H_{lC′} = −H_{iC′}, a contradiction.

For Sylvester matrices with d ≥ 3, the even-weight indices form one class. On it H_ij = (−1)^⟨i,j⟩
would have to equal ε s_i s_j; setting j = 0 forces ⟨i,j⟩ ≡ 0 on that class, which is impossible for a
subspace of dimension d − 1 > d/2. ∎

**Corollary.** In Theorem B the graph satisfies A(G) = n/2 − 2 exactly. No switching of any Hadamard
matrix can reach n/2 − 1. The bound n/2 − 1 is reached at orders divisible by 4 by other means
(n = 24 and 28 in IV.1).

## IV.3 Theorems A and B, extended to all admissible orders, with a smaller threshold

* **All orders.** The proofs use only the conference or Hadamard identities and the size of n. So:
  - Theorem A holds for every order of a symmetric conference matrix: q + 1 for prime powers
    q ≡ 1 (mod 4), and others such as Mathon's order 46;
  - the tournament half of Theorem B, b(T) = 3n/4 − 3, holds for every order of a skew Hadamard
    matrix: all n = q + 1 with q ≡ 3 (mod 4) a prime power, all 2^d, and their products;
  - the graph half holds for every order of a symmetric Hadamard matrix.

  All of these require n above the threshold below.
* **Small supports need no randomness.** In a conference switching class every pair is separated by
  n/2 − 1. Then m(p) ≥ t(n/2 + 1 − t) ≥ n − 2 for 2 ≤ t ≤ n/2 − 1, by concavity and the two endpoint
  values. So for *every* switching, every permutation that moves fewer than half the vertices costs at
  least n/2 − 1. Only permutations moving at least n/2 vertices need the random switching, and for
  them it suffices to force m ≥ n − 2, not 2n.
* **Smaller threshold.** Re-running the package's argument with the target m ≤ n − 3:
  - good vertices have mismatch degree ≤ 7, and there are fewer than n/4 bad ones;
  - k = ⌈2 log n / log(4/3)⌉ anchors suffice;
  - one vertex of degree ≤ 1 fixes the sign vector up to 2n² choices;
  - the rank is ≥ n/4.

  This gives Theorem A for all conference orders n ≥ 2¹⁷ (the package had about 2²⁰ to 2²⁴). The
  certified computations in IV.1 cover n = 26, 30, 38 and 50. Order 42 is running.

## IV.4 Generic asymmetry of switching classes, made elementary

S2 used the deep bounds of Babai (2014) and Babai, Chen, Sun, Teng and Wilmes. An elementary version
with explicit constants:

**Proposition IV.4. Proved.** Let Ω be a regular two-graph on n points whose descendants have
separation D (every pair distinguished by at least D vertices). Then the proportion of members of the
switching class with a non-trivial automorphism is at most

    2·n^{k+1}·2^{−(D+2)/2},     k = ⌈(n/D)·ln(n²)⌉.

*Proof.* By S1 the proportion is at most Σ_{1≠p∈Γ} 2^{c(p)+1−n} ≤ 2|Γ|·2^{−μ(Γ)/2}, where μ(Γ) is
the minimal degree.
* *Minimal degree.* An element fixing a point x is an automorphism of the descendant at x. An
  automorphism moving t points has 0 mismatches, while m ≥ t(D − t + 2) > 0 for 2 ≤ t ≤ D + 1. So it
  moves at least D + 2 points, and elements fixing no point move all n. Hence μ(Γ) ≥ D + 2.
* *Group order.* A random set of k vertices distinguishes every pair of vertices of a descendant with
  positive probability (Babai's argument), so |Aut(descendant)| ≤ n^k and |Γ| ≤ n·n^k. ∎

For conference classes (D = n/2 − 1) the bound is below 1 for n ≥ about 1,300, and it tends to 0
exponentially. For the Paley two-graph of prime order q, the group PSL(2,q) has order q(q²−1)/2, and
its non-identity elements fix at most two points, so c(p) ≤ (n+2)/2. Then the proportion is at most
q³·2^{1−(q+1)/2}, which is below 1 from q = 37 on.

## IV.5 The census observation, now a theorem up to 36 vertices

**Theorem IV.5 (computer-assisted, exhaustive). Proved.** Every asymmetric strongly regular graph on at
most 36 vertices satisfies

    A(G) = D(G) = min(2(k − λ − 1), 2(k − μ)),

the cost of the cheapest vertex swap. The same holds for every asymmetric graph in the complete
families (40,12,2,4), (45,12,3,3) and (64,18,2,6).

*Proof.* Spence's catalogue is complete for every feasible parameter set on at most 36 vertices.
The parameter sets there containing asymmetric graphs are (25,12,5,6), (26,10,3,4), (29,14,6,7),
(35,18,9,9), (36,14,4,6), (36,15,6,6) and their complements. Complementation preserves the group, the
edit distance to a symmetric graph and every separation, so complements need no separate check. The
census (LAWS.md O1, engine `census2`, checked against `nearsym`, `anchor3` and the package's
`check.cpp`) lists every permutation with fewer than 2D mismatches for each of these graphs. All
27,935 of them are swap-tight except graph 10 on 26 vertices. That graph's only two such
permutations have exact cost 24 > D = 12. ∎

So O1 is no longer an observation for small graphs. Whether it holds for all strongly regular graphs
is the transfer question of Part III. The 37-vertex family (incomplete catalogue) is being checked;
every one of the asymmetric graphs done so far is swap-tight.

---

# Part V. Closing the open items

Added 30 November 2026. Part IV ended with four open items: the exact maximum at 32, 33 and 34
vertices; odd orders 41 to 61; the Arf coupling T17, which was only observed; and the transfer of
swap-tightness from random switchings to strongly regular graphs. Each is settled below as far as
it can be settled. Where something cannot be settled, the reason is stated: it is equivalent to a
problem outside this subject, such as the existence of conference matrices.

Notation as before: S = J − I − 2A is the Seidel matrix, and sep(i,j) = |N(i) Δ N(j) ∖ {i,j}| =
(n − 2 − (S²)_ij)/2. Also v(n) = max over n-vertex graphs of the minimum separation. Erdős and Rényi
showed A(G) ≤ min sep, so A(n) ≤ v(n) ≤ U(n).

## V.1 Divisible by 4: the ceiling forces a conference graph

**Theorem V.1. Proved.** Let n ≡ 0 (mod 4). A graph on n vertices has every pair separated by at
least n/2 − 1 if and only if it is a conference graph on n + 1 vertices with one vertex deleted.

*Proof.* "If" is Lemma IV.2(1). For "only if", the hypothesis says (S²)_ij ≤ 0 for all i ≠ j.

1. *Parity classes.* In any graph sep(i,j) ≡ d_i + d_j (mod 2). Since n − 2 ≡ 2 (mod 4), this gives
   (S²)_ij ≡ 2 − 2(d_i + d_j) (mod 4). Let V₀ and V₁ be the vertices of even and odd degree, with
   sizes a and b. Two distinct vertices in the same class have (S²)_ij ≡ 2 (mod 4) and (S²)_ij ≤ 0,
   so (S²)_ij ≤ −2.
2. *The classes have size n/2.* With s_i the rows of S, 0 ≤ ‖Σ_{i∈V₀} s_i‖² = a(n−1) +
   Σ_{i≠j∈V₀}(S²)_ij ≤ a(n−1) − 2a(a−1). So a ≤ (n+1)/2, hence a ≤ n/2. Likewise b ≤ n/2, so
   a = b = n/2.
3. *Equality.* Put x = S·1_{V₀}. For i ∈ V₀, x_i is a sum of n/2 − 1 terms ±1. That number is odd, so
   |x_i| ≥ 1 and ‖x‖² ≥ n/2. By step 2, ‖x‖² ≤ n/2. So equality holds everywhere:
   - x = ±1 on V₀ and x = 0 on V₁;
   - (S²)_ij = −2 for all distinct i, j ∈ V₀.

   The same holds for y = S·1_{V₁}. The cross sum Σ_{i∈V₀, j∈V₁}(S²)_ij equals ⟨x, y⟩ = 0. Every
   term is ≤ 0, so all cross terms vanish. Hence

       S² = (n+1)I − J − vvᵀ,      v = 1_{V₀} − 1_{V₁}.

4. *A two-dimensional invariant plane.* S² is the identity on U = span(1, v) and is n + 1 on U^⊥. So
   S maps U to itself and S|_U is an involution. In the basis (1, v), write S1 = γ1 + αv and
   Sv = α1 + βv; the off-diagonal coefficients agree because S is symmetric and ‖1‖ = ‖v‖.
   - If S|_U = ±I, then S1 = ±1. All degrees would then be equal, contradicting a = b.
   - So S|_U is a reflection: γ = −β and α² + β² = 1.
   - Sv = x − y has entries ±1, so α ± β = ±1. Hence (α, β) is (±1, 0) or (0, ±1).
   - (0, ±1) gives S1 = ∓1, again regular.
   - So β = γ = 0 and α = ±1, that is, S1 = αv and Sv = α1.
5. *Bordering.* Put c = −αv and S̃ = [[0, cᵀ],[c, S]]. Then S̃² = [[n, (Sc)ᵀ],[Sc, ccᵀ + S²]] =
   (n+1)I − J and S̃1 = 0. A Seidel matrix with these two properties belongs to a regular graph whose
   Seidel spectrum on 1^⊥ is ±√(n+1), that is, a conference graph on n + 1 vertices. Deleting the
   bordering vertex gives back G. ∎

Greaves and Suda (J. Combin. Des. 25 (2017), Thm 4.5) characterise the Seidel matrices with
S² = (n+1)I − 2(J ⊕ J) by their characteristic polynomial. The new step here is that the separation
condition alone forces this square (steps 1–3).

**Corollary V.1.**
1. For n ≡ 0 (mod 4), A(n) = n/2 − 1 holds exactly when some conference graph Γ of order n + 1 has
   a vertex y with A(Γ − y) = n/2 − 1. Otherwise A(n) ≤ n/2 − 2.
2. This happens whenever n + 1 is not a sum of two squares: n = 20, 32, 56, 68, 76, 92, … So A(20) ≤ 8
   and A(32) ≤ 14.
3. It also happens at n = 12 and 16. The only conference graphs on 13 and 17 vertices are the Paley
   graphs, and every vertex of a Paley graph has a non-trivial stabiliser. So A(12) ≤ 4 and
   A(16) ≤ 6.
4. Equality for odd n already needs a conference graph of order n (Part IV). So the Erdős–Rényi bound
   ⌊(n−1)/2⌋ can be attained:
   - only when n or n + 1 is a sum of two squares, for n ≡ 0, 1 (mod 4);
   - never, for n ≡ 3 (mod 4).

   Sums of two squares have density zero (Landau), so the bound is attained on a set of density at
   most 1/4. Only n ≡ 2 (mod 4) can contribute positive density.

## V.2 Two modulo 4: doubling

**Proposition V.2 (doubling). Proved.** Let X be a symmetric ±1 matrix of odd order q with zero
diagonal and (X² + X)_ij ≤ 0 for all i ≠ j. Then

    S = [[X, X + I],[X + I, −X]],     S² = diag(2X² + 2X + I, 2X² + 2X + I),

is the Seidel matrix of a graph on n = 2q vertices in which every pair is separated by at least
n/2 − 1. In graph terms, the condition on X says: in the graph P of X, adjacent pairs are separated
by at least (q − 3)/2 and non-adjacent pairs by at least (q − 1)/2. Every conference graph satisfies
it, since X² = qI − J.

*Proof.* X and I commute, so the off-diagonal blocks of S² are X(X + I) − (X + I)X = 0. The diagonal
blocks are X² + (X + I)² = 2X² + 2X + I. Their diagonal is 2(q − 1) + 1 = n − 1, and their
off-diagonal entries are 2(X² + X)_ij ≤ 0. ∎

Consequences:
- The ceiling U(2q) is reached whenever a conference graph of order q exists, even with no
  conference matrix of order 2q. New orders of this kind include n = 34 (33 is not a sum of two
  squares), 58, 106 and 130. The doubled Paley graph on 34 vertices has 136 automorphisms.
- So the n ≡ 2 (mod 4) analogue of Theorem V.1 is false: the ceiling does not force a conference
  matrix. The family of extremal graphs is genuinely richer. Exhaustive data:
  - at n = 6, the 6-cycle;
  - at n = 10, 18 graphs, 9 of them outside the conference switching class;
  - at n = 14, a twisted doubling with S² = 13I − 4(C₇ ⊕ C₇);
  - at q = 9, besides the Paley graph there are exactly two non-conference halves (graph6
    `HEhuTxm`, `HEhutxm`), and their doublings have the same automorphism groups as the halves.

**Odd orders without a conference graph.** For n ≡ 1 (mod 4) with n not a sum of two squares,
A(n) ≤ (n − 3)/2. Deleting one vertex from any n + 1 vertex graph at its ceiling reaches separation
(n − 3)/2. For example, n = 57 comes from a doubled conference graph on 58 vertices.

## V.3 The Arf coupling is a theorem

**Theorem V.3. Proved.** Let G be a strongly regular graph with A² ≡ A (mod 2) (equivalently k and μ
even, λ odd) and integral eigenvalues r > s with p = r − s an odd prime. Exactly one of r, s is odd;
call it θ and let m = m_θ. Put M_ρ = Zⁿ ∩ ker(A − ρI) (primitive eigenlattices, standard inner
product), and let ρ_p be the rank of A − sI on Λ′ = Zⁿ ∩ 1^⊥ over GF(p). Then:

1. W = im(A mod 2) equals M_θ/2M_θ. The form q(x) = Σ_{i<j} A_ij x_i x_j on W is the reduction of
   the even unimodular 2-adic lattice M_θ ⊗ Z₂.
2. Arf(q|W) = 0 if and only if (−1)^{m/2} det M_θ is a square in Z₂, that is, ≡ 1 (mod 8).
3. det M_r = p^{ρ_p} · i_r and det M_s = p^{ρ_p} · i_s, where i_r divides gcd(n, k − r), i_s
   divides gcd(n, k − s), and i_r i_s = n p^{2(j − ρ_p)} with p^j = [Λ′ : M_r ⊕ M_s].

*Proof.*
1. *2-adic splitting.* r − s is odd, so E_r = (A − sI)/(r − s) and E_s = (rI − A)/(r − s) are
   2-integral on Λ′ ⊗ Z₂. Hence Λ′ ⊗ Z₂ = L_r ⊥ L_s with L_ρ = M_ρ ⊗ Z₂.
2. *The image of A mod 2.* On Λ′ ⊗ Z₂, A acts as r on L_r and s on L_s, so modulo 2 it is the
   projection onto L_θ/2. Reduction maps Λ′/2Λ′ isomorphically onto the even-weight vectors. Since k
   is even, every column of A lies there, so W = im A = M_θ/2M_θ.
3. *The form on W.* For x ∈ L_θ, xᵀAx = θ‖x‖² is even, because A has zero diagonal; so L_θ is an
   even lattice. Then q(x mod 2) = θ‖x‖²/2 ≡ ‖x‖²/2 (mod 2).
4. *Unimodularity.* The polar form of q on W is xᵀAy. It is non-degenerate because A is idempotent
   mod 2, so L_θ is unimodular.
5. *Arf from the determinant.* An even unimodular Z₂-lattice is an orthogonal sum of hyperbolic
   planes H (det −1, Arf 0) and anisotropic planes E (det 3, Arf 1). Since −3 ≡ 5 (mod 8),
   (−1)^{m/2} det ≡ 5^{#E} modulo squares. This gives part 2.
6. *Part 3.* By T15, [M_r : XΛ′] = p^{m_r − ρ_p}, where X = A − sI = pE_r on 1^⊥.
   - The projection E_rΛ′ lies in the dual M_r^* with index i_r. Indeed, E_r maps Λ′^* onto M_r^*,
     because M_r is primitive, so M_r^*/E_rΛ′ is a quotient of Λ′^*/Λ′ ≅ Z/n.
   - Comparing determinants, p^{2(m_r − ρ)} det M_r = det XΛ′ = p^{2m_r} i_r² / det M_r, so
     det M_r = p^ρ i_r.
   - The same argument with Y = rI − A ≡ −X (mod p) gives det M_s = p^ρ i_s.
   - The generator u = e₁ − 1/n of Λ′^*/Λ′ satisfies Yu ∈ V_s and Yu ≡ (r − k)u (mod Λ′). So
     (k − r)u lies in the kernel of Λ′^*/Λ′ → M_r^*/E_rΛ′, which gives i_r | gcd(n, k − r). The
     same argument gives i_s | gcd(n, k − s). ∎

**Corollary (T17).** For every graph in (25,12,5,6) and (26,10,3,4) (r = 2, s = −3, p = 5, θ = s,
m = 12):
- the divisibility bounds force i_s = 5 (n = 25) and i_s = 13 (n = 26);
- 5 ≡ 13 ≡ 5 (mod 8);
- hence **Arf(q|W) ≡ ρ₅ + 1 (mod 2)** in both families.

The observed form "Arf ≡ d + c" is this identity rewritten with the deficiency d = ρ_max − ρ₅. Checked
on all 25 graphs by `scripts/eiglat.py`:
- the determinants are 5^{ρ+1} on 25 vertices, and 2·5^ρ and 13·5^ρ on 26 vertices;
- the two prime factors 2 and 13 of 26 go to different eigenlattices, as the bounds predict.

So the Arf invariant at 2 and the 5-rank are two readings of one integer, det M_s. This is the
product formula at work: an odd prime decides the 2-adic class.

## V.4 Robust asymmetry of designs: swap-tightness for smallest eigenvalue −3

The transfer problem asks why an asymmetric strongly regular graph has no near-symmetry cheaper than
a vertex swap. A permutation σ with mism(σ) < 2D would make G and σG two strongly regular graphs on
the same vertex set that differ in fewer than 2D pairs. So swap-tightness follows from a *minimum
trade* bound. In the geometric families the bound holds, with the vertex swap and the smallest
design trade as the extremal cases.

Setting: a partial linear space on the vertex set with lines of size L, each point on m lines, and
two points on at most one line. Two kinds occur:
- *nets* (Latin square type, L = n): the lines fall into m parallel classes, and lines of different
  classes meet in exactly one point;
- *dual Steiner systems* (block graphs of 2-(v,m,1) designs, vertices = blocks, lines = point
  pencils, L = r): any two lines meet in exactly one point.

The graph is the collinearity graph. For two such structures Π ≠ Π′ on one vertex set, let K be the
common lines, M the number of non-common lines (the same in both), and X_ij = |ℓ_i ∩ ℓ′_j| for the
non-common lines. Counting collinear pairs gives the exact formulas

    nets:            |E Δ E′| = M n² − Σ X_ij² + Σ_κ M_κ (M − M_κ)     (M_κ = non-common lines in class κ)
    dual Steiner:    |E Δ E′| = M r² + M(M − 1) − Σ X_ij²,

together with the per-line bound g(ℓ) ≥ e(L − e − α) on the pairs of a line ℓ that stop being
collinear. Here e is the distance from ℓ to the nearest line of Π′, α = m − 1 for nets and α = m for
dual Steiner systems, and |E Δ E′| = 2 Σ_ℓ g(ℓ).

**Lemma V.4 (minimum trade). Proved.**
1. For n ≥ 7, two distinct Latin square graphs LS₃(n) on one vertex set differ in at least 8(n − 2)
   pairs. Equality holds for an intercalate switch and for a transposition of two collinear cells.
2. For v ≥ 19, two distinct block graphs of Steiner triple systems on one vertex set differ in at
   least 4(v − 7) pairs. Equality holds for a Pasch switch and for a transposition of two blocks that
   meet.
3. For m ≥ 3 and n ≥ 6m³, two distinct LS_m(n) graphs differ in at least 4(m − 1)(n − m + 1) pairs.

In every case the bound is 2D, where D = 2(k − λ − 1) is the vertex-swap cost.

*Proof outline (full case analysis in the notes).*
1. A class of a net cannot have exactly one non-common line: the other lines of the class are
   pairwise disjoint in Π′, hence parallel there, which forces the last line too. So M = 1 is
   impossible in both settings.
2. *Large M.* g(ℓ) ≥ L − α − 1 for every non-common line, since a point off a line ℓ′ is collinear
   with exactly α of its points. This settles M ≥ 5 (m = 3) and M ≥ 2m − 1 (nets).
3. *Small M, one class changes (nets).* For each unchanged class λ, the points that ℓ_i loses and
   those its best match ℓ′_i gains lie on the same λ-lines. This gives m − t injections, pairwise
   disagreeing everywhere, from the lost points to the gained points, where t is the number of
   changed classes. So every changed line moves at least m − t points, and Σ d_i ≥ 2t(m − t) ≥
   2(m − 1).
   - With t = 1, the exact formula gives 4j(n − j) with j ≥ m − 1, which is at least 2D.
   - With t = m − 1 and all d_i = 1, it gives exactly 2D: this is the vertex swap.
   - Otherwise Σ d_i ≥ 2m − 1, which beats 2D for n ≥ 6m³.
4. *Small M, Steiner triple systems.*
   - M = 2 is a switch along a cycle of the two pencils' 2-factor, of size 4j(r − j − 1) with
     j ≥ 2 (j = 1 would put two blocks on one pair). The minimum, at j = 2, is the Pasch trade.
   - For M = 3, pair-coverage consistency rules out e = 1 in both the triangle and the concurrent
     configuration. So every e_i ≥ 2, and |E Δ E′| ≥ Σ e_i(2r − 2e_i − 3) ≥ 12r − 42.
   - For M = 4, the same bound with e_i ≥ 1 gives ≥ 8(r − 3), with equality only for the
     transposition. ∎

**Theorem V.4. Proved.** Every asymmetric Latin square graph of order n ≥ 7, every asymmetric block
graph of a Steiner triple system of order v ≥ 19, and every asymmetric LS_m(n) with n ≥ 6m³
satisfies A(G) = D(G).

*Proof.* For σ ∉ Aut(G), σG is the collinearity graph of the structure σΠ ≠ Π. So
mism(σ) = |E Δ σE| ≥ 2D by Lemma V.4, and cost(σ) ≥ mism(σ)/2 ≥ D. The cheapest vertex swap costs
exactly D. ∎

**Corollary V.4 (transfer for smallest eigenvalue −3). Proved, modulo the classification theorems
cited.**
1. By Bruck, Bose and Neumaier's claw bound (Brouwer and Van Maldeghem 2022, Thm 8.6.3), every
   strongly regular graph with smallest eigenvalue −3 is one of:
   - a Latin square graph (for LS₃ parameters with n > 23);
   - a Steiner triple block graph (for STS parameters with v > 67);
   - complete multipartite;
   - one of finitely many others.
2. Hence **all but finitely many asymmetric strongly regular graphs with smallest eigenvalue −3 are
   swap-tight.**
3. This includes every asymmetric STS(19) block graph: all of the 11 billion Steiner triple systems
   of order 19, not just the 400 anti-Pasch ones sampled in Part II.

The theorem replaces the probabilistic picture of Part III by a deterministic one. A near-symmetry
would be a trade between two designs, and the smallest design trade costs exactly as much as a
vertex swap. Equality occurs: Cavenagh and Stones (2011) build Latin squares L with an isomorphism α
such that αL differs from L in one intercalate. Even then the cost equals D and does not fall below
it.

**What is not covered, and why.**
- *Block size m ≥ 4 Steiner systems.* The lemma's M = 2 case and its large-M case hold for every m:
  a two-pencil switch needs j ≥ m − 1 by the same orthogonality argument. The intermediate range
  3 ≤ M ≤ 2m − 2 needs the displacement inequality Σ e_i ≥ 2(m − 1). It is proved above for m = 3.
  For general m it reduces to two facts: small-support relabellings are covered by Spencer's bound,
  and genuine changes are Steiner trades of block size m. So the inequality holds whenever every
  Steiner 2-(v,m,1) trade has volume ≥ 2(m − 1). For m = 3 that is the Pasch bound. For m ≥ 4 a
  local analysis here does not exclude configurations in which only blocks meeting the moved points
  twice change. This sub-case is not settled.
- *Conference graphs (s → −∞).* Here D = (n − 1)/2 = U(n). So **an asymmetric conference graph is
  swap-tight if and only if it attains the Erdős–Rényi bound.** The transfer question and the odd-order
  question of Part IV are the same question for this family.
  - Trade bounds cannot decide it. Set-swap trades of size n − 9 < 2D exist in this family (Part I,
    T3). Graph 10 on 26 vertices has near-symmetries below 2D; their exact cost is 24 > D.
  - Swap-tightness must therefore be checked graph by graph. It holds in every case checked: all of
    25 and 29 vertices, all 3,363 complementary pairs of asymmetric graphs on 37 vertices, and every
    graph run on 41, 45 and 49 vertices.

## V.5 The exact maximum A(n): what is now known

Every entry below is certified. The upper bound comes from U(n) (Part IV), Theorem V.1, or the
non-existence of a suitable conference graph. The lower bound comes from an explicit graph whose
certificate is a complete `nearsym` (or `census2`) enumeration showing that no permutation costs
less. Graphs are in `graphs/extremal/`. The exhaustive lists for n ≤ 14 are in `results/exhaustive/`.

| n | U(n) | A(n) | upper bound from | lower bound from |
|---|---|---|---|---|
| 1–5 | — | 0 | no asymmetric graphs | — |
| 6, 7 | 2 | 1 | exhaustive: every graph at separation 2 is symmetric | Erdős–Rényi |
| 8 | 3 | 2 | the unique graph at separation 3 is Paley(9) minus a vertex (Thm V.1) | 12 graphs |
| 9 | 4 | 2 | exhaustive: 43 graphs at separation ≥ 3, the 2 asymmetric ones have A ≤ 2 | 5,504 graphs |
| 10 | 4 | 3 | exhaustive: all 18 graphs at separation 4 are symmetric | 82 graphs |
| 11 | 4 | 3 | exhaustive (all 10⁹ graphs): 986 at separation 4, none with A = 4 | 158 graphs |
| 12 | 5 | 4 | Thm V.1 (Paley(13) is unique; exhaustive check confirms) | certified |
| 13 | 6 | 4 | exhaustive: all 272 graphs at separation ≥ 5 have A ≤ 4 | certified |
| 14 | 6 | 5 | exhaustive: all 46 graphs at separation 6 are symmetric | certified |
| 15 | 6 | **6** | — | certified |
| 16 | 7 | 6 | Thm V.1 (Paley(17) is unique) | certified |
| 17 | 8 | 7 | only conference graph is Paley(17) | certified |
| 18, 19 | 8 | **8** | — | certified |
| 20 | 9 | 8 | Thm V.1 (21 is not a sum of two squares) | conference(18) + 2 vertices |
| 21 | 10 | 9 | no conference graph of order 21 | search, certified |
| 22 | 10 | 9 or 10 | — | Paulus graph minus 3 vertices (A = 9) |
| 23–31 | | **=U(n)** | Part IV | Part IV |
| 32 | 15 | 14 | Thm V.1 (33 is not a sum of two squares) | conference(30) + 2 vertices |
| 33 | 16 | 14 or 15 | no conference graph of order 33 | 37-vertex conference graph minus 4 (A = 14) |
| 34 | 16 | 15 or 16 | — | 37-vertex conference graph minus 3 (A = 15) |
| 37, 38, 39 | | **=U(n)** | Part IV | Part IV |
| 41 | 20 | **20** | — | asymmetric conference graphs (Maksimović–Rukavina data), census |
| 42, 43 | | **=U(n)** | — | switched Paley conference matrix (plus a vertex) |
| 45 | 22 | **22** | — | asymmetric conference graphs (Mathon type), census |
| 47 | 22 | **22** | — | conference matrix of order 46 (from an asymmetric conference graph on 45) plus a vertex |
| 49 | 24 | **24** | — | asymmetric conference graphs, census |
| 50 | 24 | **24** | — | Part IV |

Bold entries attain the Erdős–Rényi bound as corrected by their parity remark. From 1 to 21 every
value is now known. Most small orders fall one short of U(n) for a structural reason: the only
conference objects there are Paley graphs, whose vertex stabilisers are non-trivial.

Census data behind the 37–49 rows:
- (37,18,8,9) is now complete: all 3,363 complementary pairs of asymmetric graphs in Spence's list
  are swap-tight, A = 18.
- On 41, 45 and 49 vertices, every asymmetric conference graph run so far (4 of each) is swap-tight,
  A = (n − 1)/2.

## V.6 The four items, closed or reduced

1. **Orders 32, 33, 34.**
   - A(32) = 14, closed: Theorem V.1 gives the upper bound and the certificate gives the lower
     bound.
   - At 34 the ceiling 16 *is* reached by separation, by the doubled Paley graph (Proposition V.2).
     That graph has 136 automorphisms. So A(34) = 16 holds exactly when some 34-vertex graph at
     the ceiling is asymmetric without a near-symmetry.
   - At 33, a graph at separation 15 exists: delete a vertex from the doubled Paley graph. It has 8
     automorphisms.
   - The extremal graphs at these orders are not conference objects. The same is true at 22: the 3
     graphs at separation 10 found by search have block-diagonal S² on a 10 + 12 split, and each is
     symmetric or has an involutive near-symmetry of cost 8.
   - Deciding the last unit at 22, 33 and 34 is a finite search over unstructured graphs. The
     exhaustive method used for n ≤ 14 does not scale that far, and local search has not produced
     a certificate.
2. **Odd orders 41 to 61.**
   - Closed at 41, 43, 45, 47 and 49, using the asymmetric conference graphs that exist in the
     literature data (18,440 known on 41 vertices, 11,288 of them asymmetric; ≥ 5,276 on 45;
     ≥ 1,233 on 49).
   - At 53 and 61 the only known conference graph is the Paley graph. By the equality case of
     Part IV, A(n) = (n − 1)/2 there holds *exactly when* an asymmetric conference graph of that
     order exists that attains the bound. So these two values are equivalent to an open existence
     question about strongly regular graphs (are there non-Paley SRG(53,26,12,13) or
     SRG(61,30,14,15)?), not to a gap in this analysis.
   - A(57) ≤ 27, since 57 is not a sum of two squares. Separation 27 is reached by deleting a vertex
     from a doubled conference graph on 58 vertices.
   - Order 47 is closed at 22. A conference matrix of order 46 plus one vertex, wired by Lemma
     IV.2, has separation 22; `nearsym64` with T = 42 finds no permutation at all (7.4 × 10⁸
     nodes).
   - The other orders ≡ 3 (mod 4), namely 51, 55 and 59, have graphs at the ceiling separation by
     the same construction (Paley(61) minus two vertices for 59). Their certification is the same
     computation at larger size.
3. **The Arf coupling.** A theorem (V.3), with the 2-adic/5-adic mechanism made explicit.
4. **Transfer.**
   - A theorem for every Latin square type graph and every Steiner triple block graph, and hence for
     all but finitely many strongly regular graphs with smallest eigenvalue −3 (V.4).
   - For conference graphs it is the same question as item 2, settled for every graph computed.
   - For Steiner systems with blocks of size ≥ 4, one finite combinatorial inequality remains, the
     displacement bound.

## V.7 Reproduce

    python3 scripts/eiglat.py 25-12-5-6          # T17 / Theorem V.3: det M_r, det M_s, 5-rank, Arf, per graph
    python3 scripts/eiglat.py 26-10-3-4
    gcc -O3 -o scripts/minsep scripts/minsep.c && gcc -O3 -o scripts/extend scripts/extend.c
    nauty-geng -q 10 | scripts/minsep 2 | cut -d' ' -f1 \
      | scripts/extend 3 | nauty-labelg -q | sort -u \
      | scripts/extend 4 | nauty-labelg -q | sort -u \
      | scripts/extend 5 | nauty-labelg -q | sort -u > sep5_n13.g6     # 272 graphs; then extend 6 -> 46
    python3 scripts/small_table.py               # certificates for 12, 16, 17, 18, 19
    python3 scripts/tabu_certify.py 21 9 600     # search + certificate (also 13 4, 14 5, 15 6)
    python3 scripts/build_extremal.py confplus 30 2 14 1      # n = 32 graph; certify with nearsym 26 31 3
    python3 scripts/build_extremal.py delete 37-18-8-9 3 1    # n = 34, A >= 15; nearsym 28 33 3
    python3 scripts/build_extremal.py double 17-8-3-4 0       # doubled Paley graph, n = 34 at the ceiling
    CENSUS_BIN=census2 python3 scripts/census_run.py 41-20-9-10 2 first:4   # likewise 45-22-10-11, 49-24-11-12

The conference graphs on 41, 45 and 49 vertices come from M. Maksimović and S. Rukavina's data
(math.uniri.hr/~mmaksimovic/) and E. Spence's conference two-graph files (maths.gla.ac.uk/~es/twograph/).
The three g6 files used are in `results/extremal/`.
