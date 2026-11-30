# Referee report: "asymmetry_review_package" (29 November 2026)

Independent review of the uploaded package (SHA256SUMS verified, all files OK). It contains a finite
refutation of the Erdős–Rényi equality conjecture at 25 and 26 vertices, a proposed proof that
almost every switching of a large conference or Hadamard sign matrix is extremally asymmetric
(Theorems A, B), a general generic swap-tightness theorem for separated switching classes
(Theorem C), and an answer to Satake's 2025 construction problem. Everything below was rechecked
here, either by recomputation or by rederiving the argument; nothing is accepted on the package's
word.

## Verdicts

| claim | verdict |
|---|---|
| A(P25.01) = A(P26.01) = 12 | **ACCEPTED** (inputs, code and results independently verified; three independent implementations agree) |
| the 1963 equality conjecture is false | **ACCEPTED** (one verified witness suffices; the 1963 wording was read in the original) |
| Theorem A: almost every switching of a symmetric conference matrix has A = n/2 − 1, for n large | **ACCEPTED** (proof rederived; no gap found); qualification: asymptotic, explicit threshold about 2²⁰ to 2²⁴ |
| Theorem B: at n = 2^d large, one switching gives A(G) ≥ n/2 − 2 and b(T) = 3n/4 − 3 | **ACCEPTED** (proof rederived); qualifications: graph bound is one below the maximum; tournament part exact |
| deterministic n^{O(log n)} construction (conditional expectations) | **ACCEPTED** as a quasi-polynomial algorithm; whether it counts as "explicit" is a matter of convention |
| Theorem C: generic swap-tightness in projectively separated switching classes | **ACCEPTED**; it is a statement about generic members of a switching class, not about individual strongly regular graphs (see section 4) |
| Satake 2025 Problem 2 answered | **ACCEPTED WITH QUALIFICATION**: both parts along n = 2^d (d ≥ 20), quasi-polynomial deterministic, in reversal units (which Satake's numbers use); Spencer 1976 must be cited for the graph half |

## 1. Finite refutation (section A of the brief)

**Inputs.** `p25_01.txt` and `p26_01.txt`, parsed independently, are strongly regular with parameters
(25,12,5,6) and (26,10,3,4). They are *identical, with the same labelling*, to graphs 2 and 10 of
Spence's catalogue files `25-12-5-6` and `26-10-3-4`. Every pair of vertices has exactly 12 outside
disagreements, so every transposition costs exactly 12 edits.

**Code audit of `check.cpp`.** I read it line by line.
* *Completeness.* In a regular graph the mismatch graph of a permutation has even degrees, so a
  permutation with m ≤ 22 ≤ n − 3 mismatches has at least three exact vertices. The program enumerates
  every unordered source triple and every ordered image triple with the same induced adjacency and
  the same eight cell sizes. Exact anchors force each remaining vertex into its corresponding cell.
* *Per-vertex rejection.* The bound for x → y is cross + Σ_j |n_x(j) − n_y(j)|: exact mismatches with
  mapped vertices plus per-cell neighbour-count differences. Every final bijection maps cell j onto
  cell j, so this is a valid lower bound on the mismatches at x.
* *Global rejection.* 2c + Σ_x min cross + Σ_x min row ≤ 2m_final: crossing mismatches are counted
  once in each sum, within-unmapped ones at most twice in the row sum. So rejecting when the left side
  exceeds 2·limit is safe, and partial sums are safe too.
* *Leaves.* The mismatch count is exact at a leaf, duplicates are removed, and the edit cost is the
  exact orbit sum of min(edges, non-edges).
* *Sanity check.* The identity is reached once per source triple (2,300 = C(25,3), 2,600 = C(26,3)),
  so no zero-mismatch branch is ever pruned.

**Replay.** `g++ -O3 -std=c++17 check.cpp -o check; ./check p25_01.txt 22; ./check p26_01.txt 22`:
exit status 0 for both, in 4 s and 11 s. The outputs are byte-identical to the archived
`p25_run.txt` and `p26_run.txt`:

    charts=1846584 nodes=2354048 leaves=2300 identity_leaves=2300 nonidentity_found=0 violating_edit_bound=0
    charts=2666016 nodes=4505158 leaves=4232 identity_leaves=2600 nonidentity_found=2 violating_edit_bound=0

**Independent recomputation.** For the two 26-vertex permutations, recomputed directly: mism = 16 and
exact edit cost = 24 for both. One of them is exactly the permutation found by this project's own
census (`8,23,9,14,11,20,…`).

**Different designs.** The same conclusions were obtained earlier in this project by `nearsym.c`, a
branch and bound without anchors (row and column minima plus degree terms), and by `anchor3.c` and
`census2.c`. `check.cpp` shares the anchor principle with the last two but not the code or the bounds.
Three implementations, two of them of different design, agree.

## 2. Theorems A and B (section B of the brief)

Each lemma was rederived independently.

* **§1 Edit inequality.** If Y = X ⊕ F and p ∈ Aut(Y), a pair mismatched by p lies in F or in p⁻¹F, so
  m(p) ≤ 2|F|. No regularity is used. A graph transposition (i j) costs exactly the number of outside
  disagreements of i and j. A tournament transposition reverses its own pair and is never an
  automorphism.
* **§2 Distances.** For a symmetric or skew conference matrix the terms k = i, j of row-inner products
  vanish, so the outside agreements and disagreements are both (n − 2)/2. Switching preserves this,
  since negating a row swaps agreements with disagreements and they are equal. For a symmetric Hadamard
  matrix, excluding two positions leaves at least n/2 − 2 of each. Recomputed for n = 8 to 128: both
  the Sylvester and the skew recursion K₂ₙ = [[K, K], [−Kᵀ, Kᵀ]] satisfy the stated identities.
* **§3 Small supports.** m(p) ≥ t(d_min − t + 2) (Spencer's case II), and the endpoint comparisons
  hold for n ≥ 16.
* **§4 Switching-independent list.** Checked in detail:
  - the bad-vertex count, < 4n/17;
  - witness sets keep ≥ n/4 positions among good images for n ≥ 136;
  - random good anchors miss a witness set with probability ≤ (3/4)^k, and k = 8⌈log₂n⌉ beats the
    n² witness sets;
  - projective separation on B is switching-invariant;
  - identity (4.1), M_{p(a)p(x)} = u_a u_x M_{ax}, holds for every non-mismatched pair, with M the
    unswitched matrix;
  - the uniqueness of the projective match for x ∉ A ∪ E;
  - the count n^{2k}·2^k·Σ_{j≤16k} n^{2j} ≤ n^{35k+1}.

  The quantifier order is correct. The list is built from the unswitched matrix alone and contains
  every permutation that has m < 2n under *some* switching.
* **§5 Large supports.** Two facts are verified:
  - m < 2n forces a vertex of mismatch degree ≤ 3. Its value u_a and at most three exceptional
    neighbours determine u completely, giving at most 8n⁴ candidate vectors.
  - The system z_i + z_{p(i)} = w_i has rank t − (number of nontrivial cycles) ≥ t/2. The union bound
    is over two switching-independent lists with one sign vector, which is legitimate.

  The threshold arithmetic is also correct. At d = 24, k = 192, the logarithm of the prefactor is
  about 1.6·10⁵, against n/8 = 2²¹. The bound already holds at d = 20.
* **§6 Tournament upper bound.** The counting is correct: (3(n−2)/2 − 3)/2 = 3n/4 − 3 mixed vertices,
  each needing one reversal. I recomputed it on 100 random switchings for n = 8, 16, 32, 64 and 128:
  the path always has exactly 3n/4 − 3 reversals and ends in a tournament with the 3-cycle as an
  automorphism.
* **§7 Derandomisation.** Each conditional probability is 0 or 2^{−rank} by Gaussian elimination, and
  the potential is a martingale, so it reaches 0. The bit complexity is quasi-polynomial and no oracle
  is used.

**Attempts to break §4.** On 384 genuine near-automorphisms (m < 2n) of random switchings of the
26-point Paley conference matrix and of the 64-point Sylvester matrix, the anchors separated the
columns every time. Every permutation was reconstructed exactly from anchor data computed on the
unswitched matrix, with the recovered u_x correct. (This checks the logic, not the asymptotic
probability bound, which needs n far beyond what can be tested.)

**The conclusion at small n.** Exact computation at n = 26, which is not part of the proof: 160
random switchings of the four conference two-graphs on 26 points, with every permutation within 22
mismatches listed by `nearsym`. The controls show exactly |Aut| − 1 automorphisms for each unswitched
graph. Of the 160 switchings, 137 are asymmetric, and **every one of those 137 has A = 12 = n/2 − 1**,
with no near-symmetry below the swap. The 23 symmetric switchings are exactly those predicted by the
exact count of section 4. Theorem A's conclusion already holds at n = 26 for the asymmetric members
of these classes. (`results/switch26.csv`, `scripts/switch_sample.py`)

## 3. Theorem C

The proof is the same as for A and B with δ in place of the constants:
* small supports t ≤ δn give m ≥ 2d, because (t − 2)(d − t) ≥ 0;
* the good-degree threshold ⌈8/δ⌉ leaves at most δn/2 bad vertices;
* witness sets keep ≥ δn/2 good positions, and k = (8/δ) ln n anchors miss one with probability
  ≤ n⁻⁴;
* the rank exceeds δn/2.

All bounds depend only on n and δ, so the statement is uniform over M. ACCEPTED.

Two remarks for the authors.
1. The anchor lemma also proves that every δ-separated graph has at most n^{O(log n/δ)} permutations
   with fewer than 2n mismatches. For automorphisms alone this is Babai's 1980 distinguishing-set
   bound; the robust version for near-automorphisms is the new part. The connection to robust
   self-ordering (Goldreich–Wigderson) should be discussed.
2. Theorem C is not a statement about strongly regular graphs. Section 4 shows why it cannot be
   transferred directly.

## 4. Why Theorem C does not transfer to strongly regular graphs (new, exact)

In a switching class Ω with group Γ = Aut(Ω), the members fixed by p form an affine subspace of
dimension (number of cycles of p) if p ∈ Γ, and are empty otherwise (THEORY.md Part III, S1). So the
exact share of symmetric members can be computed, and compared with the strongly regular members:

| two-graph on 26 points | \|Γ\| | members with a non-trivial automorphism | regular members of degree 10 | their Γ-orbits | asymmetric SRG members |
|---|---|---|---|---|---|
| T26.1 | 6 | 0.29% of 2²⁵ | 14 | 1, 1, 3, 3, 6 | 1 section (one regular orbit), 2 descendants |
| T26.2 | 39 | 0.02% | 14 | 1, 13 | none: 14 < 39 |
| T26.3 | 72 | 1.80% | 30 | 12, 18 | none: 30 < 72 |
| T26.4 | 15,600 | 16.04% | 130 | 130 | none: 130 < 15,600 |

The exact counts agree with the independent `nearsym` search on every sampled switching (41 of 41 for
T26.4). Generic members are overwhelmingly asymmetric, as Theorem C predicts in the limit. The
strongly regular members are a tiny Γ-invariant set R, the ±1 points of a Seidel eigenspace. An
asymmetric member needs a regular Γ-orbit on R, which is impossible when |R| < |Γ|. Any transfer of
Theorem C to strongly regular graphs has to show that R is large compared with Γ. A union bound
cannot do this, because R may have 14 elements.

## 5. Satake's problem and scope (section C of the brief)

**What is proved, independently of the problem's wording.** Along n = 2^d with d ≥ 20, a
deterministic n^{O(log n)} construction gives, with one switching:
* a graph with A(G) ≥ n/2 − 2, one below the Erdős–Rényi maximum;
* a tournament with b(T) = 3n/4 − 3 arc reversals.

Theorem A gives graphs with A = n/2 − 1 exactly along the orders q + 1 of Paley conference matrices.
None of this covers all orders, and Problem 1, about uniform random graphs and tournaments, is not
touched.

**The factor of two.** The package reports that the printed definition counts inverse-closed sets
of ordered pairs, which is twice the number of reversals, while the printed target 3n/4 − O(1) matches
reversals. The construction of Theorem B is extremal in the reversal convention. In the doubled
convention its tournament has B = 3n/2 − 6, which is again twice the reversal maximum.

The package's fallback reverses half of a shortest symmetrising path, to land on B = 3n/4 exactly
in the doubled convention. It is correct as arithmetic: the distance to a set drops by exactly one
per step along a shortest path. It should not be offered as an answer. It deliberately makes the
tournament less asymmetric so that it matches a number that, in that convention, would no longer be
the extremal target. The right course is to state Theorem B in reversal units and ask Satake which
convention is meant.

**Explicitness.** A quasi-polynomial deterministic algorithm along an infinite sequence of orders
is weaker than a polynomial or strongly explicit construction for every n. Whether it answers
"explicit construction" is for the poser to say.

**The printed problem.** Problem 13B-4, printed p. 11 of the pamphlet for the December 2025 Shanghai
meeting, checked against the page. It reads: "Problem 2. Provide explicit constructions for an
n-vertex graph G and an n-vertex tournament T such that A(G) = n/2 − O(1), B(T) = 3n/4 − O(1)."

The pamphlet defines B(T) through inverse-closed subsets of V × V, which literally counts two per
reversal. The stated bound is B(n) ≤ (3n − 2)/4 + o(1). Satake's thesis (Kobe 2020, Chapter 3, based on
the 2017 Graphs and Combinatorics paper) uses the same definition, and every number in it counts one
per reversal:
* its Example 3.1.4 gives the value 1 for a 3-vertex tournament;
* its Theorem 3.1.6 gives A(T) ≤ (3n − 2)/4 − o(1);
* a brute force for n ≤ 6 gives maxima of 1, 1, 1, 2 reversals, and the doubled count 4 at n = 6
  would exceed the stated bound 3.75.

So the intended unit is the reversal, and Theorem B answers the problem as posed, with the
truncation workaround unnecessary. The pamphlet does not define "explicit". Elsewhere in it the
word is contrasted with "randomized construction", and a derandomised quasi-polynomial algorithm
meets that contrast in a weak sense. It does not give a polynomial-time or strongly explicit family,
or every order n.

**Verdict on Problem 2.** ACCEPTED WITH QUALIFICATION. Both parts are achieved along n = 2^d with
d ≥ 20, with b(T) = 3n/4 − 3 and A(G) ≥ n/2 − 2, by a deterministic n^{O(log n)} algorithm, in reversal
units. The qualifications are the infinite subsequence of orders and the meaning of "explicit".

**Priority (search of the web, the arXiv API, OpenAlex citations since 2022, Semantic Scholar).**
* **Spencer 1976 must be cited.** Spencer, "Maximal asymmetry of graphs", Acta Math. Hungar. 27
  (1976) 47–53, proves 2v(n) − O(1) ≤ B(n) ≤ 2v(n), and 2v(n) − 400 ≤ B(n) when v(n) ≥ 0.49n. His
  Theorem 2 uses a random perturbation of a Paley-type graph by 100 random perfect matchings, and he
  notes A(G) ≥ B(G)/2. Combined, this gives graphs with A ≥ (n − 1)/2 − O(1) (about 200 below the
  maximum) for large prime powers n ≡ 1 (mod 4). That is a non-explicit answer to the graph half of
  Problem 2 for infinitely many n, which neither the pamphlet nor the package mentions.
  Theorem A is stronger in two ways: it gives exact attainment, n/2 − 1, and it is derandomised.
* **The stronger conjecture fell earlier.** Erdős and Rényi (p. 302) also guessed that all
  "Δ graphs", those in which every pair is distinguished by exactly (n−1)/2 vertices, are symmetric.
  Paulus's asymmetric conference graphs of 1973 already refute that. The p. 297 guess, that A(G)
  never attains the bound, is the one refuted by the 25- and 26-vertex computations. No earlier
  attainment of the bound for any n was found.
* **Random diagonal sign switching** as a route to extremal asymmetry was not found anywhere. Nor was
  the elementary remark that every graph in a conference switching class has all pair distances
  n/2 − 1. The nearest items are Spencer's matchings and Babai–Cameron on automorphism groups of
  switching classes of tournaments (Electron. J. Combin. 7 (2000) R38).
* **Related but different measures.**
  - Goldreich and Wigderson's robust self-ordering (CCC 2021; TheoretiCS 2022) measures mismatches
    per moved vertex. Their explicit graphs give A = Ω(n) with an unspecified constant, not
    n/2 − O(1).
  - Kim, Sudakov and Vu (RSA 2002) give first-order defect results for random graphs.

  Neither settles Problem 1.

This is a search result, not a proof of priority.

## 6. What was run

    sha256sum -c SHA256SUMS                                   # all OK
    g++ -O3 -std=c++17 check.cpp -o check && ./check p25_01.txt 22 && ./check p26_01.txt 22   # exit 0, identical logs
    python3 scripts/switch_sample.py 40 7                     # 160 random switchings + 4 controls, exact A
    python3 scripts/switchclass.py                            # exact symmetric members and regular members, 26 points

plus the Python checks quoted above: input identity with Spence's files, the two permutation costs,
the Hadamard recursions, the tournament edit path, and anchor reconstruction.

## 7. Addendum (30 November 2026): the transfer problem of section 4

Section 4 showed why Theorem C cannot be transferred by counting. Strongly regular members are too
few in their switching classes. THEORY.md Part V takes a different route for the geometric
families. A near-symmetry of a strongly regular graph G is a pair of strongly regular graphs, G and
σG, on one vertex set. When G is a Latin square graph or a Steiner triple block graph, both are
collinearity graphs of designs.

The minimum-trade lemma (V.4) shows that two different such designs differ in at least twice the
vertex-swap cost. So every asymmetric graph in these families is swap-tight:
- Latin square graphs of order ≥ 7;
- Steiner triple block graphs on ≥ 19 points;
- Latin square graphs from m − 2 MOLS of order ≥ 6m³.

By Neumaier's theorem this covers all but finitely many strongly regular graphs with smallest
eigenvalue −3. The proof is deterministic and uses no genericity.

Conference graphs remain outside, for a structural reason: their trade spectrum contains trades
smaller than a vertex swap (Part I, T3). For them swap-tightness is the same statement as attaining
the Erdős–Rényi bound. It holds for every graph computed: all asymmetric ones on 25, 29 and 37
vertices, and every graph tested on 41, 45 and 49.
