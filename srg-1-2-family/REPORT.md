# Strongly regular graphs with λ = 1, μ = 2: where the factor seven comes from

First investigation, 1 December 2026. This covers the whole family: the five feasible parameter
sets, their historical origin, and how the realized branch differs structurally from the open one.
The 99-vertex case is treated as one member of the family, not as the object of study.

Code and data: `code/` and `data/` next to this file. Section 9 says how to reproduce each claim.
Novelty was checked against the archive `amazing-source/conway99-map` (catalogue of 19,341 items,
project notes, map). Section 8 lists what was already there.

---

## 0. Summary

**Established here (proofs in the text, computations reproducible):**

1. **Two master families.** The five sets are exactly where two larger families meet:
   - the *Moore-type* family λ = μ − 1, where Δ divides 16μ² − 1;
   - the *Hamming-ball* family μ = 2, λ = q − 2, where v = |B₂(H(n,q))|.

   Our family is q = 3, μ = 2, and 63 = 16·2² − 1 = 7·9.
2. **The eigenvalue equation is Lloyd's polynomial.** For every n and q, the quadratic satisfied by
   the eigenvalues of an SRG with Hamming-ball parameters is, after θ = n(q−1) − q·w, the Lloyd
   polynomial of a putative perfect 2-error-correcting code of length n. For q = 3 the Lloyd zeros
   are integers exactly when 3 | Δ. So the open branch is **not homogeneous**:
   - Δ = 7 fails Lloyd's condition;
   - Δ = 21 and Δ = 63 satisfy it and fail only the sphere-packing condition (v is not a power of 3).
3. **Seven marks "not a power of three" (elementary proof).** If 7 | Δ then v is not a power of 3.
   The reason is that the order of 3 modulo 7 is 6, which is even, and an even exponent is ruled out
   by factoring 3^{2j} − 1. No Ljunggren-type theorem is needed. Within the family:
   7 | Δ ⟺ v ∉ {3ᵐ}.
4. **Every known construction mechanism has an arithmetic filter that lands exactly on Δ ∈ {3, 9}:**
   - Hamming quotients (known: Makhnev 1988, archive L1);
   - abelian Cayley graphs (Ma's partial-difference-set theorem plus 7 ∤ 2n²+1);
   - regular spreads. The spread quotient forces Δ ∈ {1, 3, 9} for *every* odd Δ, not only for Δ | 63.

   The factor 7 is the direct cause of failure only in the spread mechanism. In the other two it is a
   symptom of v ≠ 3ᵐ.
5. **A mechanism-free invariant that every known member has: F₃-affinity.** Every known graph in the
   family (the 3×3 grid and all eight known SRG(243,22,1,2)) admits a bijection onto AG(m,3) that
   sends every line (triangle) to an affine line. This was decided intrinsically, from the line-null
   F₃-functions of the graph, and certified with explicit coordinates. F₃-affinity forces v = 3ᵐ,
   hence 7 ∤ Δ. Seven of the eight graphs are *not* translation-invariant: their local direction
   sets vary from point to point. So they are partial quadrangles fully embedded in AG(5,3) that are
   not linear representations, the case the embedded-geometry literature describes as open.
6. **An F₃-spectral lemma.** If φ : V → F₃ sums to zero on every line, then A·ω^φ = (3tₓ − n)·ω^φ
   pointwise, where tₓ is the number of lines through x on which φ is constant. Two consequences:
   - uniform such labellings are eigenvectors, which requires n + θ ≡ 0 (mod 3);
   - for F₃-affine graphs this gives a "two-weight on average" theorem that generalises the
     two-weight-code ↔ SRG correspondence to twisted graphs.
7. **Controls.**
   - In the binary sister family (λ = 0, μ = 2) the analogous "power of q" pattern is false: the
     Gewirtz graph has v = 56.
   - In the Moore family (μ = 1), Δ = 5 is realized (Hoffman–Singleton).
   - The archive's non-SRG "cousins" with the same local rules include graphs whose line-null
     F₃-functions separate points although v is not a power of 3.

   So the local axioms alone do not force an F₃-structure.

**Not established:** existence or non-existence of any graph in the open branch. The statement
"every nontrivial SRG(v,k,1,2) has spectral gap a power of 3" is neither proved nor refuted.

**Answer to the fundamental question, as far as the evidence goes.** The separation is *exactly*
the separation between parameter sets that admit an F₃-affine realization and those that do not.
Every known construction (coset graphs, covers of the Brouwer–Haemers graph, tri-Cayley graphs,
trades) produces F₃-affine graphs. The observed pattern is therefore fully explained by the
construction mechanisms, and F₃-affinity is the precise form of that explanation. Whether
F₃-affinity is *forced* by the axioms is the real question. Nothing proves it, and both sister
families show that the analogous structure is not forced there. The precise intermediate target
this suggests is in section 7.

---

## 1. Where the five parameter sets come from

### 1.1 The derivation

Let Γ be an SRG(v,k,1,2).

- Every edge lies in exactly one triangle, so the triangles ("lines") partition the edges, k = 2n,
  and every vertex lies on n lines.
- Counting edges between Γ(x) and Γ₂(x): k(k−2) = 2(v−k−1), so **v = 1 + k²/2 = 2n² + 1**.
- The eigenvalues r > s on 1^⊥ are the roots of θ² + θ − (k−2) = 0. So Δ := r − s satisfies
  Δ² = 4k − 7 = 8n − 7, with r = (Δ−1)/2 and s = −(Δ+1)/2. (The conference case gives only v = 9,
  which is the same graph.)
- The multiplicity difference is 2n(n−2)/Δ. Since 64·n(n−2) ≡ −63 (mod Δ) and Δ is odd,
  **Δ | 63 = 7·9**. That gives Δ ∈ {1, 3, 7, 9, 21, 63}. Δ = 1 is the triangle K₃.

| Δ | n | k | v | r, s | f, g | status |
|---|---|---|---|---|---|---|
| 3 | 2 | 4 | 9 = 3² | 1, −2 | 4, 4 | 3×3 grid, unique |
| 7 | 7 | 14 | 99 = 3²·11 | 3, −4 | 54, 44 | open (Conway) |
| 9 | 11 | 22 | 243 = 3⁵ | 4, −5 | 132, 110 | 8 known graphs (not unique) |
| 21 | 56 | 112 | 6273 = 3²·17·41 | 10, −11 | 3280, 2992 | open |
| 63 | 497 | 994 | 494019 = 3⁵·19·107 | 31, −32 | 250914, 243104 | open |

### 1.2 Two master families

**(a) The Moore-type family λ = μ − 1.** Here A² + A = (k − μ)I + μJ. The same computation gives
Δ² = 4k − 4μ + 1 and Δ | (4μ−1)(4μ+1) = 16μ² − 1. Computed list (`code/families.py`, part A):

| μ | 16μ²−1 | feasible (Δ: parameters) | known |
|---|---|---|---|
| 1 | 15 = 3·5 | 3: (10,3,0,1); 5: (50,7,0,1); 15: (3250,57,0,1) | Petersen, Hoffman–Singleton; 57 open |
| 2 | 63 = 3²·7 | 3, 7, 9, 21, 63: our five | 9, 243 |
| 3 | 143 = 11·13 | 11: (364,33,2,3); 13: (676,45,2,3); 143: (8721076,5115,2,3) | not checked here |
| 4 | 255 = 3·5·17 | 3: (10,6,3,4); 5: (26,10,3,4); 15, 17, 51, 85, 255 | T(5), Paulus graphs, ... |
| 6 | 575 = 5²·23 | 5: (25,12,5,6); 23; 25; 115; 575 | Paley(25), ... |

Two divisors are always present:
- Δ = 4μ − 1 gives k = μ(4μ−1) and v = 1 + μ(4μ−1)². This is Petersen (μ = 1) and the 99-graph (μ = 2).
- Δ = 4μ + 1 gives k = μ(4μ+3) and v = 1 + μ(4μ+3)². This is Hoffman–Singleton (μ = 1) and the
  243-graph (μ = 2).

So inside the Moore-type family:
- the open 99-graph sits where **Petersen** sits;
- BvLS sits where **Hoffman–Singleton** sits;
- 494019 sits where the missing **Moore graph of degree 57** sits (the top divisor Δ = 16μ² − 1).

This is a parameter-level analogy only. It does show that in the closest sister family the realized
gaps are {3, 5}, so there "Δ is a power of a fixed prime" fails.

**(b) The Hamming-ball family μ = 2, λ = q − 2, k = n(q − 1).** Then

v = 1 + n(q−1) + C(n,2)(q−1)² = |B₂(H(n,q))|,

the size of a radius-2 ball of the q-ary Hamming graph. Feasible sets (`families.py`, part B):

| q | λ | feasible n (v) | v = qᵐ? | known |
|---|---|---|---|---|
| 2 | 0 | 2 (4), 5 (16), 10 (56), 26 (352), 37 (704), 50 (1276), 82, 101, ... (many more) | only 4, 16 | C₄, Clebsch, **Gewirtz (56)**; rest open |
| 3 | 1 | 2 (9), 7 (99), 11 (243), 56 (6273), 497 (494019) | only 9, 243 | 9, 243 |
| 4 | 2 | 2 (16) | yes | 4×4 grid, Shrikhande |
| 5 | 3 | 2 (25), 28 (6161), 77 (47125) | only 25 | 5×5 grid |

Our family is q = 3: the only q for which the Hamming-ball family is also Moore-type (λ = μ − 1).

### 1.3 The geometry

The lines make Γ the collinearity graph of a partial quadrangle PQ(2, t, 2) in Cameron's sense
(1975): lines of size 3, t + 1 = n lines per point, and no triangles of lines. Here

t = n − 1 = (Δ² − 1)/8 = T_{(Δ−1)/2}, a triangular number: 1, 6, 10, 55, 496.

### 1.4 The local picture is a ternary Hamming ball

From any vertex x:
- the n lines through x play the role of coordinates;
- the two points on each line play the role of the two non-zero symbols;
- Γ₂(x) is in bijection with the non-collinear pairs of neighbours of x (μ = 2 with non-adjacent
  common neighbours), which correspond to the weight-2 words.

So v = 1 + 2n + 4·C(n,2) is the identity |B₂(H(n,3))| = 2n² + 1. Every SRG(v,k,1,2) is, seen from
any vertex, a perfect 2-error-correcting ternary code "without an ambient space". (This local
statement is in the archive: `lean/Conway99/Ball.lean`, Hamming picture.)

---

## 2. The perfect-code dictionary

Write Ψ₂(x) = K₂(x − 1; n − 1, q) for Lloyd's polynomial of a perfect 2-code of length n over q
symbols, where K_j are the Krawtchouk polynomials.

**Theorem 2.1 (Lloyd identity).** For all n, q, with k = n(q−1), λ = q − 2, μ = 2:

Ψ₂((k − θ)/q) = ½ (θ² − (λ − μ)θ − (k − μ)).

So the eigenvalues θ of any SRG with Hamming-ball parameters are exactly θ = n(q−1) − q·w, where w
runs over the Lloyd zeros. (Checked symbolically in n and q: `code/lloyd.py`.)

For a coset graph of a perfect code, the w are the weights of the dual code and the multiplicities
are its weight distribution. The identity says the SRG axioms *reproduce Lloyd's polynomial* whether
or not a code exists.

**Corollary 2.2 (q = 3).** The Lloyd zeros are w± = ((Δ ± 1)² + 8)/12. They are integers ⟺ 3 | Δ.

| Δ | Lloyd zeros | sphere-packing v = 3ᵐ | SRG integrality Δ \| 63 |
|---|---|---|---|
| 3 | 1, 2 | yes | yes |
| 9 | 6, 9 | yes | yes |
| 7 | 11/3, 6 | **no** | yes |
| 21 | 34, 41 | **no** | yes |
| 63 | 321, 342 | **no** | yes |

So the factor 7 lumps together two different deficiencies:
- Δ = 7 is not even *spectrally* a Hamming quotient: its eigenvalue 3 is not an eigenvalue of H(7,3);
- Δ = 21 and Δ = 63 are spectrally compatible with H(56,3) and H(497,3) (r = 2n − 3·34,
  s = 2n − 3·41, and so on) and fail only because v does not divide 3ⁿ.

**Remark 2.3 (the sphere-packing equation in isolation).** 2n² + 1 = 3ᵐ is the same as
(3ᵐ − 1)/2 = n². The number of points of PG(m−1, 3) must be a square. By Ljunggren (1943) (see
Leu–Li, Proc. AMS 2003), the only solutions are n = 1, 2, 11. These are Δ = 1, 3, 9: exactly the
realized sets. The sphere-packing condition knows nothing about eigenvalue multiplicities, yet its
solution set {1, 2, 11} sits inside the SRG-feasible set {1, 2, 7, 11, 56, 497}. (Checked for
m ≤ 3000 in `code/checks.py`.)

---

## 3. Why seven marks "not a power of three"

**Theorem 3.1.** Let Γ be an SRG(v,k,1,2) (or only assume Δ² = 4k − 7 and v = 1 + k²/2). If 7 | Δ,
then v is not a power of 3.

*Proof.*
1. 4k = Δ² + 7 ≡ 0 (mod 7), so 7 | k = 2n and 7 | n. Hence v = 2n² + 1 ≡ 1 (mod 7).
2. Suppose v = 3ᵐ. The order of 3 modulo 7 is 6, so 6 | m. Write m = 2j.
3. Then 2n² = 3^{2j} − 1 = (3ʲ − 1)(3ʲ + 1), and the two factors have gcd 2.
4. If j is odd: v₂(3ʲ − 1) = 1 and v₂(3ʲ + 1) = 2. The odd parts are coprime squares, so
   (3ʲ + 1)/4 = b². Then 3ʲ = (2b − 1)(2b + 1), and two powers of 3 differing by 2 give b = 1, j = 1.
5. If j is even: v₂(3ʲ + 1) = 1, so 3ʲ − 1 = 2^{2e}b² = c². But 3ʲ = (3^{j/2})² cannot be one more
   than a non-zero square.
6. So m = 2 and n = 2, contradicting 7 | n. ∎

**Corollary 3.2.** Within the family, 7 | Δ ⟺ v is not a power of 3 ⟺ Δ ∉ {3, 9}. The reverse
implication is the list itself, since Δ | 63.

So "the factor seven" is, arithmetically, the shadow of "v is not a power of three", and the bridge
is the even order of 3 modulo 7. Any mechanism that forces v = 3ᵐ automatically excludes the
7-branch, and conversely. Section 4 shows that every known mechanism forces v = 3ᵐ.

---

## 4. Construction mechanisms and their arithmetic filters

### 4.1 Hamming quotients (perfect codes)

If every two intersecting lines span a 3×3 grid and the structure closes up, Γ is a quotient of
H(n,3) by a group acting freely. The orbit of a vertex is a perfect 2-code, so v | 3ⁿ.

Known: Makhnev, Mat. Zametki 44(5) (1988), Thm 2; archive item L1 (S050-9, S066-127) by a covering
argument. With Tietäväinen–van Lint / Zinoviev–Leontiev and the uniqueness of the ternary Golay code
(Delsarte–Goethals 1975), the quotients are exactly the 3×3 grid and BvLS.

*Filter:* v = 3ᵐ.

### 4.2 Abelian Cayley graphs (partial difference sets)

**Theorem 4.1** (a standard property of nontrivial partial difference sets: v and Δ have the same
prime divisors; see Ma's 1994 survey and De Winter–Wang. Self-contained proof below for the
direction used). Let Γ = Cay(G, D) be a
primitive SRG with integer eigenvalues on an abelian group G. Then every prime p | v divides Δ.

*Proof.*
1. Write G = P × Q with P the Sylow p-subgroup, and characters χ = αβ with α ∈ P̂, β ∈ Q̂.
2. The values α(g) are p-power roots of unity, so α(g) ≡ 1 modulo a prime 𝔭 above p. Hence
   χ(D) ≡ β(D) (mod 𝔭). Both sides are rational integers, so χ(D) ≡ β(D) (mod p).
3. Suppose p ∤ Δ, so r ≢ s (mod p).
   - For β ≠ 1, both χ(D) and β(D) lie in {r, s}, so they are equal.
   - For β = 1 and α ≠ 1, χ(D) ≡ k (mod p), which pins down one value θ₀ ∈ {r, s}.
4. Fourier inversion at g = (u, w) with u ≠ 1: the sum over α kills every term except the
   correction at the trivial character. So 1_D(g) = (k − θ₀)/v.
5. Primitivity gives 0 < k − θ₀ ≤ k − s < v, so 1_D(g) is strictly between 0 and 1. Contradiction. ∎

`code/checks.py` confirms the theorem on K₆ × K₆ (Z₆²) and on the Shrikhande graph (Z₄²). It also
confirms that it fails, as it must, for the imprimitive octahedron on Z₆.

**Corollary 4.2.** An abelian Cayley SRG(v,k,1,2) has v = 3ᵐ, hence Δ ∈ {3, 9}.

*Proof.* The primes of Δ lie in {3, 7}. Also 7 ∤ 2n² + 1, because 2n² ≡ −1 (mod 7) would need
n² ≡ 3, and 3 is not a square mod 7. So v is a power of 3, and Theorem 3.1 applies. ∎

(Goryainov–Krotov, DCC 2026, show BvLS is the only Cayley SRG(243,22,1,2) on F₃⁵.)

### 4.3 Regular spreads (triple covers)

A regular spread partitions V into lines, any two joined by 0 or 3 edges. The quotient is an
srg(v/3, k−2, 1, 6) with eigenvalues shifted by −2, so it has the **same Δ**. (Archive: S043-44,
note 165. Checked here: the direction spread of BvLS gives exactly SRG(81,20,1,6) = Brouwer–Haemers,
with eigenvalues 2, −7.)

**Theorem 4.3.** If a graph with λ = 1, μ = 2 and Δ² = 4k − 7 (Δ odd, *any*) has a regular spread,
then Δ ∈ {1, 3, 9}.

*Proof.*
1. The quotient's multiplicity numerator is 2(k−2) − 5(v/3 − 1) = −(5Δ² + 27)(Δ² − 1)/96, and it
   must be divisible by Δ.
2. Write Δ = 3ᵃm with gcd(m, 6) = 1. Then m divides (5Δ²+27)(Δ²−1) ≡ −27 (mod m), so m = 1.
3. For the 3-part, we need v₃((5Δ²+27)(Δ²−1)) ≥ a + 1. This valuation is 2 for a = 1 and 3 for
   a ≥ 2, so a ≤ 2. ∎

(Exhaustive check over odd Δ ≤ 20000 in `families.py`, part D, gives exactly {1, 3, 9}. The archive
had the three non-integral cases; the statement for all Δ is new here as far as the index shows.)

In this mechanism **the factor 7 is the cause**: the quotient multiplicities for Δ = 7, 21, 63 have
denominator exactly 7 (180/7, 9020/7, 621984/7).

### 4.4 Summary of the filters

| mechanism | filter | why 99 fails | why 6273 fails | why 494019 fails |
|---|---|---|---|---|
| Hamming quotient | v = 3ᵐ (Ljunggren) | 11 \| v | 17, 41 \| v | 19, 107 \| v |
| abelian Cayley | rad(v) \| Δ | 3, 11 ∤ 7 | 17 ∤ 21 | 19 ∤ 63 |
| regular spread | Δ \| 9 (Thm 4.3) | 7 | 7 | 7 |
| spectral Hamming cover (Lloyd) | 3 \| Δ | 3 ∤ 7 | passes | passes |
| rank 3 group | classification | none | none | none |

Three logically independent filters cut out the same subset {3, 9}. Theorem 3.1 explains why they
must agree on the family.

---

## 5. Anatomy of the realized branch

### 5.1 The eight known SRG(243,22,1,2)

The archive holds eight graphs (`data243/`): BvLS, its "twin", Γ₃ and Γ₄ (covers of
Brouwer–Haemers), three "trade" graphs and a "tri-Cayley" graph. Brouwer's table now records
(243,22,1,2) as "not unique". Verified independently here (`code/verify243.py`):
- all eight are SRG(243,22,1,2);
- they are pairwise non-isomorphic (bliss canonical forms);
- |Aut| was computed with bliss.

| graph | \|Aut\| | line pairs spanning a 3×3 grid | flat vertices | dim K | F₃-affine | distinct direction sets | uniform F₃-classes (r-type, s-type) |
|---|---|---|---|---|---|---|---|
| BvLS | 3849120 | 13365/13365 | 243 | 12 | yes | 1 | 66, 55 |
| Γ₄ | 3888 | 7533 | 0 | 8 | yes | 2 | 54, 43 |
| tri-Cayley | 2916 | 6075 | 0 | 6 | yes | 3 | 45, 40 |
| twin | 4320 | 3645 | 3 | 8 | yes | 31 | 30, 10 |
| Γ₃ | 864 | 5589 | 0 | 7 | yes | 81 | 42, 31 |
| trade 108 | 108 | 4131 | 0 | 6 | yes | 6 | 33, 28 |
| trade 108b | 108 | 4617 | 0 | 6 | yes | 4 | 42, 31 |
| trade 162 | 162 | 4131 | 0 | 6 | yes | 6 | 33, 28 |

Reading the table:
- Only BvLS is a Hamming quotient. Five graphs have |Aut| not divisible by 243, so they are not
  vertex-transitive and not Cayley.
- So the *realized parameter set* Δ = 9 already contains twisted, spread-free, low-symmetry graphs.
  Non-Hamming-ness is not an obstruction by itself. This is why "grid-fullness" (archive conjecture
  F2) cannot be the explanation.
- "Distinct direction sets" depends on the chosen coordinates whenever several exist (Γ₃, Γ₄, twin).

### 5.2 F₃-labellings and eigenvectors

Let K be the space of φ : V → F₃ with φ(a) + φ(b) + φ(c) = 0 on every line. A line on which such a φ
is not constant takes all three values.

**Lemma 5.1.** For φ ∈ K and ω = e^{2πi/3}: (A ω^φ)(x) = (3tₓ − n)·ω^{φ(x)}, where tₓ is the number
of lines through x on which φ is constant.

*Proof.* A constant line contributes 2ω^{φ(x)}. A transversal line contributes
ω^{φ(x)+1} + ω^{φ(x)+2} = −ω^{φ(x)}. ∎

**Corollary 5.2.** If tₓ ≡ t is constant and φ is non-constant, then ω^φ is an eigenvector with
eigenvalue θ = 3t − n ∈ {r, s}. So t = (n + θ)/3 must be an integer. Its level sets form an
equitable 3-partition into parts of size v/3. Each part is "line-closed" (every line lies in one
part or meets all three).

- 3 | Δ ⟺ both eigenvalues admit such classes.
- For Δ = 7, only θ = s (t = 1) is possible. A 99-graph can never carry an F₃-class of r-type.

In BvLS the uniform classes are exactly the 121 hyperplane partitions of F₃⁵, and they span both
eigenspaces exactly: 66 = f/2 and 55 = g/2. All eight 243-graphs carry dozens of uniform classes of
**both** types (table above). Lemma 5.1 is verified numerically on every enumerated φ in
`code/f3spectral.py`.

### 5.3 F₃-affinity

**Definition.** Γ is *F₃-affine* if there is a bijection V → F₃ᵐ mapping every line to an affine
line (three points with sum 0).

The coordinates of such a map lie in K, so the property is decidable from K alone: some
m-dimensional linear quotient of the evaluation map ev : V → F₃^{dim K − 1} must be injective
(`code/f3affine.py`, exhaustive over subspaces). Equivalently, the partial quadrangle is fully
embedded in AG(m,3) with all points used. Every point x then has a *direction set* D(x) of n points
of PG(m−1,3).

**Observation 5.3 (computation, certified).** All nine known graphs of the family are F₃-affine.
- The 3×3 grid and all eight 243-graphs.
- Explicit coordinates are stored in `data/f3coords/`. The check verifies bijectivity and that all
  891 lines are affine, and a one-entry corruption of the coordinates fails the check
  (`code/affine_certificates.py`).
- For four graphs, ev itself is already a bijection onto AG(5,3) (dim K = 6).

**Observation 5.4.** In seven of the eight graphs, *every* D(x) has the hyperplane-intersection
pattern {2⁵⁵, 5⁶⁶} of the Golay 11-set (the projective two-weight set behind BvLS).
- These graphs are patchworks of local Golay linear representations: locally each looks like BvLS,
  but the directions turn from point to point.
- In the twin (with the coordinates found), 63 points are of Golay type and 180 are not.

**Proposition 5.5 (two-weight on average).** In an F₃-affine SRG(3ᵐ, 2n, 1, 2), for every non-zero
c ∈ (F₃ᵐ)*, let τ_c be the average over x of |D(x) ∩ c^⊥|. Then

(n + s)/3 ≤ τ_c ≤ (n + r)/3,

with equality iff the character ω^{c·x} lies in E_s (respectively E_r).

*Proof.* By Lemma 5.1, ⟨f_c, A f_c⟩ = Σₓ (3t_c(x) − n) = v(3τ_c − n). Since f_c ⊥ 1 and
‖f_c‖² = v, this lies between sv and rv. ∎

For a constant direction field this collapses to t_c ∈ {(n+s)/3, (n+r)/3}, the classical two-weight
characterization (Delsarte; Calderbank–Kantor). Proposition 5.5 is its twisted generalization. On
all eight graphs τ_c fills exactly [2, 5].

**Relation to the literature.**
- De Clerck–Delanote (2004): (0,α)-geometries fully embedded in AG(n,q) with α ≥ 3 are linear
  representations.
- De Feyter (2007): handles α = 2.
- The case α = 1 (which contains the partial quadrangles) is described as open and "very difficult".

The seven twisted graphs give PQ(2,10,2) fully embedded in AG(5,3) that are not linear
representations, since translations would make them Cayley.

---

## 6. Controls from sister structures

- **Binary family (λ = 0, μ = 2).**
  - The perfect-code members are n = 2 and n = 5 (v = 4 and 16). The binary sphere-packing solution
    n = 90 (v = 2¹²) is not even SRG-feasible.
  - The Gewirtz graph (n = 10, v = 56) exists and is not a cube quotient. It comes from S(3,6,22),
    that is, from the *other* perfect code (binary Golay).
  - So the analogous "power of q" law is false in the nearest sister family, and the local
    Hamming-ball structure alone cannot force it.
  - For q = 2 the line condition is vacuous (lines are edges), so there is no binary analogue of
    F₃-affinity. The λ = 1 lines are what make the F₃-linear structure intrinsic in our family.
- **Moore family (μ = 1).** Realized gaps {3, 5}. The prime 5 does not obstruct.
- **Local-family cousins (archive; degree 2d, λ = 1, μ ∈ {0, 2}, not SRGs).** Line-null F₃-functions
  computed here (`code/cousins_and_directions.py`):
  - 20-vertex cousin: dim K = 5, separating points;
  - 42- and 60-vertex cousins: dim K = 7 and 10, separating points;
  - 39-vertex cousins: dim K = 2, not separating;
  - H(3,3): dim K = 8.

  So *injective* F₃-embedding does not force v = 3ᵐ, and the local rules do not force any F₃-structure
  at all. Only the bijective (affine-closed) version forces a power of 3.

---

## 7. Assessment, and the target this suggests

**What the evidence supports.**
1. The power-of-3 / factor-7 separation coincides with the reach of every identified construction
   mechanism. Each mechanism has its own arithmetic filter, and Theorem 3.1 explains why they agree.
2. Every known graph of the family is F₃-affine. That property alone implies the separation
   (v = 3ᵐ ⇒ 7 ∤ Δ). Every known construction route builds graphs inside AG(m,3):
   - coset graphs;
   - triple covers of the Brouwer–Haemers graph (itself a Cayley graph on F₃⁴);
   - tri-Cayley graphs over Z₃⁴;
   - affine trades.

   The archive already suspected the AG(5,3) structure to be "a probable artefact (the 4 graphs were
   built so)". The intrinsic test here confirms that all eight are affine, the twin included.
3. No intrinsic, mechanism-independent obstruction to the open branch is known. The prime 7 does not
   correspond to a single geometric phenomenon across the branch:
   - the archive's distinctive 99-features occur only at Δ = 7, or at Δ ∈ {3, 7}: orthogonal line
     frames in E_s, the eigenvalue coincidence with H(7,3), the Lloyd failure;
   - they do not occur at Δ = 21 or 63.

**Equivalent forms of the statement to be decided.** Within the family:

Δ is a power of 3 ⟺ 7 ∤ Δ ⟺ v is a power of 3 ⟺ the parameters admit a regular spread ⟺ the
parameters admit an abelian Cayley realization.

**A sharper conjecture suggested by the anatomy (not a result).**
> **F₃-affine conjecture.** Every SRG(v,k,1,2) is F₃-affine.

It implies the power-of-3 statement, by Theorem 3.1. It is true for all nine known graphs. It is
strictly stronger: it also predicts that *every* SRG(243,22,1,2) embeds in AG(5,3) with affine lines.
The 243 case is the place where it can be tested.
- **A non-affine SRG(243,22,1,2)** would show that the family supports constructions outside the
  F₃-affine world. That would remove the only structural reason in hand to expect the 7-branch to be
  empty.
- **A proof that every SRG(243,22,1,2) is F₃-affine** would be a genuine rigidity theorem, and the
  first mechanism-free reason to believe the conjecture.

Either outcome is informative, and the question is finite.

**Concrete next steps (none of them repeats the archive's 99-specific campaigns).**
1. Decide whether a non-F₃-affine SRG(243,22,1,2) exists. Approach: search for line "trades"
   (re-choices of lines on a small vertex set) that leave AG(5,3), starting from the eight graphs.
   This is a local search at v = 243, not at 99.
2. Prove or refute Lemma-level forcing: show that in any SRG(v,k,1,2), K contains a non-constant
   function, that is, rank₃ N < v − 1. For the 99 case, the archive's window 77 ≤ rank₃ N ≤ 98 leaves
   this open. Then decide whether a uniform s-type class (an equitable partition into three
   33-vertex sets, each inducing 11 disjoint lines, all other lines transversal) can exist in a
   99-graph.
3. Extend Proposition 5.5 into a classification of F₃-affine SRG(243,22,1,2) by their direction
   fields. Seven of eight are Golay patchworks. Is every Golay-patchwork direction field realizable,
   and which ones close up?

---

## 8. Novelty ledger (checked against the archive index)

**Already in the archive. Cited, not claimed:**
- Derivation of the five sets (S066-35).
- Partial quadrangles PQ(2,t,2) (S043-44).
- Local Hamming ball (`Ball.lean`).
- Hamming quotient ⇒ v = 3ᵐ (L1; Makhnev 1988).
- The perfect-code mechanism closed for 99 (S049-29).
- Gewirtz used as a control for the grid-full conjecture (S046-78).
- Regular spread ⇔ cover of Brouwer–Haemers, and the three non-integral multiplicities (S043-44,
  S050-195).
- Fixed-point nesting across the family (note 174).
- The eight 243-graphs.
- The AG(5,3) structure of the constructed graphs, noted as a probable artefact (S050-237, S050-197).
- Orthogonal frames and the Hamming coincidence at Δ = 7 (`Frames.lean`, `Hamming.lean`).
- Bounds on rank₃ N for 99 (S046-104).

**Not found in the index (searched terms: Lloyd, Krawtchouk, Ljunggren, Nagell, sphere packing,
Moufang, Hall triple, affine embedding, linear representation, semipartial, partial difference set,
"mu − 1"):**
- Theorem 2.1 and its consequence, the 7 versus {21, 63} split. The identity is probably folklore in
  Delsarte theory; its use here is new to the archive.
- Theorem 3.1 (elementary 7 ⇒ not a power of 3).
- Remark 2.3 (Ljunggren).
- Corollary 4.2 for the whole family.
- Theorem 4.3 for all odd Δ.
- Lemma 5.1 and Corollary 5.2.
- The intrinsic F₃-affinity test and the certificates for all eight graphs.
- The direction-field data.
- Proposition 5.5.
- The master-family tables.
- The cousin computations of section 6.

Literature novelty beyond the archive was not exhaustively checked.

---

## 9. Reproduction

Python 3 with numpy, sympy, networkx, python-igraph. Graph data: `amazing-source/conway99-map/data243`.

| claim | command (from `code/`) |
|---|---|
| eight graphs: SRG check, non-isomorphism, \|Aut\|, grids | `python3 verify243.py <path>/data243` |
| Lloyd identity (symbolic) | `python3 lloyd.py` |
| master families, filters, spread filter for all odd Δ, 7 ∤ v | `python3 families.py` |
| dim K, rank₃ N, injectivity | `python3 f3embed.py <path>/data243` |
| Lemma 5.1 on all enumerated φ; uniform classes | `python3 f3spectral.py <path>/data243` |
| F₃-affinity decision (exhaustive) | `python3 f3affine.py <path>/data243` |
| explicit coordinates and their verification | `python3 affine_certificates.py <path>/data243 ../data/f3coords` |
| direction sets, Prop. 5.5 bounds, cousins | `python3 cousins_and_directions.py <path-to-conway99-map>` |
| BvLS spread quotient, Ma's theorem controls, Diophantine checks | `python3 checks.py` |

---

## References

- E. R. Berlekamp, J. H. van Lint, J. J. Seidel, *A strongly regular graph derived from the perfect
  ternary Golay code*, in A Survey of Combinatorial Theory, North-Holland 1973.
- P. J. Cameron, *Partial quadrangles*, Quart. J. Math. Oxford 26 (1975).
- A. A. Makhnev, Mat. Zametki 44(5) (1988), Thm 2 (as cited in the archive, S050-9).
- H. A. Wilbrink (1984); M. Behbahani, C. Lam, Discrete Math. 311 (2011): automorphisms of
  SRG(99,14,1,2).
- J. H. Conway, *Five $1,000 problems* (2014).
- W. Ljunggren (1943); M.-G. Leu, G.-W. Li, *The Diophantine equation 2x² + 1 = 3ⁿ*, Proc. AMS 131
  (2003).
- A. Tietäväinen (1973); J. H. van Lint (1975); V. A. Zinoviev, V. K. Leontiev (1973): perfect codes.
  P. Delsarte, J.-M. Goethals, Discrete Math. 12 (1975): uniqueness of the ternary Golay code.
- S. L. Ma, *A survey of partial difference sets*, Des. Codes Cryptogr. 4 (1994); see also S. De
  Winter, Z. Wang, arXiv:1707.08662.
- A. E. Brouwer, W. H. Haemers, *Structure and uniqueness of the (81,20,1,6) strongly regular graph*,
  Discrete Math. 106/107 (1992).
- S. Goryainov, D. Krotov, *Completely regular codes in graphs covered by a Hamming graph*, Des.
  Codes Cryptogr. 94 (2026), arXiv:2411.09698.
- F. De Clerck, M. Delanote, Des. Codes Cryptogr. 32 (2004); P. De Feyter, Des. Codes Cryptogr. 43
  (2007): (0,α)-geometries embedded in affine spaces.
- A. E. Brouwer, tables of strongly regular graphs (accessed December 2026): (243,22,1,2) "not
  unique".
