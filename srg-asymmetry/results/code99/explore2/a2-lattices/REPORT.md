# a2-lattices: geometry of numbers for the 99-graph (Track A)

Labels: **P** proved, **O** observed (computation), **H** heuristic. Scripts: `lat.py` (helpers), `t1.py` (BvLS/Paley lattices), `t2.py` (det U_Z), `t3.py` (short vectors), `t4.py`/`run3.py`/`run4.py` (CP-SAT search), `gap.py` (gap table). Disc = Gram determinant.

## 1. Ground truth (BvLS, Paley(9)) [O]
Saturated integer kernels via HNF, LLL via flint.
- BvLS global: L_r (eig 4, rank 132) disc 3^168, L_s (eig -5, rank 110) disc 3^169. Pure 3-powers, no unit part. Minimum norms in the LLL basis: L_r 18 (+-1 vectors, support 18), L_s 30 (+-1, support 30, 15+15).
- BvLS local at v (V = Z^220 ∩ ker M^T, rank 198, disc 2^33 3^20 5^12):
  L_4(v) = V∩ker(A2-4), rank 110, disc 2^33 3^132, min norm 18;
  L_-5(v) = V∩ker(A2+5), rank 88, disc 3^132 5^12, min norm 32 in the LLL basis (30 globally).
  Both 3-parts equal 3^132 = 3^(3·44), 44 = local rank. Not "p^m·unit" with the 99 pattern, because r-s = 9 = 3^2 and 3 | det(MᵀM): the glue has exponent 9. So BvLS tests only the structure (equal p-parts, the 2-part sits in the lattice whose eigenvalue is the sole one in its residue class mod 2, see below), not the exact exponent.
- Paley(9): L_r, L_s both rank 4, disc 81, min norm 4. Local: V has rank 1 (norm 4), lies in the (-2)-eigenspace.
- Local eigenvectors are global ones (P): a vector supported on distance-2 vertices with zero star sums and A2x = λx is exactly a global eigenvector vanishing on N[v]. So L_λ(v) = L_λ ∩ Z^{D2}, and min norm local ≥ global.

## 2. The 99 case: determinants of L_3(v), L_-4(v) [P]
Setup (Thm 10.9 inputs): V_Z = V∩Z^84, N = A2+4I maps V_Z to V_Z, N² = 7N on V (eigenvalues 3, -4), m = rank_7 N.
1. **7-part.** V_Z is the orthogonal complement of U_Z = U∩Z^84 in unimodular Z^84, so det V_Z = det U_Z. U_Z is a finite-index overlattice of col M, with Gram MᵀM, det MᵀM = 2^23 3^8 5^6 (eigenvalues 24, 10^6, 12^7). Smith form of M: 1^13, 2 (O, exact integer Smith), so **det U_Z = 2^21 3^8 5^6** (P/O; the same code reproduces det V_Z = 2^33 3^20 5^12 for BvLS exactly). It is prime to 7.
2. N V_Z ⊂ L_3 and 7·L_3 ⊂ N V_Z (N = 7 on L_3). Since L_3 is saturated, N V_Z ∩ 7V_Z = 7L_3, so [NV_Z : 7L_3] = 7^{rank_7 N} = 7^m. Glue index [V_Z : L_3⊕L_-4] = 7^m. Hence det L_3 · det L_-4 = det V_Z · 7^{2m}.
3. V_Z is 7-unimodular, so the discriminant groups at 7 are anti-isometric, so **v_7(det L_3(v)) = v_7(det L_-4(v)) = m** exactly.
4. **Other primes.** The spectrum of A2 on Z^84 is 12, -2^6, 0^7 (on U; A2M = M(J-I-B)), 3^40, -4^30. Z_p^84 splits orthogonally by residues mod p of the eigenvalues (hence unimodular pieces). At p=2, eigenvalue 3 is alone in its class, so L_3⊗Z_2 is unimodular. At p=3 and p=5, eigenvalue -4 is alone, so L_-4 is unimodular there. Therefore
 **det L_-4(v) = 2^21 · 7^m (rank 30), det L_3(v) = 3^8 5^6 · 7^m (rank 40).** Nothing else is possible: all other primes are unimodular.
5. Consequences: m ≤ 30 and m ≤ 40 from discriminant group rank, i.e. g ≤ 44 (the local analogue of the trivial global bound, weaker than Milgram's 42). The same arguments give det L_s = 9·7^g, det L_r = 11·7^g (known).

## 3. Short-vector lower bounds from λ=1, μ≤2 [P modulo CP-SAT, O]
Relaxation: modelled vertices with edge variables; every edge in ≤1 triangle; non-adjacent pairs ≤2 common neighbours; Σx = 0; eigen-equation at every modelled vertex (outside vertices not forced). CP-SAT proves infeasible: λ=-4 with norm ≤ 13 (n=13, |x|≤3); λ=3 with norm ≤ 11. Feasible: λ=-4, norm 14 (±1 on a 7+7 bipartite 4-regular graph); λ=3, norm 12 (two disjoint 3-regular 6-vertex pieces, ±1).
So **min norm(L_-4) ≥ 14, min norm(L_3) ≥ 12** (O/relaxation; true values are surely larger since outside vertices need zero sums). BvLS: 30 and 18, Paley 4 and 4. Calibration (O): same relaxation with degree 22, |x|≤2, 16 modelled vertices is infeasible for λ=4 and λ=-5, consistent with true minima 18 and 30 (relaxation is sound but not tight).
(Relaxation optimum is realised only by structures whose outside neighbours must also be balanced: heuristic: truth ≥ ~20.)

## 4. The gap, and direction of the lever [P/H]
Mean-norm thresholds below which Hadamard would give det ≤ ∏|b_i|² < det (`gap.py`), with the *exact* local dets:

| m | L_-4(v) rank 30 | L_3(v) rank 40 |
|---|---|---|
| 22 | 6.8 | 4.6 |
| 24 | 7.7 | 5.1 |
| 26 | 8.8 | 5.6 |
| 28 | 10.0 | 6.2 |

(the brief's 4.2 omitted the 2^21 factor; the L_3 number includes 3^8 5^6). Global: g=36: L_s < 5.17, L_r < 3.83; g=42: 6.7, 4.8.
**But the proved minimum norms are ≥ 14 and 12, and in BvLS 30 and 18.** So no independent vectors with product < det exist: Hadamard is satisfied with huge room (log10: forced vectors (A-3I)(e_w-e_u) have norm 42, product 10^71 vs det 9·7^36 = 10^31). The lever is not "nearly" working; it points the wrong way: **large min norm gives g from below, never from above.** Hermite/Minkowski (Blichfeldt γ_n) gives λ1² ≤ 34 (L_s, g=36), 45 (g=42): the shortest vector of L_s is always ≤ 42 anyway (explicit norm 42 vectors); a true min norm >45 would kill every g ≤ 42 and the graph, but norm-42 forced vectors exist, so that route needs min norm ≤ 42 to be contradicted, impossible.
Sublattices of forced vectors: Λ = (A2-3I)V_Z = 7π_{-4}V_Z ⊂ L_-4(v) has index exactly 7^{30-m}, so det Λ = 2^21 7^{60-m}; det L_-4 ≤ det Λ is equivalent to m ≤ 30. Likewise N V_Z ⊂ L_3 gives m ≤ 40. Globally the analogue 7P_sZ_0^99 ⊂ L_s gives g ≤ 44. Any such sublattice built from the integer lattice automatically has det = det L · index², and the index is a power of 7 fixed by the same Smith data, so these sublattices contain no information beyond the dets. Star-corrected vectors 7π_{-4}e_w (norm 49·(P_-4)_{ww}, average 49·30/84 = 17.5) are not integral (denominators 2,3,5); in the lattice sense they give det_7 = 7^{60-m}, again the same relation, with the only content a lower bound m ≳ 9 (heuristic arithmetic).

## 5. Optional
T = J+6I-2A has eigenvalues 77 (1), 14 (E_-4), 0 (E_3): it is 14·P_s + 77·P_1, a lattice determined by (n,k,λ,μ,g) alone; the calibration rule says it adds nothing. Not pursued. Theta/density: only g ≲ 55.

## Verdict
Geometry of numbers with eigenlattices cannot reach g ≤ 34. Exactly proved: dets 2^21·7^m and 3^8·5^6·7^m (local), forcing only m ≤ 30. The Hadamard/Minkowski gap is in the wrong direction: forced vectors are *long*, so they bound g from below. One leftover idea (unverified): a local Milgram/oddity formula on L_-4(v) ⊕ L_3(v) glued along (Z/7)^m, combining the 2-part 2^21 (unknown 2-adic form) with signature 30, might give a parity/mod-4 condition on m; not computed.
