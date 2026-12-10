# a3-classes: quadratic-form classes over GF(7) / Z_7 (Track A)

Bottom line: the class constraints are **correct, calibrated, and weak**. At g = 36 the class of the pair span
is a coin flip (verified twice), so it removes 50% of rank-22 configurations and nothing more. No hidden
relation, no "always opposite" miracle. Nothing here comes near the factor ~10^12 needed.

## 1. The class of W_v^perp (proved, given Thm 3.2 and 4.2(a))
* V (dim g, the code space, form S) has disc class delta, and is elliptic. Since (-1) is a non-square mod 7,
  elliptic of even dim g means (-1)^(g/2) disc = non-square, so **delta = (-1)^(g/2+1)**:
  g = 34 or 38 gives +1, g = 36, 40, 42 give -1. (Same statement as Thm 3.2; g=36 -> delta=-1, g=38 -> +1.)
* W_v (dim 14) has disc 11*3^6 = 4, a square, so (-1)^7 * disc is a non-square: **W_v is elliptic**.
* Hence disc(W_v^perp) = delta, and W_v^perp is **hyperbolic for every even g** ((-1)^(m/2) delta is always a
  square, algebra: m = g-14). Elliptic + elliptic = hyperbolic, consistent.
* Corollary (proved): for any subspace V0 of W_v^perp that is non-degenerate, **type(V0^perp) = type(V0)**
  (hyperbolic + hyperbolic or elliptic + elliptic = hyperbolic). So at g = 38 (n = 2), V0^perp is a hyperbolic
  plane iff disc(V0) is a non-square; it is an anisotropic plane iff disc(V0) is a square.

## 2. g = 36: disc(V0) of rank-22 pairs
Script `disc.cpp` (symmetric elimination mod 7 of G = -2(E + w w^T); `verify_disc.py` is an independent
second implementation via det of the pivot principal minor with python-flint).
* **Observed**: sign-valid (Lemma 10.5) random configs, 200000 draws, 157k valid:
  rank 22: 67287 non-square, 67439 square (49.94 / 50.06 %). Rank 21: 11234 / 11190. Rank 20: 272 / 234.
  Without the sign filter (100k draws, `disc_nosignfilter_100k.txt`) same 50/50.
* The 800 repo configs `rank22_random800.txt`: 419 non-square / 381 square; the two implementations agree
  on all 800 (and on the rank).
* Forced class at g = 36 is delta = -1 (non-square, hyperbolic V0). **So the necessary condition
  "disc(V0) nonsquare" keeps ~50% of rank-22 configurations**, removes ~50%. It is not always the same
  class; no spectacular outcome. (Heuristic reason: disc G is essentially the spanning-tree count of
  the 24-vertex transport graph mod 7, which is pseudo-random. Remark after Prop 10.7.)
* `code99_rigidity.cpp`: at r == m it computes `discsq` but **never compares it with the forced class**
  (deltas = {0}). So the filter is available for free (factor 2 in throughput on ~10^12 configurations),
  but it is redundant for correctness since all tested rank-22 configs die anyway.
* Rank 21 (r = m-1): the missing direction e has e.e = delta/disc(V) forced (proved). The code loops over
  both deltas; passing delta = -1 (g = 36) halves its work. It removes **no** configuration (each has
  exactly one admissible eps), it just halves the search.
* Rank 20 (r = m-2): complement plane type is forced but both plane types represent every residual
  norm, so no filter. A span of dim < m-1 never gives a class filter; three stars span ~31 > m so are
  not constrained by classes at all at g <= 42.

## 3. g >= 38 (n = g-36)
* Proved: type(V0^perp) = type(V0) (above), 50/50 over configurations.
* n = 2: the star-level CSP (10 labels of star P=0) with w_u in the plane, norms 5-|v_u|^2 (options no longer
  forced to norm 5; ~3400 options per label before w, ~24k candidates with w) is **too wide to decide
  cheaply**: `nspace.cpp` (a modified copy of the rigidity code with a plane-valued correction) with
  500 options sampled per label hit the 10^5-node limit for 6/6 configs, with both plane types
  (`nspace_star0_sub500.out`). Inconclusive, no measured difference between the forced and the wrong
  plane. Single-vertex and pair filters from the plane type are vacuous (a hyperbolic or an anisotropic plane
  both represent every value of GF(7); only 0 differs: anisotropic forces w_u = 0 when the target norm is 0).
* **Heuristic**: the class only changes the number of w with prescribed norm per label (8 vs 6) and the allowed
  2x2 Gram classes, so at best a factor O(1) per pair. Strength: weak. Not measured beyond that.

## 4. 7-adic Jordan decompositions (proved unless noted; consistent by construction, no new constraint)
* L_s = U_s (rank 44-g, unimodular) + 7 U_s' (rank g); L_r likewise (54-g, g). det L_s = 9*7^g,
  det L_r = 11*7^g are squares times 7^g, so cls(U_s) = cls(U_s') = delta, and cls(U_r) = cls(U_r').
  Anti-isometry of discriminant forms of L_s, L_r (Z^99 unimodular, glue = Lagrangian) gives
  cls(U_r') = (-1)^g cls(U_s'), so **delta_r = delta**, U_s elliptic (rank 44-g, always), U_r hyperbolic.
  Product check: delta * delta * (hyperbolic 2g glue, disc 1) * <99> = 1. Consistent, independent of g.
* Local: V_Z = Z^84 ∩ V is 7-unimodular, det(M^T M) = 24 * 10^6 * 12^7 ≡ 1 mod 7 (a square), so
  delta_loc(L_3(v)) = delta_loc(L_-4(v)). The ranks are 40-m = 54-g and 30-m = 44-g (Thm 10.9d).
  (Heuristic) the 7-modular part is W_v^perp ≅ V/ker N, of class delta, giving det L_-4(v) = 7^m * square.
  **The local delta is forced to equal the global delta only if the unimodular local part is isometric to
  the global U**, which is not proved. It would not constrain m anyway: ranks are consistent for all m.
* **Calibration (observed)**: BvLS at p = 3 (`calib2.py`, `calib2.out`): the global unimodular part of
  L_s (rank 10, class -1) and L_r (rank 32, class +1) coincide with the local ones of L_-5(v) (rank 10, class -1)
  and L_4(v) (rank 32, class +1): **local = global in rank and class**, supporting delta_loc = delta.
  (At p = 3, M^T M is not invertible, so the "square det(M^T M)" shortcut does not apply there.)

## 5. Calibration of the class identities (`calib1.py`, observed)
* Petersen at 3 (g=4) and the ten srg(26,10,3,4) at 5 (g = 9, 11, 12): det L_s/p^g and det L_r/p^g match the
  product of the Jordan unit classes in every case; cls(U_r') = (-1)^g cls(U_s') in all 11; for even g
  (Petersen, seven graphs with g = 12) cls(V) = cls(U_s'), i.e. "the code space has class delta" holds. For odd g
  the class of V differs by the scale class, as expected. Ellipticity: Petersen V has class -1 mod 3, dim 4:
  elliptic, as predicted by the Milgram argument.
* Class of the pair span at g = 36 is not testable on a real graph (none exists at p = 7).
  The pair-Gram machinery (Prop 10.7) was calibrated by the previous work on BvLS; I did not redo it.

## Assessment
No usable lever. Class conditions give a factor of exactly 2 at g = 36 pairs (rank 22) and a factor 2 in search time at
rank 21; for g >= 38 they enter only through the plane type of V0^perp and are not measurably stronger.
They cannot reach g >= 36 impossibility. Worth keeping as free filters in a 10^12-configuration sweep.

Files: `disc.cpp`, `verify_disc.py`, `file_cpp.txt`/`file_py.txt` (identical per-config outputs),
`jordan.py`, `calib1.py`, `calib2.py`(+`.out`), `nspace.cpp` (+ `patch.py`), `nspace_star0_sub500.out`.
