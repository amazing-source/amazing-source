// rank_simd.h -- lane-parallel rank / determinant class of the Schur complement S (r19-enum36).
// 64 configurations at once: byte lane l of every zmm register belongs to configuration l.
// S (size n = 12 + nR, kept vertices 0..11 first, then the nR non-pivot vertices of the eliminated star) is
// assembled from 12x12 (partner_i, partner_j) tables with vpermi2b, then reduced by a symmetric LDL^T over GF(7):
// a zero pivot (c,c) is repaired by the congruence e_c += t e_j (t in {1,2}, first j with S[c][j] != 0);
// if row c is zero it is a radical direction.  Result per lane: rank S and the product of the nonzero pivots
// (= determinant of the nondegenerate part, up to squares).  GF(7) product a*b = TABLE[8a+b] via vpermb.
#pragma once
#include <immintrin.h>

struct RankSIMD {
  int nR = 1, rkE = 11, detE = 1, n = 13;
  alignas(64) u8 TT[66][256];       // pair (i<j kept) number PIX[i][j]: TT[.][16*p_i + p_j] = S[i][j]
  int PIX[12][12];
  alignas(64) u8 TD[12][64];        // TD[i][p] = S[i][i]
  alignas(64) u8 TX[12][8][64];     // TX[i][r][p] = S[i][12+r]
  static const int NSB = 4;         // sub-batches of 64 lanes, computed back to back (tables stay in L1)
  alignas(64) u8 PB[NSB][12][64];   // partners, per sub-batch, per kept vertex, per lane
  u8 (*P)[64] = PB[0];              // sub-batch used by compute()
  alignas(64) u8 rk[64], dt[64];    // results
  alignas(64) u8 MULT[64], INVT[64], ISQ[64];
  // tag masks of the last compute(): rank G = rkE + rank S; R22 (nonsquare), DISC (square), R21, R20, R19-
  __mmask64 mtag[5];
  __m512i M[20][20];

  void init(const RankTab& RT){
    nR = RT.nR; rkE = RT.rkE; detE = RT.detE; n = 12 + nR;
    if (nR > 8){ fprintf(stderr, "nR too large\n"); exit(1); }
    memset(TT, 0, sizeof TT); memset(TD, 0, sizeof TD); memset(TX, 0, sizeof TX); memset(PB, 0, sizeof PB); P = PB[0];
    { int t = 0; for (int i = 0; i < 12; i++) for (int j = i + 1; j < 12; j++) PIX[i][j] = t++; }
    for (int i = 0; i < 12; i++) for (int j = i + 1; j < 12; j++) for (int p = 0; p < 12; p++) for (int p2 = 0; p2 < 12; p2++) TT[PIX[i][j]][16*p + p2] = RT.H[i][p][j][p2];
    for (int d = 0; d < 64; d++) ISQ[d] = (d < 7) ? issq7[(detE * d) % 7] : 0;
    for (int i = 0; i < 12; i++) for (int p = 0; p < 12; p++){ TD[i][p] = RT.H[i][p][i][p]; for (int r = 0; r < nR; r++) TX[i][r][p] = RT.X[i][p][r]; }
    for (int a = 0; a < 8; a++) for (int b = 0; b < 8; b++) MULT[8*a + b] = (a < 7 && b < 7) ? (a*b) % 7 : 0;
    for (int d = 0; d < 64; d++) INVT[d] = (d > 0 && d < 7) ? inv7[d] : 0;
  }
  static inline __m512i addm(__m512i x, __m512i y){ __m512i s = _mm512_add_epi8(x, y); return _mm512_min_epu8(s, _mm512_sub_epi8(s, _mm512_set1_epi8(7))); }
  static inline __m512i subm(__m512i x, __m512i y){ __m512i s = _mm512_sub_epi8(x, y); return _mm512_min_epu8(s, _mm512_add_epi8(s, _mm512_set1_epi8(7))); }
  // computes rk[l], dt[l] for all 64 lanes (lanes beyond the batch hold stale but valid partners)
  void compute(){
    const __m512i MT = _mm512_load_si512(MULT), IT = _mm512_load_si512(INVT), Z = _mm512_setzero_si512();
    auto mul = [&](__m512i a, __m512i b){ return _mm512_permutexvar_epi8(_mm512_or_si512(_mm512_slli_epi16(a, 3), b), MT); };
    __m512i Pv[12], P16[12];
    for (int i = 0; i < 12; i++){ Pv[i] = _mm512_load_si512(P[i]); P16[i] = _mm512_slli_epi16(Pv[i], 4); }
    for (int i = 0; i < 12; i++){
      M[i][i] = _mm512_permutexvar_epi8(Pv[i], _mm512_load_si512(TD[i]));
      for (int j = i + 1; j < 12; j++){
        __m512i idx = _mm512_or_si512(P16[i], Pv[j]);
        const u8* T = TT[PIX[i][j]];
        __m512i lo = _mm512_permutex2var_epi8(_mm512_load_si512(T), idx, _mm512_load_si512(T + 64));
        __m512i hi = _mm512_permutex2var_epi8(_mm512_load_si512(T + 128), idx, _mm512_load_si512(T + 192));
        M[i][j] = _mm512_mask_blend_epi8(_mm512_movepi8_mask(idx), lo, hi);
      }
      for (int r = 0; r < nR; r++) M[i][12 + r] = _mm512_permutexvar_epi8(Pv[i], _mm512_load_si512(TX[i][r]));
    }
    for (int r = 0; r < nR; r++) for (int r2 = r; r2 < nR; r2++) M[12 + r][12 + r2] = Z;
    __m512i rank = Z, det = _mm512_set1_epi8(1);
    const __m512i one = _mm512_set1_epi8(1), two = _mm512_set1_epi8(2);
    for (int c = 0; c < n; c++){
      __mmask64 need = _mm512_cmpeq_epi8_mask(M[c][c], Z);
      for (int j = c + 1; j < n && need; j++){
        __mmask64 m = need & _mm512_cmpneq_epi8_mask(M[c][j], Z);
        if (!m) continue;
        __m512i twoM = addm(M[c][j], M[c][j]);
        __mmask64 m2 = _mm512_cmpeq_epi8_mask(addm(twoM, M[j][j]), Z);
        __m512i t = _mm512_mask_blend_epi8(m2, one, two);
        __m512i dnew = mul(t, addm(twoM, mul(t, M[j][j])));
        for (int k = c + 1; k < n; k++){ __m512i Mjk = k < j ? M[k][j] : M[j][k];
          M[c][k] = _mm512_mask_mov_epi8(M[c][k], m, addm(M[c][k], mul(t, Mjk))); }
        M[c][c] = _mm512_mask_mov_epi8(M[c][c], m, dnew);
        need &= ~m;
      }
      __m512i d = M[c][c]; __mmask64 nz = _mm512_cmpneq_epi8_mask(d, Z);
      rank = _mm512_mask_add_epi8(rank, nz, rank, one);
      det = _mm512_mask_mov_epi8(det, nz, mul(det, d));
      __m512i inv = _mm512_permutexvar_epi8(d, IT);
      __m512i s[20];
      for (int k = c + 1; k < n; k++) s[k] = mul(inv, M[c][k]);
      for (int i = c + 1; i < n; i++){
        __m512i a8 = _mm512_slli_epi16(M[c][i], 3);
        for (int k = i; k < n; k++) M[i][k] = subm(M[i][k], _mm512_permutexvar_epi8(_mm512_or_si512(a8, s[k]), MT));
      }
    }
    _mm512_store_si512(rk, rank); _mm512_store_si512(dt, det);
    __m512i rg = _mm512_add_epi8(rank, _mm512_set1_epi8((char)rkE));
    __mmask64 m22 = _mm512_cmpeq_epi8_mask(rg, _mm512_set1_epi8(22));
    __mmask64 sq = _mm512_cmpeq_epi8_mask(_mm512_permutexvar_epi8(det, _mm512_load_si512(ISQ)), one);
    mtag[0] = m22 & ~sq; mtag[1] = m22 & sq;
    mtag[2] = _mm512_cmpeq_epi8_mask(rg, _mm512_set1_epi8(21)); mtag[3] = _mm512_cmpeq_epi8_mask(rg, _mm512_set1_epi8(20));
    mtag[4] = _mm512_cmple_epu8_mask(rg, _mm512_set1_epi8(19));
  }
};
