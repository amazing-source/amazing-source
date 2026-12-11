// enum36.cpp -- configuration enumerator for the g = 36 rung of srg(99,14,1,2) (r19-enum36).
// For a list of pair-orbits (x b) it outputs every class of line configurations c = (mu,nu,phi) under
// Gamma0 x S3 (Gamma0 = S6 wr Z2, S3 = <swap, rot>) exactly once, skipping sign-invalid ones (Lemma 10.5),
// and tags each canonical representative by rank/disc of the 24x24 Gram G = (1 - 2A - P0) mod 7.
//
// Canonical representative of a class:
//   K(omega) = id(x,b) = OFF[x]+b if omega listed (type(nu) >= type(mu)), else NPO + id     (total order on pair-orbits)
//   key(phi) = (rank of n1 = phi^-1 nu phi, phi(A_0), ..., phi(A_5)),  A_j = smaller point of the j-th pair of n1
//   rep of a Gamma0-orbit inside omega: (mu_rep, nu_rep, phi) with phi of minimal key
//   rep of a Gamma0 x S3 class: among its <= 6 S3-images, the one with minimal K, then minimal key.
// Enumeration: for each listed orbit (x,b) [rep pair (mu,nu)], phi is enumerated fibre by fibre: n1 = phi^-1 nu phi runs
// over the matchings (Stab(mu,nu)-minimal ones), and the fibre {phi : phi n1 = nu phi} (46080 maps) by a 6-level DFS.
// The pair-orbit of rot(c) (and of swap(rot(c))) depends on n1 only, so whole fibres are dropped by two table lookups;
// rot(swap c), swap(rot(swap c)) are tested at the leaf only when their first transport type can equal x; ties
// (an image in the same pair-orbit) are broken by the image's canonical key.  Sign conditions are pruned in the DFS.
// Double fibres: when those two images must be tested and Stab' is trivial, their pair-orbits depend only on
// nu2 = phi mu phi^-1, so the fibre is split by nu2 (verdict table per orbit) and phi runs over the colour-preserving
// isomorphisms (mu u n1) -> (nu2 u nu); used when >= DFIB_THETA (0.15) of the nu2 are rejected (-nodfib: never).
// Rank/disc: Schur complement on the star of larger Gram rank (tables per orbit), reduced 64 leaves at a time by an
// AVX-512 symmetric LDL^T over GF(7) (rank_simd.h); scalar reference path: SCALAR_RANK=1.
//
// Usage: enum36 [-n NP] [-d data] [-stream] [-nosign] [-noprune] [-fullcheck] [-stage k] [-selftest k] [-count] [listfile]
//   NP = 12 (real case, data file needed) or 6/8/10 (synthetic analogue, all listed orbits if no list file)
//   default output: one "ORB x b ..." line per orbit (tallies R22 DISC R21 R20 R19-, checksum chk = sum of leafhash)
//   -stream      also print every canonical sign-valid leaf as "x b rank tag phi0..phi11" (ORB lines become "#ORB");
//                phi[i] = vertex of X_x' adjacent to vertex i of X_x (leavesR convention); -skipdisc: do not print DISC leaves;
//                -streamtags M: stream only tags with bit set in M (1 R22, 2 DISC, 4 R21, 8 R20, 16 R19-)
//   -nosign      no sign pruning: canonical sign-invalid leaves counted separately (acc_invalid), chk_all over all
//   -noprune     no partial Stab' pruning in the DFS (leaf test only)    -fullcheck  generic canonicity + reference rank at every leaf
//   -stage 1|2|3 stop after DFS+sign | + canonicity/S3 tests | + rank (default)     -count  only count fibres (size measure)
//   -nodfib      plain fibre DFS everywhere (env DFIB_THETA sets the double-fibre threshold)
#include "common.h"

static int STAGE = 3; static bool STREAM = false, NOSIGN = false, NOPRUNE = false, FULLCHECK = false, SKIPDISC = false, FASTSIGN = false;
static u64 TAGSUB = 0;        // -tagsub K: also tally tags of leaves with leafhash % K == 0 (cnt_sub, chk_tag) for bf36 -tagsub K
static inline u64 taghash(u64 hv, int t){ return mix64(hv ^ (0x9E3779B97F4A7C15ULL * (u64)(t + 1))); }
static int STREAMMASK = 31;   // -streamtags MASK: stream only tags whose bit is set (1 R22, 2 DISC, 4 R21, 8 R20, 16 R19-)
static bool NODFIB = false;  // -nodfib: always use the plain fibre DFS (no (n1,nu2) double fibres)
static double DFIB_THETA = 0.15; // double fibres only where at least this fraction of nu2 is rejected (env DFIB_THETA)
static int SELFTEST = 0; static bool SCALAR_RANK = false; static bool SIGNDEBUG = false; static bool COUNTONLY = false; static double CNT_EST = 0; static int EXPER = 0; // EXPER: timing experiments only (1: skip rsc/srsc leaf check, 2: skip tie checks)

// ---------------- orbit tables ----------------
static int NX; static vector<A12> MX; static vector<vector<int>> STABX;
static vector<vector<int>> BREP, BTYPE, BSIZE;
static vector<vector<u16>> ROWB, ROWH;   // per x, per matching m: orbit b of m under Stab_x, h in Stab_x (G0 index) with h m h^-1 = rep_b
static vector<int> G1;                   // per matching m: g (G0 index) with g m g^-1 = MX[type m]
static vector<int> OFF; static int NPO;
static vector<int> PO_X, PO_B, LISTED, KEYO, SWO, SWG;

static void build_orbits(DataFile* D){
  if (D){ NX = D->nx; MX = D->MX;
    for (int x = 0; x < NX; x++) if (MTYPE[mrank(MX[x].data())] != x || D->xty[x] != x){ fprintf(stderr, "type of MX[%d] wrong\n", x); exit(1); } }
  else { NX = PARTS.size(); MX.assign(NX, A12{}); vector<int> got(NX, 0);
    for (int m = 0; m < NMAT; m++) if (!got[MTYPE[m]]){ got[MTYPE[m]] = 1; MX[MTYPE[m]] = MAT[m]; } }
  STABX.assign(NX, {}); BREP.assign(NX, {}); BTYPE.assign(NX, {}); BSIZE.assign(NX, {}); ROWB.assign(NX, {}); ROWH.assign(NX, {});
  for (int x = 0; x < NX; x++){
    for (int g = 0; g < NG0; g++){ u8 t[12]; conjp(G0[g].data(), MX[x].data(), t); if (memcmp(t, MX[x].data(), NP) == 0) STABX[x].push_back(g); }
    ROWB[x].assign(NMAT, 0xFFFF); ROWH[x].assign(NMAT, 0);
    for (int m = 0; m < NMAT; m++) if (ROWB[x][m] == 0xFFFF){
      int b = BREP[x].size(); BREP[x].push_back(m); BTYPE[x].push_back(MTYPE[m]); int sz = 0;
      for (int h : STABX[x]){ u8 t[12]; conjp(G0[h].data(), MAT[m].data(), t); int mm = mrank(t);
        if (ROWB[x][mm] == 0xFFFF){ ROWB[x][mm] = b; ROWH[x][mm] = G0INV[h]; sz++; } }
      BSIZE[x].push_back(sz);
    }
  }
  G1.assign(NMAT, -1);
  for (int x = 0; x < NX; x++) for (int g = 0; g < NG0; g++){ u8 t[12]; conjp(G0[g].data(), MX[x].data(), t); int mm = mrank(t); if (G1[mm] < 0) G1[mm] = G0INV[g]; }
  OFF.assign(NX + 1, 0); for (int x = 0; x < NX; x++) OFF[x+1] = OFF[x] + BREP[x].size(); NPO = OFF[NX];
  PO_X.resize(NPO); PO_B.resize(NPO); LISTED.resize(NPO); KEYO.resize(NPO); SWO.resize(NPO); SWG.resize(NPO);
  for (int x = 0; x < NX; x++) for (int b = 0; b < (int)BREP[x].size(); b++){
    int id = OFF[x] + b; PO_X[id] = x; PO_B[id] = b; LISTED[id] = BTYPE[x][b] >= x; KEYO[id] = LISTED[id] ? id : NPO + id; }
  for (int id = 0; id < NPO; id++){
    int x = PO_X[id], b = PO_B[id]; int m1 = BREP[x][b], y = BTYPE[x][b]; int g = G1[m1];
    u8 t[12]; conjp(G0[g].data(), MX[x].data(), t); int r2 = mrank(t); int b2 = ROWB[y][r2]; int h = ROWH[y][r2];
    SWO[id] = OFF[y] + b2; SWG[id] = g0compose(h, g);
  }
  if (D){ // must coincide with the data file (labels x b used by every downstream engine)
    for (int x = 0; x < NX; x++){
      if (BREP[x].size() != D->MB[x].size() || (int)STABX[x].size() != D->xst[x]){ fprintf(stderr, "orbit count/stab mismatch x=%d\n", x); exit(1); }
      for (int b = 0; b < (int)BREP[x].size(); b++)
        if (memcmp(MAT[BREP[x][b]].data(), D->MB[x][b].data(), 12) || BTYPE[x][b] != D->MBT[x][b] || BSIZE[x][b] != D->MBSZ[x][b]){ fprintf(stderr, "rep mismatch %d %d\n", x, b); exit(1); }
    }
    for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) if (P0[i][j] != pvalf(i, j)){ fprintf(stderr, "P0 != pvalf\n"); exit(1); }
  }
}
// pair-orbit id of (m1,m2) and a G0 element g with g (m1,m2) g^-1 = rep pair
static int pairid(const u8* m1, const u8* m2, int& g){
  int r1 = mrank(m1); int x1 = MTYPE[r1]; int g1 = G1[r1]; u8 t[12]; conjp(G0[g1].data(), m2, t); int r2 = mrank(t);
  g = g0compose(ROWH[x1][r2], g1); return OFF[x1] + ROWB[x1][r2];
}
// cycle shift on B u m:  s m s^-1 = B and s B s^-1 = m
static A12 cycshift(const A12& m){
  A12 s{}; vector<int> seen(NP, 0);
  for (int a0 = 0; a0 < NP; a0++) if (!seen[a0]){
    if (m[a0] == (a0^1)){ s[a0] = a0; s[a0^1] = a0^1; seen[a0] = seen[a0^1] = 1; continue; }
    vector<int> cyc; int a = a0; bool useB = true; // a0 -B- a1 -m- a2 -B- ...
    do { cyc.push_back(a); seen[a] = 1; a = useB ? (a^1) : m[a]; useB = !useB; } while (a != a0);
    for (size_t i = 0; i < cyc.size(); i++) s[cyc[i]] = cyc[(i+1) % cyc.size()];
  }
  A12 B; for (int i = 0; i < NP; i++) B[i] = i^1; u8 t1[12], t2[12]; conjp(s.data(), m.data(), t1); conjp(s.data(), B.data(), t2);
  if (memcmp(t1, B.data(), NP) || memcmp(t2, m.data(), NP)){ fprintf(stderr, "cycshift failed\n"); exit(1); }
  return s;
}
// key(phi) = (rank n1, phi(A_0..A_{NL-1}))
static inline u64 keyof(const u8* phi, const u8* nu){
  u8 pi[12], n1[12]; invp(phi, pi); for (int i = 0; i < NP; i++) n1[i] = pi[nu[phi[i]]];
  u64 k = mrank(n1); for (int P = 0; P < NP; P++) if (P < n1[P]) k = k * 16 + phi[P]; return k;
}

// ---------------- fast rank / disc (Schur complement tables) ----------------
static int rank_small(int n, int M[12][12]){ int A[12][12]; memcpy(A, M, sizeof A); int r = 0;
  for (int c = 0; c < n && r < n; c++){ int pv = -1; for (int i = r; i < n; i++) if (A[i][c]){ pv = i; break; } if (pv < 0) continue;
    if (pv != r) for (int j = 0; j < n; j++) swap(A[r][j], A[pv][j]); int iv = inv7[A[r][c]];
    for (int i = r + 1; i < n; i++) if (A[i][c]){ int f = A[i][c]*iv%7; for (int j = c; j < n; j++) A[i][j] = md7(A[i][j] - f*A[r][j]); } r++; }
  return r; }
// symmetric elimination with hyperbolic pivots: returns rank, det = product of pivots (class of the nondegenerate part)
static int symrank(int n, u8 M[24][24], int& det){
  int alive[24], na = n, rank = 0; det = 1; for (int i = 0; i < n; i++) alive[i] = i;
  while (na > 0){
    int pi = -1; for (int t = 0; t < na; t++) if (M[alive[t]][alive[t]]){ pi = t; break; }
    if (pi < 0){
      int ti = -1, tj = -1; for (int t = 0; t < na && ti < 0; t++) for (int u = t + 1; u < na; u++) if (M[alive[t]][alive[u]]){ ti = t; tj = u; break; }
      if (ti < 0) break;
      int i = alive[ti], j = alive[tj]; int mij = M[i][j], mii = M[i][i], mjj = M[j][j];
      for (int u = 0; u < na; u++){ int k = alive[u]; if (k == i) continue; M[i][k] = (M[i][k] + M[j][k]) % 7; M[k][i] = M[i][k]; }
      M[i][i] = (mii + 2*mij + mjj) % 7; pi = ti;
    }
    int p = alive[pi]; int d = M[p][p]; det = det*d % 7; rank++; int iv = inv7[d]; alive[pi] = alive[--na];
    for (int t = 0; t < na; t++){ int i = alive[t]; if (!M[i][p]) continue; int f = M[i][p]*iv % 7;
      for (int u = 0; u < na; u++){ int j = alive[u]; M[i][j] = (M[i][j] + 49 - f*M[p][j]) % 7; } }
  }
  return rank;
}
static int det11(u8 M[11][16]){ // destroys M
  int det = 1;
  for (int c = 0; c < 11; c++){
    int p = -1; for (int i = c; i < 11; i++) if (M[i][c]){ p = i; break; }
    if (p < 0) return 0;
    if (p != c){ for (int j = c; j < 11; j++) swap(M[c][j], M[p][j]); det = 7 - det; }
    int d = M[c][c]; det = det*d % 7; int iv = inv7[d];
    for (int i = c + 1; i < 11; i++) if (M[i][c]){ int f = M[i][c]*iv % 7; for (int j = c + 1; j < 11; j++) M[i][j] = (M[i][j] + 49 - f*M[c][j]) % 7; }
  }
  return det;
}
struct RankTab {
  bool elimA; int rkE, nR, I[12], R[12], detE;
  u8 X[12][12][12];        // [k][p][r]
  u8 H[12][12][12][12];    // [k][p][k2][p2]
  void build(const A12& mu, const A12& nu){
    int GA[12][12], GB[12][12], C1[12][12];
    for (int i = 0; i < 12; i++) for (int j = 0; j < 12; j++){
      GA[i][j] = i == j ? 5 : md7(1 - 2*(mu[i] == j) - P0[i][j]); GB[i][j] = i == j ? 5 : md7(1 - 2*(nu[i] == j) - P0[12+i][12+j]); C1[i][j] = md7(1 - P0[i][12+j]); }
    int ra = rank_small(12, GA), rb = rank_small(12, GB); elimA = ra >= rb;
    int GE[12][12], GK[12][12], CE[12][12]; // CE[e][k]
    for (int i = 0; i < 12; i++) for (int j = 0; j < 12; j++){ GE[i][j] = elimA ? GA[i][j] : GB[i][j]; GK[i][j] = elimA ? GB[i][j] : GA[i][j]; CE[i][j] = elimA ? C1[i][j] : C1[j][i]; }
    // pivots of GE -> I
    { int A[12][12]; memcpy(A, GE, sizeof A); int r = 0; vector<int> isI(12, 0);
      for (int c = 0; c < 12 && r < 12; c++){ int pv = -1; for (int i = r; i < 12; i++) if (A[i][c]){ pv = i; break; } if (pv < 0) continue;
        if (pv != r) for (int j = 0; j < 12; j++) swap(A[r][j], A[pv][j]); int iv = inv7[A[r][c]]; for (int j = 0; j < 12; j++) A[r][j] = A[r][j]*iv%7;
        for (int i = 0; i < 12; i++) if (i != r && A[i][c]){ int f = A[i][c]; for (int j = 0; j < 12; j++) A[i][j] = md7(A[i][j] - f*A[r][j]); }
        isI[c] = 1; r++; }
      rkE = r; nR = 0; int t = 0; for (int i = 0; i < 12; i++){ if (isI[i]) I[t++] = i; else R[nR++] = i; } }
    // inverse and det of GE[I,I]
    int n = rkE; int Ei[12][12]; { int m[12][24]; for (int a = 0; a < n; a++) for (int b = 0; b < n; b++){ m[a][b] = GE[I[a]][I[b]]; m[a][n+b] = a == b; }
      int det = 1;
      for (int c = 0; c < n; c++){ int pv = -1; for (int i = c; i < n; i++) if (m[i][c]){ pv = i; break; } if (pv < 0){ fprintf(stderr, "singular GE[I,I]\n"); exit(1); }
        if (pv != c){ for (int j = 0; j < 2*n; j++) swap(m[c][j], m[pv][j]); det = md7(-det); } det = det*m[c][c]%7;
        int iv = inv7[m[c][c]]; for (int j = 0; j < 2*n; j++) m[c][j] = m[c][j]*iv%7;
        for (int i = 0; i < n; i++) if (i != c && m[i][c]){ int f = m[i][c]; for (int j = 0; j < 2*n; j++) m[i][j] = md7(m[i][j] - f*m[c][j]); } }
      for (int a = 0; a < n; a++) for (int b = 0; b < n; b++) Ei[a][b] = m[a][n+b]; detE = det; }
    static int col[12][12][12], w[12][12][12]; // [k][p][e], [k][p][i]
    for (int k = 0; k < 12; k++) for (int p = 0; p < 12; p++){
      for (int e = 0; e < 12; e++) col[k][p][e] = md7(CE[e][k] - 2*(e == p));
      for (int a = 0; a < n; a++){ int s = 0; for (int b2 = 0; b2 < n; b2++) s += Ei[a][b2]*col[k][p][I[b2]]; w[k][p][a] = s % 7; }
      for (int r = 0; r < nR; r++){ int s = col[k][p][R[r]]; for (int a = 0; a < n; a++) s -= GE[R[r]][I[a]]*w[k][p][a]; X[k][p][r] = md7(s); }
    }
    for (int k = 0; k < 12; k++) for (int p = 0; p < 12; p++) for (int k2 = 0; k2 < 12; k2++) for (int p2 = 0; p2 < 12; p2++){
      int s = GK[k][k2]; for (int a = 0; a < n; a++) s -= col[k][p][I[a]]*w[k2][p2][a]; H[k][p][k2][p2] = md7(s); }
  }
  // partner[k] = eliminated-side vertex matched with kept vertex k.  rank, disc (1 sq, 0 nonsq, -1 if rank<22)
  inline void eval(const u8* partner, int& rank, int& disc, u64* nslow) const {
    if (nR == 1){
      u8 M[11][16];
      for (int i = 0; i < 11; i++){ const u8* row = &H[i][partner[i]][0][0]; for (int j = 0; j < 11; j++) M[i][j] = row[j*12 + partner[j]]; }
      int d = det11(M);
      if (d){ rank = 22; disc = issq7[detE*d % 7]; return; }
    }
    if (nslow) (*nslow)++;
    u8 S[24][24]; int n = nR + 12;
    for (int r = 0; r < nR; r++){ for (int r2 = 0; r2 < nR; r2++) S[r][r2] = 0; for (int k = 0; k < 12; k++) S[r][nR+k] = S[nR+k][r] = X[k][partner[k]][r]; }
    for (int k = 0; k < 12; k++){ const u8* row = &H[k][partner[k]][0][0]; for (int k2 = 0; k2 < 12; k2++) S[nR+k][nR+k2] = row[k2*12 + partner[k2]]; }
    int det; int rs = symrank(n, S, det); rank = rkE + rs;
    disc = rank == 22 ? issq7[detE*det % 7] : -1;
  }
};
#include "rank_simd.h"
static inline int tagof(int rank, int disc){ return rank == 22 ? (disc == 1 ? 1 : 0) : rank == 21 ? 2 : rank == 20 ? 3 : 4; }
static const char* TAGN[5] = {"R22", "DISC", "R21", "R20", "R19-"};

// ---------------- output buffer ----------------
static char OBUF[1 << 16]; static int OBN = 0;
static inline void oflush(){ fwrite(OBUF, 1, OBN, stdout); OBN = 0; }
static inline void oputs(const char* s){ while (*s){ if (OBN >= (int)sizeof(OBUF) - 1) oflush(); OBUF[OBN++] = *s++; } }
static inline void oputi(int v){ char b[16]; int n = 0; if (v == 0) b[n++] = '0'; while (v){ b[n++] = '0' + v % 10; v /= 10; } if (OBN + n + 1 >= (int)sizeof(OBUF)) oflush(); while (n) OBUF[OBN++] = b[--n]; }

// ---------------- per-orbit enumeration ----------------
struct Tally { u64 acc = 0, cnt[5] = {0,0,0,0,0}, chk = 0, fib = 0, fibv = 0, dfsleaves = 0, nslow = 0, tiechecks = 0, fc_mismatch = 0, fc_leaves = 0, fc_ref = 0,
  acc_inv = 0, chk_all = 0, sign_mismatch = 0, tie_rc = 0, tie_src = 0, tie_rsc = 0, tie_srsc = 0, cnt_sub[5] = {0,0,0,0,0}, chk_tag = 0; };
// Lemma 10.5 sign conditions in closed form (what the DFS prunes): invalid iff some S has
//  (i/ii) phi(S) = S^1 with mu(S) = S^1 or nu(S) = S^1,   (iii) phi(mu(S)) = S and phi(S) = nu(S)
static bool sign_closed(const u8* mu, const u8* nu, const u8* phi){
  for (int S = 0; S < NP; S++){ if (phi[S] == (S^1) && (mu[S] == (S^1) || nu[S] == (S^1))) return false; if (phi[mu[S]] == S && phi[S] == nu[S]) return false; }
  return true; }

struct Orb {
  int x, b, y, id, Kc; A12 mu, nu, s, tp; vector<int> stab; bool tie_sc = false, skip_all = false; RankTab* RT = nullptr;
  bool flat[12];
  // fibre
  A12 n1; int A[6], Ap[6]; vector<int> stabp; vector<A12> stabpg, stabpgi; bool tie_rc, tie_src, need_rsc, need_srsc, fiber_ok;
  u8 Grc[12], Gsrc[12], Gsc[12], psi[12]; int n1rank = 0; int lev[12];
  u8 phi[12], phiinv[12]; unsigned assigned = 0; u64 packed = 0;
  RankSIMD* RS = nullptr; int bcnt = 0; u64 bpack[64 * RankSIMD::NSB];
  vector<int> GL[7];
  Tally T;

  void setup(int x_, int b_){
    x = x_; b = b_; id = OFF[x] + b; y = BTYPE[x][b]; Kc = KEYO[id]; mu = MX[x]; nu = MAT[BREP[x][b]];
    if (!LISTED[id]){ fprintf(stderr, "orbit %d %d not listed (type(nu) < type(mu))\n", x, b); exit(1); }
    int Ksc = KEYO[SWO[id]]; skip_all = Ksc < Kc; tie_sc = Ksc == Kc;
    stab.clear(); for (int h : STABX[x]){ u8 t[12]; conjp(G0[h].data(), nu.data(), t); if (memcmp(t, nu.data(), NP) == 0) stab.push_back(h); }
    // identity first
    for (size_t i = 0; i < stab.size(); i++){ bool idn = true; for (int k = 0; k < NP; k++) if (G0[stab[i]][k] != k) idn = false; if (idn){ swap(stab[0], stab[i]); break; } }
    s = cycshift(mu); A12 t = cycshift(nu); { u8 tt[12]; compp(G0[G1[BREP[x][b]]].data(), t.data(), tt); memcpy(tp.data(), tt, 12); }
    { A12 B; for (int i = 0; i < NP; i++) B[i] = i^1; u8 a1[12], a2[12]; conjp(tp.data(), nu.data(), a1); conjp(tp.data(), B.data(), a2);
      if (memcmp(a1, B.data(), NP) || memcmp(a2, MX[y].data(), NP)){ fprintf(stderr, "tp failed\n"); exit(1); } }
    for (int S = 0; S < NP; S++) flat[S] = (mu[S] == (S^1)) || (nu[S] == (S^1));
    memcpy(Gsc, G0[SWG[id]].data(), 12);   // maps (nu,mu) to the rep pair of SW[id] (= (mu,nu) when tie_sc)
  }
  // key(f) < k0 ?  (early exit on the rank of n1(f))
  inline bool key_less(const u8* f, u64 k0) const {
    u8 pi[12], m[12]; invp(f, pi); for (int i = 0; i < NP; i++) m[i] = pi[nu[f[i]]];
    u64 r = mrank(m); u64 r0 = k0 >> (4*NL); if (r != r0) return r < r0;
    u64 k = r; for (int P = 0; P < NP; P++) if (P < m[P]) k = k * 16 + f[P]; return k < k0;
  }
  // does the image whose phi, transported to the rep pair by G, is conj(G, f) have a smaller canonical key than k0?
  inline bool image_beats(const u8* G, const u8* f, u64 k0) const {
    u8 f2[12]; conjp(G, f, f2);
    for (int k : stab){ if (k == stab[0]){ if (key_less(f2, k0)) return true; continue; } u8 f3[12]; conjp(G0[k].data(), f2, f3); if (key_less(f3, k0)) return true; }
    return false;
  }
  // ---- images of the current leaf (generic) ----
  void images(const u8* ph, u8 im[5][3][12]){
    u8 pi[12]; invp(ph, pi); u8 n1c[12], nu2[12]; for (int i = 0; i < NP; i++){ n1c[i] = pi[nu[ph[i]]]; nu2[ph[i]] = ph[mu[i]]; }
    // sc = (nu, mu, phi^-1)
    memcpy(im[0][0], nu.data(), NP); memcpy(im[0][1], mu.data(), NP); memcpy(im[0][2], pi, NP);
    // rc = (mu, s n1 s^-1, s phi^-1 s^-1)
    memcpy(im[1][0], mu.data(), NP); conjp(s.data(), n1c, im[1][1]); conjp(s.data(), pi, im[1][2]);
    // src = swap(rc)
    memcpy(im[2][0], im[1][1], NP); memcpy(im[2][1], im[1][0], NP); invp(im[1][2], im[2][2]);
    // rsc = (MX[y], tp nu2 tp^-1, tp phi tp^-1)
    memcpy(im[3][0], MX[y].data(), NP); conjp(tp.data(), nu2, im[3][1]); conjp(tp.data(), ph, im[3][2]);
    // srsc = swap(rsc)
    memcpy(im[4][0], im[3][1], NP); memcpy(im[4][1], im[3][0], NP); invp(im[3][2], im[4][2]);
  }
  u64 canonkey(const u8* m1, const u8* m2, const u8* f){
    int g; int pid = pairid(m1, m2, g); if (pid != id){ fprintf(stderr, "canonkey: wrong orbit\n"); exit(1); }
    u8 f2[12]; conjp(G0[g].data(), f, f2); u64 best = ~0ULL;
    for (int k : stab){ u8 f3[12]; conjp(G0[k].data(), f2, f3); best = min(best, keyof(f3, nu.data())); }
    return best;
  }
  // generic canonicity of the current leaf (used by -fullcheck and to break ties)
  bool generic_canonical(){
    u64 k0 = keyof(phi, nu.data());
    if (canonkey(mu.data(), nu.data(), phi) != k0) return false;
    u8 im[5][3][12]; images(phi, im);
    for (int t = 0; t < 5; t++){ int g; int pid = pairid(im[t][0], im[t][1], g); int K = KEYO[pid];
      if (K < Kc) return false; if (K == Kc && canonkey(im[t][0], im[t][1], im[t][2]) < k0) return false; }
    return true;
  }
  // ---- leaf ----
  bool fast_leaf_decision(){
    if (stabp.size() > 1){
      for (size_t gi = 1; gi < stabp.size(); gi++){ const u8* g = stabpg[gi].data(); const u8* gin = stabpgi[gi].data();
        for (int j = 0; j < NL; j++){ int v = g[phi[gin[A[j]]]]; int c = phi[A[j]]; if (v < c) return false; if (v > c) break; } }
    }
    bool tie_rsc = false, tie_srsc = false; int r2 = 0, id2 = 0;
    if ((need_rsc || need_srsc) && EXPER != 1){
      u8 m[12]; for (int i = 0; i < NP; i++) m[psi[i]] = psi[mu[i]];      // m = tp (phi mu phi^-1) tp^-1
      r2 = mrank(m); id2 = OFF[y] + ROWB[y][r2];
      int Krsc = KEYO[id2], Ksrsc = KEYO[SWO[id2]];
      if (Krsc < Kc || Ksrsc < Kc) return false; tie_rsc = Krsc == Kc; tie_srsc = Ksrsc == Kc;
    }
    if ((tie_sc || tie_rc || tie_src || tie_rsc || tie_srsc) && EXPER != 2){
      T.tiechecks++; if (tie_rc) T.tie_rc++; if (tie_src) T.tie_src++; if (tie_rsc) T.tie_rsc++; if (tie_srsc) T.tie_srsc++;
      u64 k0 = (u64)n1rank; for (int j = 0; j < NL; j++) k0 = k0 * 16 + phi[A[j]];
      if (tie_sc && image_beats(Gsc, phiinv, k0)) return false;
      if (tie_rc && image_beats(Grc, phiinv, k0)) return false;
      if (tie_src && image_beats(Gsrc, phi, k0)) return false;
      if (tie_rsc || tie_srsc){
        u8 Grsc[12]; compp(G0[ROWH[y][r2]].data(), tp.data(), Grsc);                  // h2 o tp
        if (tie_rsc && image_beats(Grsc, phi, k0)) return false;
        if (tie_srsc){ u8 Gs[12]; compp(G0[SWG[id2]].data(), Grsc, Gs); if (image_beats(Gs, phiinv, k0)) return false; }
      }
    }
    return true;
  }
  void flush_batch(){
    int total = bcnt; bcnt = 0;
    for (int sb = 0; sb * 64 < total; sb++){ int cnt = min(64, total - sb * 64); RS->P = RS->PB[sb]; flush_sub(cnt, bpack + sb * 64); }
    RS->P = RS->PB[0];
  }
  void flush_sub(int bcnt, const u64* bpack){
    if (!bcnt) return;
    RS->compute();
    __mmask64 valid = bcnt == 64 ? ~0ULL : ((1ULL << bcnt) - 1);
    for (int t = 0; t < 5; t++) T.cnt[t] += __builtin_popcountll(RS->mtag[t] & valid);
    for (int l = 0; l < bcnt; l++){ u64 hv = leafhash2(x, b, bpack[l]); T.chk += hv;
      if (TAGSUB && hv % TAGSUB == 0){ int t = 0; while (t < 5 && !((RS->mtag[t] >> l) & 1)) t++; T.cnt_sub[t]++; T.chk_tag += taghash(hv, t); } }
    if (FULLCHECK || STREAM) for (int l = 0; l < bcnt; l++){
      int rank = RS->rkE + RS->rk[l]; int disc = rank == 22 ? issq7[RS->detE * RS->dt[l] % 7] : -1; int tag = tagof(rank, disc);
      if (!((RS->mtag[tag] >> l) & 1)){ fprintf(stderr, "tag mask mismatch\n"); exit(1); }
      if (FULLCHECK){ u8 ph[12]; for (int i = 0; i < 12; i++) ph[i] = bpack[l] >> (4*i) & 15; int r2, d2; rankdisc_ref(mu.data(), nu.data(), ph, r2, d2); T.fc_ref++;
        if (r2 != rank || (rank == 22 && d2 != disc)){ fprintf(stderr, "SIMD RANK MISMATCH %d %d fast %d %d ref %d %d\n", x, b, rank, disc, r2, d2); exit(1); } }
      if (STREAM && !(SKIPDISC && tag == 1) && ((STREAMMASK >> tag) & 1)){ oputi(x); oputs(" "); oputi(b); oputs(" "); oputi(rank); oputs(" "); oputs(TAGN[tag]); for (int i = 0; i < 12; i++){ oputs(" "); oputi(bpack[l] >> (4*i) & 15); } oputs("\n"); }
    }
  }
  void accept(){
    T.acc++;
    if (NOSIGN){ T.chk_all += leafhash2(x, b, packed);
      bool sv = sign_closed(mu.data(), nu.data(), phi);
      if (!FASTSIGN && sv != signvalid_ref(mu.data(), nu.data(), phi)) T.sign_mismatch++;   // FASTSIGN=1: closed form only (validated)
      if (!sv){ T.acc_inv++; return; } }
    if (NP == 12 && RS && !SCALAR_RANK){
      const u8* partner = RT->elimA ? phiinv : phi; u8 (*Pd)[64] = RS->PB[bcnt >> 6]; int l = bcnt & 63;
      for (int k = 0; k < 12; k++) Pd[k][l] = partner[k];
      bpack[bcnt++] = packed; if (bcnt == 64 * RankSIMD::NSB) flush_batch(); return;
    }
    int rank = 0, disc = -1, tag = 0;
    if (NP == 12){
      u8 partner[12]; if (RT->elimA) memcpy(partner, phiinv, 12); else memcpy(partner, phi, 12);
      RT->eval(partner, rank, disc, &T.nslow); tag = tagof(rank, disc);
      if (FULLCHECK){ int r2, d2; rankdisc_ref(mu.data(), nu.data(), phi, r2, d2); T.fc_ref++;
        if (r2 != rank || (rank == 22 && d2 != disc)){ fprintf(stderr, "RANK MISMATCH %d %d fast %d %d ref %d %d\n", x, b, rank, disc, r2, d2); exit(1); } }
      T.cnt[tag]++;
    }
    T.chk += leafhash2(x, b, packed);
    if (STREAM){ oputi(x); oputs(" "); oputi(b); oputs(" "); oputi(rank); oputs(" "); oputs(TAGN[tag]); for (int i = 0; i < NP; i++){ oputs(" "); oputi(phi[i]); } oputs("\n"); }
  }
  void leaf(){
    T.dfsleaves++;
    if (FULLCHECK){
      { bool sv = signvalid_ref(mu.data(), nu.data(), phi); if (sv != sign_closed(mu.data(), nu.data(), phi)) T.sign_mismatch++;
        if (!sv && !NOSIGN){ fprintf(stderr, "sign-invalid leaf reached %d %d\n", x, b); exit(1); } }
      bool fast = fiber_ok && fast_leaf_decision(); bool gen = generic_canonical(); T.fc_leaves++;
      if (fast != gen){ T.fc_mismatch++; if (T.fc_mismatch < 5) fprintf(stderr, "FULLCHECK mismatch %d %d fast %d generic %d\n", x, b, fast, gen); }
      if (fast) accept();
      return;
    }
    if (STAGE < 2) return;
    if (!fast_leaf_decision()) return;
    if (STAGE < 3){ T.acc++; T.chk += leafhash2(x, b, packed); return; }
    accept();
  }
  inline bool sign_bad(int S) const { int Tt = mu[S]; return (assigned >> Tt & 1) && (assigned >> S & 1) && phi[Tt] == S && phi[S] == nu[S]; }
  void dfs(int j, unsigned usedb){
    if (j == NL){ leaf(); return; }
    int a = A[j], ap = Ap[j];
    bool usegl = stabp.size() > 1 && !NOPRUNE && !FULLCHECK;
    int nsub = 0; static thread_local int SUB[7][46080];
    if (usegl){ for (int gi : GL[j]) if (stabpg[gi][a] == a) SUB[j][nsub++] = gi; }
    unsigned av = ((1u << NP) - 1) & ~usedb;
    if (!NOSIGN){ // Lemma 10.5 signs as forbidden values of q = phi(a) (phi(ap) = nu(q)); see sign_closed()
      unsigned fb = 0; int Ta = mu[a], Tap = mu[ap];
      if (flat[a]) fb |= 1u << (a^1);                       // phi(a) = a^1
      if (flat[ap]) fb |= 1u << nu[ap^1];                   // phi(ap) = ap^1
      if (Ta == ap){ fb |= (1u << nu[a]) | (1u << ap); }    // mu-pair = n1-pair
      else {
        if (lev[Ta] < j){ if (phi[Ta] == a) fb |= 1u << nu[a]; if (phi[Ta] == nu[Ta]) fb |= 1u << Ta; }
        if (lev[Tap] < j){ if (phi[Tap] == ap) fb |= 1u << ap; if (phi[Tap] == nu[Tap]) fb |= 1u << nu[Tap]; }
      }
      av &= ~fb;
    }
    while (av){
      int q = __builtin_ctz(av); av &= av - 1; int pq = nu[q];
      if (usegl){ bool skip = false; for (int t = 0; t < nsub && !skip; t++) if (stabpg[SUB[j][t]][q] < q) skip = true; if (skip) continue;
        GL[j+1].clear(); for (int t = 0; t < nsub; t++) if (stabpg[SUB[j][t]][q] == q) GL[j+1].push_back(SUB[j][t]); }
      phi[a] = q; phi[ap] = pq; phiinv[q] = a; phiinv[pq] = ap; assigned |= (1u << a) | (1u << ap);
      packed = (packed & ~((15ULL << (4*a)) | (15ULL << (4*ap)))) | ((u64)q << (4*a)) | ((u64)pq << (4*ap));
      psi[a] = tp[q]; psi[ap] = tp[pq];
      if (SIGNDEBUG && !NOSIGN && (sign_bad(a) || sign_bad(ap) || sign_bad(mu[a]) || sign_bad(mu[ap]))){ fprintf(stderr, "forbidden-mask missed a sign violation\n"); exit(1); }
      dfs(j + 1, usedb | 1u << q | 1u << pq);
      assigned &= ~((1u << a) | (1u << ap));
    }
  }
  // ---- double fibres (n1, nu2), nu2 = phi mu phi^-1: for fibres that need the rot(swap c) / swap rot(swap c) test and
  // have trivial Stab'.  The pair-orbits of those two images depend only on nu2, so they are decided once per nu2
  // (table NVT, per orbit); phi then runs over the colour-preserving isomorphisms (mu u n1) -> (nu2 u nu).
  struct NV { u8 rej, tie_rsc, tie_srsc, type, ncyc; u16 zmask; u8 Grsc[12], Gsrsc[12], cyc[12], clen[6], coff[6]; };
  vector<NV> NVT; vector<vector<int>> NVLIST; bool nv_ready = false;
  double rejfrac[11][4]; unsigned flatmask = 0;
  u8 acyc[12], aclen[6], aoff[6]; int nacyc = 0;
  void build_nv(){
    NVT.assign(NMAT, NV{}); NVLIST.assign(PARTS.size(), {});
    for (int r2 = 0; r2 < NMAT; r2++){
      const u8* n2 = MAT[r2].data(); NV& V = NVT[r2];
      u8 m[12]; conjp(tp.data(), n2, m); int rm = mrank(m); int id2 = OFF[y] + ROWB[y][rm];   // rsc = (MX[y], tp nu2 tp^-1, ..)
      int Krsc = KEYO[id2], Ksrsc = KEYO[SWO[id2]];
      V.rej = (Krsc < Kc ? 1 : 0) | (Ksrsc < Kc ? 2 : 0); V.tie_rsc = Krsc == Kc; V.tie_srsc = Ksrsc == Kc;
      compp(G0[ROWH[y][rm]].data(), tp.data(), V.Grsc); compp(G0[SWG[id2]].data(), V.Grsc, V.Gsrsc);
      unsigned seen = 0; int pos = 0; V.ncyc = 0; vector<int> part;
      for (int c0 = 0; c0 < NP; c0++) if (!(seen >> c0 & 1)){   // cycle c0 -nu2- c1 -nu- c2 -nu2- ...
        int c = c0, len = 0; bool useN2 = true; V.coff[V.ncyc] = pos;
        do { V.cyc[pos++] = c; seen |= 1u << c; len++; c = useN2 ? n2[c] : nu[c]; useN2 = !useN2; } while (c != c0);
        V.clen[V.ncyc++] = len; part.push_back(len / 2);
      }
      sort(part.rbegin(), part.rend()); V.type = PID.at(part); NVLIST[V.type].push_back(r2);
      V.zmask = 0; for (int S = 0; S < NP; S++) if (n2[nu[S]] == S) V.zmask |= 1u << S;   // (iii) can only fire at S in zmask
    }
    for (int t = 0; t < (int)PARTS.size(); t++) for (int mk = 0; mk < 4; mk++){
      long rj = 0; for (int r2 : NVLIST[t]) if (NVT[r2].rej & mk) rj++; rejfrac[t][mk] = NVLIST[t].empty() ? 0 : (double)rj / NVLIST[t].size(); }
    flatmask = 0; for (int S = 0; S < NP; S++) if (flat[S]) flatmask |= 1u << S;
    nv_ready = true;
  }
  void a_cycles(){   // cycles of mu u n1: d0 -mu- d1 -n1- d2 -mu- ...
    unsigned seen = 0; int pos = 0; nacyc = 0;
    for (int d0 = 0; d0 < NP; d0++) if (!(seen >> d0 & 1)){
      int d = d0, len = 0; bool useMu = true; aoff[nacyc] = pos;
      do { acyc[pos++] = d; seen |= 1u << d; len++; d = useMu ? mu[d] : n1[d]; useMu = !useMu; } while (d != d0);
      aclen[nacyc++] = len;
    }
  }
  // isomorphisms: a-cycle i -> unused b-cycle j of equal length, phase s: phi(d_t) = c_{s+t} (s even) or c_{s-t} (s odd)
  void iso(int i, unsigned usedc, const NV& V){
    if (i == nacyc){ dleaf(V); return; }
    int L2 = aclen[i]; const u8* ac = acyc + aoff[i];
    for (int j = 0; j < V.ncyc; j++){
      if ((usedc >> j & 1) || V.clen[j] != L2) continue;
      const u8* bc = V.cyc + V.coff[j];
      for (int s = 0; s < L2; s++){
        if (s & 1){ for (int t = 0; t < L2; t++){ int k = s - t; if (k < 0) k += L2; phi[ac[t]] = bc[k]; } }
        else      { for (int t = 0; t < L2; t++){ int k = s + t; if (k >= L2) k -= L2; phi[ac[t]] = bc[k]; } }
        iso(i + 1, usedc | 1u << j, V);
      }
    }
  }
  void dleaf(const NV& V){
    if (!NOSIGN){  // Lemma 10.5 signs; inside the double fibre phi(mu S) = nu2(phi S), so (iii) needs S in zmask
      unsigned m = flatmask; bool bad = false; while (m){ int S = __builtin_ctz(m); m &= m - 1; if (phi[S] == (S^1)){ bad = true; break; } }
      if (!bad){ m = V.zmask; while (m){ int S = __builtin_ctz(m); m &= m - 1; if (phi[S] == nu[S]){ bad = true; break; } } }
      if (SIGNDEBUG && bad == sign_closed(mu.data(), nu.data(), phi)){ fprintf(stderr, "dfib sign test disagrees\n"); exit(1); }
      if (bad) return;
    }
    for (int i = 0; i < NP; i++) phiinv[phi[i]] = i;
    packed = packphi(phi);
    T.dfsleaves++;
    if (STAGE < 2) return;
    bool trsc = need_rsc && V.tie_rsc, tsrsc = need_srsc && V.tie_srsc;
    if ((tie_sc || tie_rc || tie_src || trsc || tsrsc) && EXPER != 2){
      T.tiechecks++;
      u64 k0 = (u64)n1rank; for (int j = 0; j < NL; j++) k0 = k0 * 16 + phi[A[j]];
      if (tie_sc && image_beats(Gsc, phiinv, k0)) return;
      if (tie_rc && image_beats(Grc, phiinv, k0)) return;
      if (tie_src && image_beats(Gsrc, phi, k0)) return;
      if (trsc && image_beats(V.Grsc, phi, k0)) return;
      if (tsrsc && image_beats(V.Gsrsc, phiinv, k0)) return;
    }
    if (STAGE < 3){ T.acc++; T.chk += leafhash2(x, b, packed); return; }
    accept();
  }
  void run(){
    T = Tally();
    if (skip_all && !FULLCHECK) return;
    bool stabnt = stab.size() > 1;
    vector<char> ismin(NMAT, 1);
    if (stabnt){ vector<char> seen(NMAT, 0);
      for (int m = 0; m < NMAT; m++) if (!seen[m]){ for (int h : stab){ u8 t[12]; conjp(G0[h].data(), MAT[m].data(), t); int mm = mrank(t); if (!seen[mm]){ seen[mm] = 1; if (mm != m) ismin[mm] = 0; } } } }
    for (int n1r = 0; n1r < NMAT; n1r++){
      T.fib++;
      fiber_ok = !skip_all && ismin[n1r];
      if (!fiber_ok && !FULLCHECK) continue;
      const u8* n1p = MAT[n1r].data(); u8 mrc[12]; conjp(s.data(), n1p, mrc); int r = mrank(mrc); int b1 = ROWB[x][r]; int id1 = OFF[x] + b1;
      int Krc = KEYO[id1], Ksrc = KEYO[SWO[id1]];
      if (Krc < Kc || Ksrc < Kc){ fiber_ok = false; if (!FULLCHECK) continue; }
      if (fiber_ok) T.fibv++;
      int cprime = BTYPE[x][b1];
      tie_rc = Krc == Kc; tie_src = Ksrc == Kc; need_rsc = (y == x); need_srsc = (cprime == x); n1rank = n1r;
      compp(G0[ROWH[x][r]].data(), s.data(), Grc);            // h1 o s : rc -> rep coordinates
      { u8 t2[12]; memcpy(t2, Grc, 12); compp(G0[SWG[id1]].data(), t2, Gsrc); }  // SWG[id1] o h1 o s : src -> rep
      memcpy(n1.data(), n1p, 12); int t = 0; for (int P = 0; P < NP; P++) if (P < n1[P]){ A[t] = P; Ap[t] = n1[P]; lev[P] = lev[n1[P]] = t; t++; }
      stabp.clear(); stabpg.clear(); stabpgi.clear();
      for (int h : stab){ u8 tt[12]; conjp(G0[h].data(), n1p, tt); if (memcmp(tt, n1p, NP) == 0){ stabp.push_back(h); stabpg.push_back(G0[h]); stabpgi.push_back(G0[G0INV[h]]); } }
      if (COUNTONLY){ int fl = 1; for (int j = 0; j < NL; j++) fl *= 2*(NL - j); CNT_EST += (double)fl / stabp.size(); continue; }
      if (!NODFIB && !FULLCHECK && (need_rsc || need_srsc) && stabp.size() == 1){
        if (!nv_ready) build_nv();
        int rejmask = (need_rsc ? 1 : 0) | (need_srsc ? 2 : 0);
        if (rejfrac[cprime][rejmask] >= DFIB_THETA){
          a_cycles();
          for (int r2 : NVLIST[cprime]){ const NV& V = NVT[r2]; if (V.rej & rejmask) continue; iso(0, 0, V); }
          continue;
        }
      }
      GL[0].clear(); for (size_t i = 0; i < stabp.size(); i++) GL[0].push_back(i);
      assigned = 0; dfs(0, 0);
    }
    if (RS) flush_batch();
  }
};

// ---------------- self test of the rank tables on random phi ----------------
static void selftest_orbit(Orb& O, RankTab& RT, int ntests, mt19937_64& rng){
  int bad = 0; long nr[25] = {0};
  for (int it = 0; it < ntests; it++){
    u8 ph[12]; for (int i = 0; i < 12; i++) ph[i] = i; shuffle(ph, ph + 12, rng); u8 pi[12]; invp(ph, pi);
    int r1, d1, r2, d2; u8 partner[12]; if (RT.elimA) memcpy(partner, pi, 12); else memcpy(partner, ph, 12);
    RT.eval(partner, r1, d1, nullptr); rankdisc_ref(O.mu.data(), O.nu.data(), ph, r2, d2); nr[r2]++;
    if (r1 != r2 || (r1 == 22 && d1 != d2)) bad++;
  }
  printf("SELFTEST %d %d elimA=%d rkE=%d nR=%d tests=%d bad=%d  ranks:", O.x, O.b, RT.elimA, RT.rkE, RT.nR, ntests, bad);
  for (int r = 0; r < 25; r++) if (nr[r]) printf(" %d:%ld", r, nr[r]); printf("\n");
  if (bad){ fprintf(stderr, "SELFTEST FAILED\n"); exit(1); }
  // SIMD kernel against the scalar Schur evaluation
  static RankSIMD RSt; RSt.init(RT); int bad2 = 0;
  for (int it = 0; it < (ntests + 63) / 64; it++){
    u8 parts[64][12];
    for (int l = 0; l < 64; l++){ u8 ph[12]; for (int i = 0; i < 12; i++) ph[i] = i; shuffle(ph, ph + 12, rng);
      if (it % 4 == 1 && l % 2){ for (int i = 0; i < 12; i++) ph[i] = parts[l-1][i]; swap(ph[rng()%12], ph[rng()%12]); }
      memcpy(parts[l], ph, 12); for (int k = 0; k < 12; k++) RSt.P[k][l] = ph[k]; }
    RSt.compute();
    for (int l = 0; l < 64; l++){ int r1, d1; RT.eval(parts[l], r1, d1, nullptr); int r2 = RT.rkE + RSt.rk[l]; int d2 = r2 == 22 ? issq7[RT.detE * RSt.dt[l] % 7] : -1;
      if (r1 != r2 || (r1 == 22 && d1 != d2)) bad2++; }
  }
  printf("SELFTEST-SIMD %d %d bad=%d\n", O.x, O.b, bad2);
  if (bad2){ fprintf(stderr, "SELFTEST SIMD FAILED\n"); exit(1); }
}

int main(int argc, char** argv){
  int np = 12; const char* dat = "two_star_dfs_all.dat"; const char* list = nullptr;
  for (int i = 1; i < argc; i++){
    string a = argv[i];
    if (a == "-n") np = atoi(argv[++i]); else if (a == "-d") dat = argv[++i]; else if (a == "-stream") STREAM = true; else if (a == "-skipdisc") SKIPDISC = true; else if (a == "-streamtags"){ STREAM = true; STREAMMASK = atoi(argv[++i]); }
    else if (a == "-nosign") NOSIGN = true; else if (a == "-noprune") NOPRUNE = true; else if (a == "-fullcheck") FULLCHECK = true;
    else if (a == "-stage") STAGE = atoi(argv[++i]); else if (a == "-count") COUNTONLY = true; else if (a == "-nodfib") NODFIB = true; else if (a == "-tagsub") TAGSUB = atoll(argv[++i]); else if (a == "-selftest") SELFTEST = atoi(argv[++i]);
    else list = argv[i];
  }
  if (getenv("DFIB_THETA")) DFIB_THETA = atof(getenv("DFIB_THETA"));
  SCALAR_RANK = getenv("SCALAR_RANK") != nullptr; FASTSIGN = getenv("FASTSIGN") != nullptr; SIGNDEBUG = getenv("SIGNDEBUG") != nullptr; if (getenv("EXPER")) EXPER = atoi(getenv("EXPER"));
  build_basic(np);
  DataFile D; if (np == 12){ if (!load_datafile(dat, D)){ fprintf(stderr, "cannot read %s\n", dat); return 1; } build_orbits(&D); } else build_orbits(nullptr);
  vector<pair<int,int>> orbs;
  if (list){ FILE* f = fopen(list, "r"); int x, b; while (fscanf(f, "%d %d", &x, &b) == 2) orbs.push_back({x, b}); fclose(f); }
  else { for (int id = 0; id < NPO; id++) if (LISTED[id]) orbs.push_back({PO_X[id], PO_B[id]}); }
  fprintf(stderr, "NP=%d matchings=%d |G0|=%d types=%d pair-orbits=%d listed=%d; %zu orbits to run; stage=%d%s%s%s%s\n", NP, NMAT, NG0, NX, NPO,
          (int)count(LISTED.begin(), LISTED.end(), 1), orbs.size(), STAGE, NOSIGN ? " nosign" : "", NOPRUNE ? " noprune" : "", FULLCHECK ? " fullcheck" : "", STREAM ? " stream" : "");
  static RankTab RT; mt19937_64 rng(12345);
  Tally TOT; double tottime = 0; u64 totchk = 0;
  for (auto [x, b] : orbs){
    Orb* O = new Orb(); O->setup(x, b);
    static RankSIMD RS;
    if (np == 12){ RT.build(O->mu, O->nu); O->RT = &RT; RS.init(RT); O->RS = &RS; if (SELFTEST) selftest_orbit(*O, RT, SELFTEST, rng); }
    auto t0 = chrono::steady_clock::now(); clock_t c0 = clock();
    CNT_EST = 0; O->run();
    double cpu = double(clock() - c0) / CLOCKS_PER_SEC; tottime += cpu;
    Tally& T = O->T;
    if (STREAM) oflush();
    printf("%sORB %d %d stab=%zu sw=%s fib=%llu fibv=%llu dfsleaves=%llu acc=%llu R22=%llu DISC=%llu R21=%llu R20=%llu R19-=%llu chk=%016llx slow=%llu ties=%llu cpu=%.3f",
           STREAM ? "#" : "", x, b, O->stab.size(), O->skip_all ? "dominated" : (O->tie_sc ? "self" : "-"), (unsigned long long)T.fib, (unsigned long long)T.fibv, (unsigned long long)T.dfsleaves,
           (unsigned long long)(T.acc - T.acc_inv), (unsigned long long)T.cnt[0], (unsigned long long)T.cnt[1], (unsigned long long)T.cnt[2], (unsigned long long)T.cnt[3], (unsigned long long)T.cnt[4],
           (unsigned long long)T.chk, (unsigned long long)T.nslow, (unsigned long long)T.tiechecks, cpu);
    if (COUNTONLY) printf(" est_fibre_leaves=%.0f", CNT_EST);
    if (TAGSUB) printf(" tagsub=%llu subR22=%llu subDISC=%llu subR21=%llu subR20=%llu subR19-=%llu chk_tag=%016llx", (unsigned long long)TAGSUB, (unsigned long long)T.cnt_sub[0],
                       (unsigned long long)T.cnt_sub[1], (unsigned long long)T.cnt_sub[2], (unsigned long long)T.cnt_sub[3], (unsigned long long)T.cnt_sub[4], (unsigned long long)T.chk_tag);
    if (FULLCHECK) printf(" fc_leaves=%llu fc_mismatch=%llu fc_ref=%llu", (unsigned long long)T.fc_leaves, (unsigned long long)T.fc_mismatch, (unsigned long long)T.fc_ref);
    if (NOSIGN) printf(" acc_invalid=%llu chk_all=%016llx", (unsigned long long)T.acc_inv, (unsigned long long)T.chk_all);
    if (NOSIGN || FULLCHECK) printf(" sign_mismatch=%llu", (unsigned long long)T.sign_mismatch);
    if (getenv("TIESTAT")) printf(" tie_rc=%llu tie_src=%llu tie_rsc=%llu tie_srsc=%llu", (unsigned long long)T.tie_rc, (unsigned long long)T.tie_src, (unsigned long long)T.tie_rsc, (unsigned long long)T.tie_srsc);
    printf("\n"); fflush(stdout);
    TOT.acc += T.acc - T.acc_inv; TOT.acc_inv += T.acc_inv; for (int k = 0; k < 5; k++) TOT.cnt[k] += T.cnt[k]; TOT.dfsleaves += T.dfsleaves; TOT.fc_mismatch += T.fc_mismatch; totchk += T.chk;
    delete O;
  }
  printf("%sTOTAL orbits=%zu dfsleaves=%llu acc=%llu R22=%llu DISC=%llu R21=%llu R20=%llu R19-=%llu chk=%016llx cpu=%.2f fc_mismatch=%llu acc_invalid=%llu\n", STREAM ? "#" : "", orbs.size(),
         (unsigned long long)TOT.dfsleaves, (unsigned long long)TOT.acc, (unsigned long long)TOT.cnt[0], (unsigned long long)TOT.cnt[1], (unsigned long long)TOT.cnt[2],
         (unsigned long long)TOT.cnt[3], (unsigned long long)TOT.cnt[4], (unsigned long long)totchk, tottime, (unsigned long long)TOT.fc_mismatch, (unsigned long long)TOT.acc_inv);
  return 0;
}
