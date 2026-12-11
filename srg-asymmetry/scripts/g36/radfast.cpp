// radfast.cpp : fast AVX-512 engine for line configurations (mu, nu, phi) of Gram rank 22, 21, 20, 19 at m = 22 (g = 36).
// Build: g++ -O2 -march=native -o radfast radfast.cpp      (AVX-512 BW/VBMI/VBMI2/VPOPCNTDQ)
//
// Same constraint problem as g36/imp20.cpp (= r08 radrig3.cpp + Witt symmetry breaking on C), with r02-style tables.
//   W = Z0 _|_ rho hyperbolic planes _|_ C, n0 = 22 - r = 2 rho + nC  (r=21: rho0/nC1; r=20: rho0/nC2, rho1/nC0;
//   r=19: rho0/nC3, rho1/nC1; r=22: rho0/nC0).  imp20's G, pivot set J (RREF columns), K basis (nullspace order),
//   H = G_JJ^-1, Pi enumeration order and cvec (solve_sys) are ported verbatim, so option lists are identical and in
//   the same order (selfcheck).  An option of label l is (e, f, t, a, c); with b = c_l - 2(1_e + 1_f), H zero-extended,
//   w = (H c_pi).b, kappa = c_pi^T H c_pi:
//     norm    : b^T H b - 2 t w + t^2 kappa + 2 a t + Q_C(c) = 5
//     product : b^T H b' - t w' - t' w + t t' kappa + a t' + t a' + sum_j dq_j c_j c'_j    (= imp20's F . Fp')
//   b^T H b' = K(l,l',e,f) + rowE_{l,e,f}[e'] + rowF_{l,e,f}[f'] (r02 Txx/Txy/Tyx/Tyy, EPS/PHI tables, folded per
//   assigned option into two 64-byte rows), and the non-rigid part is per candidate one or two byte lookups:
//     rho=1 : XT[alpha*7+t][t'*8 + (a'-w')],  alpha = (a - w) + t kappa       (candidate stores t', a'-w' packed)
//     C     : XC[(dq0 c0)*7 + dq1 c1][c0'*8 + c1'] (+ MUL[dq2 c2][c2'])      (candidate stores c packed)
//   Classification (val+K = 1-p0 non-adjacent / -1-p0 adjacent) by one vpermb into TBLK[7 p0 + K]; the shared
//   neighbour bound and e/f distinctness via EI/FI rows (diagonal 9).  Witt filter: imp20 sym_allowed, as
//   precomputed tables allowed[S][code] over the subspaces S of F_7^nC (span tracked along the path).
//   Search = forward checking on byte lists (vpcompressb), min-domain branching with imp20's tie-break (lowest
//   label index) and candidate order, so the trees (node counts) equal imp20's; killer-first filter order.
//
// Modes (m = 22, delta = -1 = the forced class, like ./imp20 cfg 22 2 nodelimit):
//   ./radfast imp  [--leaves DAT] cfgfile [nodelimit]   exact imp20 constraint set, imp20 output format (+ per-rho
//                       nodes and times after '|').  env RIGID_SUB=star:P / lab:N,... : subset mode (compat + shared-
//                       neighbour bounds + e/f distinctness, nothing else, as imp20 SUBMODE); without RIGID_SUB: all 60
//                       labels + coverage pruning + span check (imp20 full mode).  RIGID_MAXRHO (default 2),
//                       IMP20_NOSYM, RF_NOCOV=1 (no coverage pruning: same verdicts, ~1.6x faster, slightly more nodes),
//                       RF_BITS=1 (full mode on memoised bitset rows: same tree as RF_NOCOV, slower; experiment),
//                       RF_DEG=1 with RIGID_SUB=star:P (add r02's degree/capacity constraints of star P; with
//                       RF_ANYDISC=1 this reproduces r02 `engine verify cfg star P deg` on rank 22).
//   ./radfast prod [--leaves DAT] cfgfile [nodelimit] [maxstars]   production: for every (rho, Pi): options of all 60
//                       labels (an empty label kills Pi), stars ordered by r02's score sum log2(nopt+1), star search with
//                       r02's degree/capacity constraints + Witt filter; an infeasible star kills Pi, a feasible/limit
//                       star -> next star (up to maxstars), then the full 60-label search (imp20 constraints, no coverage).
//                       Verdict INFEASIBLE iff every Pi is killed.  Prints setup/gen/search times.
//   Round 2 production defaults: OCN unary filter (r18 ocn_allowed; RF_NOOCN=1 off), option counts for all labels and
//   lists only for searched stars, FStar search (r18 fast22b encoding generalised to the t/a/c lookups; K(S,T) dropped
//   as redundant in a star; per-(label,e,f) table cache), r02 degree checks for children at depth >= 3 (RF_DCHK=n;
//   RF_DCHK=0 reproduces the list search's node counts exactly). RF_LIST=1: round-1 list search. RF_SELFTEST=1:
//   every star verdict re-checked by the exact list search (all r02 rules incl. K(S,T), checks at every depth).
//   Stars larger than FStar's buffer fall back to the list search.
//   ./radfast selfcheck [--leaves DAT] cfgfile [npairs]   option lists (scalar and vector generator) vs a scalar port of
//                       imp20 gen_options; product formula vs imp20 F.Fp; vector filter vs scalar compatibility test.
//   ./radfast dump [--leaves DAT] cfgfile   print 36-int lines;   ./radfast setupbench cfgfile   setup stage timings.
#include <immintrin.h>
#include <x86intrin.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <vector>
#include <string>
#include <map>
#include <set>
#include <algorithm>
#include <random>
#include <chrono>
#include <ctime>
using namespace std;
typedef uint8_t u8; typedef uint16_t u16; typedef uint32_t u32; typedef uint64_t u64;
typedef vector<int> VI; typedef vector<VI> MI;
typedef __m512i V;
static inline int md(int a) { a %= 7; return a < 0 ? a + 7 : a; }
static const int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
static const int issq7[7] = {0, 1, 1, 0, 1, 0, 0};
static const int MRES = 22;                 // residual dimension m (g = 36)
static bool anydisc = false;
static double cpunow() { timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

// ============================================================== imp20 linear algebra (verbatim port)
static int rank_and_pivots(MI M, int ncol, VI& piv) {
    int rows = M.size(), r = 0; piv.clear();
    for (int c = 0; c < ncol && r < rows; c++) {
        int pv = -1; for (int i = r; i < rows; i++) if (M[i][c]) { pv = i; break; }
        if (pv < 0) continue; swap(M[r], M[pv]);
        int iv = inv7[M[r][c]]; for (int j = 0; j < ncol; j++) M[r][j] = M[r][j] * iv % 7;
        for (int i = 0; i < rows; i++) if (i != r && M[i][c]) { int f = M[i][c]; for (int j = 0; j < ncol; j++) M[i][j] = md(M[i][j] - f * M[r][j]); }
        piv.push_back(c); r++;
    }
    return r;
}
static MI nullspace(MI M, int ncol) {
    VI piv; int rows = M.size(), r = 0;
    for (int c = 0; c < ncol && r < rows; c++) {
        int pv = -1; for (int i = r; i < rows; i++) if (M[i][c]) { pv = i; break; }
        if (pv < 0) continue; swap(M[r], M[pv]);
        int iv = inv7[M[r][c]]; for (int j = 0; j < ncol; j++) M[r][j] = M[r][j] * iv % 7;
        for (int i = 0; i < rows; i++) if (i != r && M[i][c]) { int f = M[i][c]; for (int j = 0; j < ncol; j++) M[i][j] = md(M[i][j] - f * M[r][j]); }
        piv.push_back(c); r++;
    }
    MI out; vector<char> isp(ncol, 0); for (int c : piv) isp[c] = 1;
    for (int fc = 0; fc < ncol; fc++) if (!isp[fc]) {
        VI y(ncol, 0); y[fc] = 1;
        for (int i = 0; i < (int)piv.size(); i++) y[piv[i]] = md(-M[i][fc]);
        out.push_back(y);
    }
    return out;
}
static bool inverse(MI A, MI& Inv, int& det) {
    int n = A.size(); Inv.assign(n, VI(n, 0)); for (int i = 0; i < n; i++) Inv[i][i] = 1; det = 1;
    for (int c = 0; c < n; c++) {
        int pv = -1; for (int i = c; i < n; i++) if (A[i][c]) { pv = i; break; }
        if (pv < 0) return false;
        if (pv != c) { swap(A[c], A[pv]); swap(Inv[c], Inv[pv]); det = md(-det); }
        det = det * A[c][c] % 7;
        int iv = inv7[A[c][c]];
        for (int j = 0; j < n; j++) { A[c][j] = A[c][j] * iv % 7; Inv[c][j] = Inv[c][j] * iv % 7; }
        for (int i = 0; i < n; i++) if (i != c && A[i][c]) { int f = A[i][c];
            for (int j = 0; j < n; j++) { A[i][j] = md(A[i][j] - f * A[c][j]); Inv[i][j] = md(Inv[i][j] - f * Inv[c][j]); } }
    }
    return true;
}
static bool solve_sys(const MI& rows, const VI& rhs, int ncol, VI& x) {
    int n = rows.size(); MI A(n, VI(ncol + 1));
    for (int i = 0; i < n; i++) { for (int j = 0; j < ncol; j++) A[i][j] = rows[i][j]; A[i][ncol] = md(rhs[i]); }
    int r = 0; VI pc;
    for (int c = 0; c < ncol && r < n; c++) {
        int pv = -1; for (int i = r; i < n; i++) if (A[i][c]) { pv = i; break; }
        if (pv < 0) continue; swap(A[r], A[pv]);
        int iv = inv7[A[r][c]]; for (int j = 0; j <= ncol; j++) A[r][j] = A[r][j] * iv % 7;
        for (int i = 0; i < n; i++) if (i != r && A[i][c]) { int f = A[i][c]; for (int j = 0; j <= ncol; j++) A[i][j] = md(A[i][j] - f * A[r][j]); }
        pc.push_back(c); r++;
    }
    for (int i = r; i < n; i++) if (A[i][ncol]) return false;
    x.assign(ncol, 0); for (int i = 0; i < r; i++) x[pc[i]] = A[i][ncol];
    return true;
}

// ============================================================== geometry (r02)
struct Pt { int l, s; };
static Pt pt(int p) { return {p / 2 + 1, p % 2}; }
static int pvalv(const Pt* a, int na, const Pt* b, int nb) {
    int s = 4;
    for (int i = 0; i < na; i++) for (int j = 0; j < nb; j++) if (a[i].l == b[j].l) s += 4 + 2 * ((a[i].s == 0 ? 1 : -1) * (b[j].s == 0 ? 1 : -1));
    return md(s);
}
static const int NL = 60;
static int LA[NL], LB[NL], labid[12][12];
static u8 PV24[24][24];
static u8 CL[NL][32];                 // c_l(w) = 1 - pval(l, w)
static u8 P0L[NL][NL];
static int SHL[NL][NL];
static int PAIRA[66], PAIRB[66];      // imp20 PAIRS order
static void init_geometry() {
    Pt LW[24][2];
    for (int w = 0; w < 24; w++) { LW[w][0] = {0, w < 12 ? 0 : 1}; LW[w][1] = pt(w % 12); }
    for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) PV24[i][j] = pvalv(LW[i], 2, LW[j], 2);
    int n = 0, np = 0;
    for (int a = 0; a < 12; a++) for (int b = a + 1; b < 12; b++) { PAIRA[np] = a; PAIRB[np] = b; np++; if (a / 2 != b / 2) { LA[n] = a; LB[n] = b; labid[a][b] = labid[b][a] = n; n++; } }
    for (int l = 0; l < NL; l++) {
        Pt lu[2] = {pt(LA[l]), pt(LB[l])};
        memset(CL[l], 0, 32);
        for (int w = 0; w < 24; w++) CL[l][w] = md(1 - pvalv(lu, 2, LW[w], 2));
        for (int l2 = 0; l2 < NL; l2++) {
            Pt l2u[2] = {pt(LA[l2]), pt(LB[l2])};
            P0L[l][l2] = pvalv(lu, 2, l2u, 2);
            int s = 0; for (int a : {LA[l], LB[l]}) for (int b : {LA[l2], LB[l2]}) s += (a == b);
            SHL[l][l2] = s;
        }
    }
}

// ============================================================== SIMD tables
static V TAB_MUL[7];
static u8 MULT[7][16];
alignas(64) static u8 XC[49][64];     // XC[g1*7+g2][c1*8+c2] = g1 c1 + g2 c2
alignas(64) static u8 XT[49][64];     // XT[al*7+t][t2*8+aw] = al t2 + t aw
alignas(64) static u8 TBLK[49][64];   // TBLK[p0*7+K][x] : bit0 (x+K = 1-p0), bit1 (x+K = -1-p0)
static inline V bc16(const u8* t) { return _mm512_broadcast_i32x4(_mm_loadu_si128((const __m128i*)t)); }
static void init_simd() {
    for (int k = 0; k < 7; k++) { for (int x = 0; x < 16; x++) MULT[k][x] = (k * x) % 7; TAB_MUL[k] = bc16(MULT[k]); }
    memset(XC, 0, sizeof XC); memset(XT, 0, sizeof XT);
    for (int g1 = 0; g1 < 7; g1++) for (int g2 = 0; g2 < 7; g2++) for (int a = 0; a < 7; a++) for (int b = 0; b < 7; b++) {
        XC[g1 * 7 + g2][a * 8 + b] = (g1 * a + g2 * b) % 7;
        XT[g1 * 7 + g2][a * 8 + b] = (g1 * a + g2 * b) % 7;
    }
    for (int p0 = 0; p0 < 7; p0++) for (int K = 0; K < 7; K++) for (int x = 0; x < 64; x++) {
        int v = (x + K) % 7; TBLK[p0 * 7 + K][x] = (v == md(1 - p0) ? 1 : 0) | (v == md(-1 - p0) ? 2 : 0);
    }
}
static inline V red14(V x) { return _mm512_min_epu8(x, _mm512_sub_epi8(x, _mm512_set1_epi8(7))); }   // x < 14 -> x mod 7
static inline V red21(V x) { x = _mm512_min_epu8(x, _mm512_sub_epi8(x, _mm512_set1_epi8(14))); return _mm512_min_epu8(x, _mm512_sub_epi8(x, _mm512_set1_epi8(7))); }   // x < 28

// ============================================================== per (mu, nu) data (r02 prep_orbit)
struct Orb {
    int mu[12], nu[12];
    int ne, nf;
    int ea[64], eb[64], fa[64], fb[64];
    int eidx[12][12], fidx[12][12];
    V vE1, vE2, vF1, vF2;
    vector<u64> PME, PMF;
    alignas(64) u8 EI[64][64]; alignas(64) u8 FI[64][64];   // |e cap e'|, diagonal 9 (forces e != e')
    alignas(64) u8 EI32[64][64]; alignas(64) u8 FI32[64][64];   // 32 * min(EI, 3): shared-neighbour count in bits 5..7
};
static bool orb_valid = false;
static void prep_orbit(Orb& O, const int* mu, const int* nu) {
    if (orb_valid && !memcmp(O.mu, mu, 12 * sizeof(int)) && !memcmp(O.nu, nu, 12 * sizeof(int))) return;   // same (mu, nu): reuse
    orb_valid = true;
    memcpy(O.mu, mu, 12 * sizeof(int)); memcpy(O.nu, nu, 12 * sizeof(int));
    O.ne = O.nf = 0;
    memset(O.eidx, -1, sizeof O.eidx); memset(O.fidx, -1, sizeof O.fidx);
    for (int a = 0; a < 12; a++) for (int b = a + 1; b < 12; b++) {
        if (mu[a] != b) { O.ea[O.ne] = a; O.eb[O.ne] = b; O.eidx[a][b] = O.eidx[b][a] = O.ne; O.ne++; }
        if (nu[a] != b) { O.fa[O.nf] = a; O.fb[O.nf] = b; O.fidx[a][b] = O.fidx[b][a] = O.nf; O.nf++; }
    }
    alignas(64) u8 i1[64], i2[64], j1[64], j2[64];
    for (int i = 0; i < 64; i++) { i1[i] = i < O.ne ? O.ea[i] : 0; i2[i] = i < O.ne ? O.eb[i] : 0; j1[i] = i < O.nf ? O.fa[i] : 0; j2[i] = i < O.nf ? O.fb[i] : 0; }
    O.vE1 = _mm512_load_si512(i1); O.vE2 = _mm512_load_si512(i2); O.vF1 = _mm512_load_si512(j1); O.vF2 = _mm512_load_si512(j2);
    // PME[m] = pairs e with both points in m. Recurrence over the lowest point p of m (pairs are 2-sets):
    // PME[m] = PME[m - p] | (EP[p] & UN[m - p]),  UN[m] = union of EP[q], q in m.
    O.PME.assign(4096, 0); O.PMF.assign(4096, 0);
    { u64 EP[12] = {0}, FP[12] = {0}; static u64 UE[4096], UF[4096];
      for (int j = 0; j < O.ne; j++) { EP[O.ea[j]] |= 1ULL << j; EP[O.eb[j]] |= 1ULL << j; }
      for (int j = 0; j < O.nf; j++) { FP[O.fa[j]] |= 1ULL << j; FP[O.fb[j]] |= 1ULL << j; }
      UE[0] = UF[0] = 0;
      for (int m = 1; m < 4096; m++) { int p = __builtin_ctz(m); int r = m & (m - 1);
          O.PME[m] = O.PME[r] | (EP[p] & UE[r]); O.PMF[m] = O.PMF[r] | (FP[p] & UF[r]);
          UE[m] = UE[r] | EP[p]; UF[m] = UF[r] | FP[p]; } }
    memset(O.EI, 0, sizeof O.EI); memset(O.FI, 0, sizeof O.FI);
    for (int i = 0; i < O.ne; i++) for (int j = 0; j < O.ne; j++) O.EI[i][j] = (i == j) ? 9 : (O.ea[i] == O.ea[j]) + (O.ea[i] == O.eb[j]) + (O.eb[i] == O.ea[j]) + (O.eb[i] == O.eb[j]);
    for (int i = 0; i < O.nf; i++) for (int j = 0; j < O.nf; j++) O.FI[i][j] = (i == j) ? 9 : (O.fa[i] == O.fa[j]) + (O.fa[i] == O.fb[j]) + (O.fb[i] == O.fa[j]) + (O.fb[i] == O.fb[j]);
    memset(O.EI32, 0, sizeof O.EI32); memset(O.FI32, 0, sizeof O.FI32);
    for (int i = 0; i < 64; i++) for (int j = 0; j < 64; j++) { O.EI32[i][j] = 32 * min(3, (int)O.EI[i][j]); O.FI32[i][j] = 32 * min(3, (int)O.FI[i][j]); }
}

// ============================================================== per configuration
struct Env {
    int mu[12], nu[12], phi[12], phinv[12];
    int Nx[12][12], Ny[12][12], Kt[12][12];
    int G[24][24];
    int r = 0, k = 0, n0 = 0; VI piv; MI K; MI Hs; int det = 0, detsq = 0;
    alignas(64) u8 H[24][64];                       // zero-extended inverse of G_JJ
    alignas(64) u8 U[NL][64]; int cHc[NL];
    alignas(64) u8 Txx[64][64], Txy[64][64], Tyx[64][64], Tyy[64][64];
    alignas(64) u8 dXX[64], dYY[64];
    alignas(64) u8 EPS[NL][64], PHI[NL][64];       // reduced
    bool okS[NL]; u64 rawm[NL][64]; int nraw[NL]; long nrawtot = 0;
    u64 eAllL[NL];
    int c0[NL][3];
    u8 BE[3][64], BF[3][64];
    bool hasZero[NL]; u64 dirs[NL][6];              // projective codes of beta (343-bit set)
};
// status: 0 ok, 1 sign, 2 rank > m, 3 rank too low (unsupported), 4 bad k, 5 singular
static int setup_env(const Orb& O, Env& E, const int* phi) {
    memcpy(E.mu, O.mu, sizeof E.mu); memcpy(E.nu, O.nu, sizeof E.nu);
    for (int i = 0; i < 12; i++) { E.phi[i] = phi[i]; E.phinv[phi[i]] = i; }
    int A[24][24]; memset(A, 0, sizeof A);
    for (int Pp = 0; Pp < 12; Pp++) { A[Pp][E.mu[Pp]] = 1; A[12 + Pp][12 + E.nu[Pp]] = 1; A[Pp][12 + E.phi[Pp]] = A[12 + E.phi[Pp]][Pp] = 1; }
    MI Gm(24, VI(24, 0));
    for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) { Gm[i][j] = (i == j) ? 5 : md(1 - 2 * A[i][j] - PV24[i][j]); E.G[i][j] = Gm[i][j]; }
    E.r = rank_and_pivots(Gm, 24, E.piv);
    bool neg = false;
    for (int y = 0; y < 12; y++) for (int S = 0; S < 12; S++) {
        if (S == y) { E.Nx[y][S] = E.Ny[y][S] = 1 - (E.phi[S] == S); }
        else { E.Nx[y][S] = 2 - (S == (y ^ 1)) - (E.mu[S] == y) - (E.phi[S] == y); E.Ny[y][S] = 2 - (S == (y ^ 1)) - (E.nu[S] == y) - (E.phinv[S] == y); }
        if (E.Nx[y][S] < 0 || E.Ny[y][S] < 0) neg = true;
    }
    for (int S = 0; S < 12; S++) for (int T = 0; T < 12; T++) {
        E.Kt[S][T] = (E.phi[S] == T) ? 1 - (S == T) : 2 - (S == T) - (E.phi[E.mu[S]] == T) - (E.phi[S] == E.nu[T]);
        if (E.Kt[S][T] < 0) neg = true;
    }
    if (neg) return 1;
    if (E.r > MRES) return 2;
    E.n0 = MRES - E.r;
    if (E.n0 > 3) return 3;
    { MI M2 = Gm; VI s1(24, 0), s2(24, 0); for (int j = 0; j < 12; j++) { s1[j] = 1; s2[12 + j] = 1; } M2.push_back(s1); M2.push_back(s2); E.K = nullspace(M2, 24); }
    E.k = E.K.size();
    if (E.k != 22 - E.r) return 4;
    { MI GJ(E.r, VI(E.r)); for (int i = 0; i < E.r; i++) for (int j = 0; j < E.r; j++) GJ[i][j] = Gm[E.piv[i]][E.piv[j]];
      int det; if (!inverse(GJ, E.Hs, det)) return 5; E.det = det; E.detsq = issq7[det]; }
    memset(E.H, 0, sizeof E.H);
    for (int i = 0; i < E.r; i++) for (int j = 0; j < E.r; j++) E.H[E.piv[i]][E.piv[j]] = E.Hs[i][j];
    return 0;
}
static void build_T(const Env& E, int rowSide, int colSide, const V& rb1, const V& rb2, int nrows, const int* ra, const int* rb, u8 (*T)[64]) {
    auto addmod = [](V a, V b) { return red14(_mm512_add_epi8(a, b)); };
    for (int r = 0; r < nrows; r++) {
        V a = _mm512_loadu_si512(&E.H[12 * rowSide + ra[r]][12 * colSide]);
        V b = _mm512_loadu_si512(&E.H[12 * rowSide + rb[r]][12 * colSide]);
        V R = addmod(a, b);
        V t = addmod(_mm512_permutexvar_epi8(rb1, R), _mm512_permutexvar_epi8(rb2, R));
        _mm512_store_si512(T[r], t);
    }
}
static void build_tables(const Orb& O, Env& E) {
    for (int l = 0; l < NL; l++) {
        V acc = _mm512_setzero_si512();
        for (int j = 0; j < 24; j++) { int cj = CL[l][j]; if (!cj) continue; acc = _mm512_add_epi8(acc, _mm512_shuffle_epi8(TAB_MUL[cj], _mm512_load_si512(E.H[j]))); }
        // acc <= 24*6 = 144: reduce mod 7
        acc = _mm512_min_epu8(acc, _mm512_sub_epi8(acc, _mm512_set1_epi8(112)));
        acc = _mm512_min_epu8(acc, _mm512_sub_epi8(acc, _mm512_set1_epi8(56)));
        acc = _mm512_min_epu8(acc, _mm512_sub_epi8(acc, _mm512_set1_epi8(28)));
        acc = red21(acc);
        _mm512_store_si512(E.U[l], acc);
        int s = 0;
        for (int w = 0; w < 24; w++) s += CL[l][w] * E.U[l][w];
        E.cHc[l] = s % 7;
        memset(E.EPS[l], 0, 64); memset(E.PHI[l], 0, 64);
        for (int e = 0; e < O.ne; e++) E.EPS[l][e] = (E.U[l][O.ea[e]] + E.U[l][O.eb[e]]) % 7;
        for (int f = 0; f < O.nf; f++) E.PHI[l][f] = (E.U[l][12 + O.fa[f]] + E.U[l][12 + O.fb[f]]) % 7;
    }
    // T tables: rows beyond ne/nf left as garbage-free zeros
    memset(E.Txx, 0, sizeof E.Txx); memset(E.Txy, 0, sizeof E.Txy); memset(E.Tyx, 0, sizeof E.Tyx); memset(E.Tyy, 0, sizeof E.Tyy);
    build_T(E, 0, 0, O.vE1, O.vE2, O.ne, O.ea, O.eb, E.Txx);
    build_T(E, 0, 1, O.vF1, O.vF2, O.ne, O.ea, O.eb, E.Txy);
    build_T(E, 1, 0, O.vE1, O.vE2, O.nf, O.fa, O.fb, E.Tyx);
    build_T(E, 1, 1, O.vF1, O.vF2, O.nf, O.fa, O.fb, E.Tyy);
    // zero the lanes beyond ne / nf (build_T fills them with index-0 lookups)
    for (int r = 0; r < 64; r++) { for (int c = O.ne; c < 64; c++) { E.Txx[r][c] = 0; E.Tyx[r][c] = 0; } for (int c = O.nf; c < 64; c++) { E.Txy[r][c] = 0; E.Tyy[r][c] = 0; } }
    memset(E.dXX, 0, 64); memset(E.dYY, 0, 64);
    for (int e = 0; e < O.ne; e++) { int a = O.ea[e], b = O.eb[e]; E.dXX[e] = (E.H[a][a] + E.H[b][b] + 2 * E.H[a][b]) % 7; }
    for (int f = 0; f < O.nf; f++) { int a = O.fa[f], b = O.fb[f]; E.dYY[f] = (E.H[12 + a][12 + a] + E.H[12 + b][12 + b] + 2 * E.H[12 + a][12 + b]) % 7; }
}
static inline int bHb(const Env& E, int l, int e, int f) {
    return (E.cHc[l] + 4 * (E.dXX[e] + 7 - E.EPS[l][e]) + 4 * (E.dYY[f] + 7 - E.PHI[l][f]) + E.Txy[e][f]) % 7;
}
static int pcode(const int* v, int k) {
    int lead = -1; for (int i = 0; i < k; i++) if (v[i]) { lead = i; break; }
    if (lead < 0) return -1; int iv = inv7[v[lead]]; int c = 0; for (int i = k - 1; i >= 0; i--) c = c * 7 + v[i] * iv % 7; return c;
}
static void build_dirs(Env& E);
static void build_raw(const Orb& O, Env& E, bool needDirs) {
    u64 KM[64]; int kz[12];
    for (int S = 0; S < 12; S++) { int m = 0; for (int T = 0; T < 12; T++) if (E.Kt[S][T]) m |= 1 << T; kz[S] = m; }
    for (int e = 0; e < O.ne; e++) KM[e] = O.PMF[kz[O.ea[e]] & kz[O.eb[e]]];
    int nxz[12], nyz[12];
    for (int y = 0; y < 12; y++) { int a = 0, b = 0; for (int S = 0; S < 12; S++) { if (E.Nx[y][S]) a |= 1 << S; if (E.Ny[y][S]) b |= 1 << S; } nxz[y] = a; nyz[y] = b; }
    E.nrawtot = 0;
    for (int l = 0; l < NL; l++) {
        int Pp = LA[l], Q = LB[l];
        int sx = 0, sy = 0; for (int w = 0; w < 12; w++) { sx += CL[l][w]; sy += CL[l][12 + w]; }
        memset(E.rawm[l], 0, sizeof E.rawm[l]); E.nraw[l] = 0; E.eAllL[l] = 0;
        E.okS[l] = (sx % 7 == 4 && sy % 7 == 4);
        for (int j = 0; j < 3; j++) { int s = 0; if (j < E.k) for (int w = 0; w < 24; w++) s += CL[l][w] * E.K[j][w]; E.c0[l][j] = s % 7; }
        if (!E.okS[l]) continue;
        u64 eAll = O.PME[nxz[Pp] & nxz[Q]], fAll = O.PMF[nyz[Pp] & nyz[Q]];
        u64 eNZ = 0;
        for (u64 em = eAll; em; em &= em - 1) { int e = __builtin_ctzll(em); u64 m = fAll & KM[e]; E.rawm[l][e] = m; E.nraw[l] += __builtin_popcountll(m); if (m) eNZ |= 1ULL << e; }
        E.eAllL[l] = eNZ;
        E.nrawtot += E.nraw[l];
    }
    for (int j = 0; j < 3; j++) { memset(E.BE[j], 0, 64); memset(E.BF[j], 0, 64);
        if (j < E.k) { for (int e = 0; e < O.ne; e++) E.BE[j][e] = md(-2 * (E.K[j][O.ea[e]] + E.K[j][O.eb[e]]));
                       for (int f = 0; f < O.nf; f++) E.BF[j][f] = md(-2 * (E.K[j][12 + O.fa[f]] + E.K[j][12 + O.fb[f]])); } }
    for (int l = 0; l < NL; l++) { E.hasZero[l] = false; memset(E.dirs[l], 0, sizeof E.dirs[l]); }
    if (!needDirs || E.k == 0) return;
    build_dirs(E);
}
static void build_dirs(Env& E) {
    for (int l = 0; l < NL; l++) { E.hasZero[l] = false; memset(E.dirs[l], 0, sizeof E.dirs[l]); }
    if (E.k == 0) return;
    for (int l = 0; l < NL; l++) {
        for (u64 em = E.eAllL[l]; em; em &= em - 1) { int e = __builtin_ctzll(em);
            for (u64 fm = E.rawm[l][e]; fm; fm &= fm - 1) { int f = __builtin_ctzll(fm);
                int b[3]; for (int j = 0; j < E.k; j++) b[j] = (E.c0[l][j] + E.BE[j][e] + E.BF[j][f]) % 7;
                int pc = pcode(b, E.k);
                if (pc < 0) E.hasZero[l] = true; else E.dirs[l][pc >> 6] |= 1ULL << (pc & 63);
            } }
    }
}

// ============================================================== OCN unary option filter (from r18 fast22b.cpp)
// Outer u with label {a,b} and option (e,f); local graph {v,x,x',12 points, X_x, X_x'} + u. For every local h the common
// neighbours of u and h are <= lambda = 1 (u ~ h) or <= mu = 2: points R: [R' in lab]+[R in e]+[R in f] <= (R in lab ? 1:2);
// (x;S): [S in lab]+[mu S in e]+[phi S in f] <= (S in e ? 1:2); (x';T): [T in lab]+[nu T in f]+[phi^-1 T in e] <= (T in f ? 1:2).
// For fixed (label, e) this says that f avoids a point set FP; returns the allowed f-pairs.
static u64 ocn_allowed(const Orb& O, const Env& E, int l, int e) {
    int a = LA[l], b = LB[l]; int lab = (1 << a) | (1 << b); int em = (1 << O.ea[e]) | (1 << O.eb[e]);
    int FP = 0;
    for (int R = 0; R < 12; R++) { int base = ((lab >> R & 1) ? 1 : 2) - (lab >> (R ^ 1) & 1) - (em >> R & 1); if (base == 0) FP |= 1 << R; }
    for (int S = 0; S < 12; S++) { int base = ((em >> S & 1) ? 1 : 2) - (lab >> S & 1) - (em >> O.mu[S] & 1); if (base == 0) FP |= 1 << E.phi[S]; }
    for (int T = 0; T < 12; T++) { int c = (lab >> T & 1) + (em >> E.phinv[T] & 1); if (c >= 2) FP |= (1 << T) | (1 << O.nu[T]); }
    return O.PMF[(~FP) & 0xFFF];
}
static bool OCN_ON = false;          // production option: apply the OCN filter to the raw (e, f) masks
static void apply_ocn(const Orb& O, Env& E) {
    E.nrawtot = 0;
    for (int l = 0; l < NL; l++) { u64 eNZ = 0; E.nraw[l] = 0;
        for (u64 em = E.eAllL[l]; em; em &= em - 1) { int e = __builtin_ctzll(em); u64 m = E.rawm[l][e] & ocn_allowed(O, E, l, e); E.rawm[l][e] = m; if (m) eNZ |= 1ULL << e; E.nraw[l] += __builtin_popcountll(m); }
        E.eAllL[l] = eNZ; E.nrawtot += E.nraw[l]; }
}

// ============================================================== Pi context (imp20 make_pictx)
struct PiCtx {
    int rho = 0, nC = 0; int pi[3] = {0, 0, 0}; int pivc = 0; int chiC = 1; int dq[3] = {1, 1, 1}; bool valid = true;
    int cvec[24]; u8 hc[24]; int kappa = 0; int W0[NL]; u8 WE[64], WF[64];
    int mode = 0;   // 0: rho0 nC0, 1: rho0 nC1, 2: rho0 nC2, 3: rho0 nC3, 4: rho1 nC0, 5: rho1 nC1
};
static bool make_pictx(const Orb& O, const Env& E, int rho, const int* piv_, int delta, PiCtx& C) {
    C.rho = rho; C.nC = E.n0 - 2 * rho; C.valid = true;
    if (C.nC < 0 || rho > 1) { C.valid = false; return false; }
    if (rho == 1) { for (int j = 0; j < E.k; j++) C.pi[j] = piv_[j]; int c = 0; while (!C.pi[c]) c++; C.pivc = c; }
    int chiC = delta * (E.detsq ? 1 : -1) * ((rho & 1) ? -1 : 1);
    C.chiC = chiC;
    if (C.nC == 0 && chiC != 1 && !anydisc) { C.valid = false; return false; }
    for (int j = 0; j < 3; j++) C.dq[j] = 1;
    if (C.nC > 0 && chiC == -1) C.dq[C.nC - 1] = 3;
    C.mode = rho == 0 ? C.nC : 4 + C.nC;
    memset(C.cvec, 0, sizeof C.cvec); memset(C.hc, 0, sizeof C.hc); C.kappa = 0;
    memset(C.W0, 0, sizeof C.W0); memset(C.WE, 0, 64); memset(C.WF, 0, 64);
    if (rho == 1) {
        MI rows = E.K; VI s1(24, 0), s2(24, 0); for (int j = 0; j < 12; j++) { s1[j] = 1; s2[12 + j] = 1; } rows.push_back(s1); rows.push_back(s2);
        VI rhs(rows.size(), 0); for (int j = 0; j < E.k; j++) rhs[j] = C.pi[j];
        VI x; if (!solve_sys(rows, rhs, 24, x)) { C.valid = false; return false; }
        for (int w = 0; w < 24; w++) C.cvec[w] = x[w];
        int kap = 0;
        for (int w = 0; w < 24; w++) { int s = 0; for (int j = 0; j < 24; j++) s += E.H[w][j] * C.cvec[j]; C.hc[w] = s % 7; kap += C.cvec[w] * C.hc[w]; }
        C.kappa = kap % 7;
        for (int l = 0; l < NL; l++) { int s = 0; for (int w = 0; w < 24; w++) s += C.hc[w] * CL[l][w]; C.W0[l] = s % 7; }
        for (int e = 0; e < O.ne; e++) C.WE[e] = md(-2 * (C.hc[O.ea[e]] + C.hc[O.eb[e]]));
        for (int f = 0; f < O.nf; f++) C.WF[f] = md(-2 * (C.hc[12 + O.fa[f]] + C.hc[12 + O.fb[f]]));
    }
    return true;
}

// ============================================================== quadratic form solution lists
static int NCODE_[4] = {1, 7, 49, 343};
static vector<int> QSOL[4][2][7];     // [nC][dqlast==3][s] -> codes c (ascending) with Q(c) = s
static void init_qsol() {
    for (int n = 0; n <= 3; n++) for (int v = 0; v < 2; v++) {
        int dq[3] = {1, 1, 1}; if (n > 0 && v) dq[n - 1] = 3;
        for (int s = 0; s < 7; s++) QSOL[n][v][s].clear();
        for (int c = 0; c < NCODE_[n]; c++) { int x = c, Q = 0; for (int j = 0; j < n; j++) { int d = x % 7; x /= 7; Q += dq[j] * d * d; } QSOL[n][v][Q % 7].push_back(c); }
    }
}

// ============================================================== option lists (imp20 order)
struct OptList { int n = 0; vector<u8> E, F, X1, X2; void clear() { n = 0; E.clear(); F.clear(); X1.clear(); X2.clear(); }
    void push(int e, int f, int x1, int x2) { E.push_back(e); F.push_back(f); X1.push_back(x1); X2.push_back(x2); n++; } };
// X1/X2 packing: mode1: X1=c ; mode2: X1=c0*8+c1 ; mode3: X1=c0*8+c1, X2=c2 ; mode4: X1=t*8+(a-w) ; mode5: X1=t*8+(a-w), X2=c
static long gen_label(const Orb& O, const Env& E, const PiCtx& C, int l, OptList& L, long cap) {
    L.clear();
    if (!E.okS[l]) return 0;
    int k = E.k; int dqv = (C.nC > 0 && C.dq[C.nC - 1] == 3) ? 1 : 0;
    for (u64 em = E.eAllL[l]; em; em &= em - 1) {
        int e = __builtin_ctzll(em);
        int pre = (E.cHc[l] + 4 * (E.dXX[e] + 7 - E.EPS[l][e])) % 7;
        for (u64 fm = E.rawm[l][e]; fm; fm &= fm - 1) {
            int f = __builtin_ctzll(fm);
            int beta[3] = {0, 0, 0};
            for (int j = 0; j < k; j++) beta[j] = (E.c0[l][j] + E.BE[j][e] + E.BF[j][f]) % 7;
            int bhb = (pre + 4 * (E.dYY[f] + 7 - E.PHI[l][f]) + E.Txy[e][f]) % 7;
            if (C.rho == 0) {
                bool z = true; for (int j = 0; j < k; j++) if (beta[j]) { z = false; break; }
                if (!z) continue;
                int s = md(5 - bhb);
                const vector<int>& cs = QSOL[C.nC][dqv][s];
                for (int c : cs) {
                    int x1 = 0, x2 = 0;
                    if (C.nC == 1) x1 = c; else if (C.nC == 2) x1 = (c % 7) * 8 + c / 7; else if (C.nC == 3) { x1 = (c % 7) * 8 + (c / 7) % 7; x2 = c / 49; }
                    L.push(e, f, x1, x2);
                }
            } else {
                int t = beta[C.pivc]; bool in = true;
                for (int j = 0; j < k; j++) if ((t * C.pi[j] - beta[j]) % 7) { in = false; break; }
                if (!in) continue;
                int w = (C.W0[l] + C.WE[e] + C.WF[f]) % 7;
                int nrm0 = md(bhb - 2 * t * w + t * t * C.kappa);
                int nct = NCODE_[C.nC];
                for (int c = 0; c < nct; c++) {
                    int Q = (C.nC == 1) ? C.dq[0] * c * c : 0;
                    int s = md(5 - nrm0 - Q);
                    if (t) { int a = s * inv7[(2 * t) % 7] % 7; L.push(e, f, t * 8 + md(a - w), c); }
                    else if (s == 0) { for (int a = 0; a < 7; a++) L.push(e, f, md(a - w), c); }
                }
            }
            if (L.n > cap) return L.n;
        }
    }
    return L.n;
}

// vectorised version: the relation test (beta = 0, or beta in <pi>) runs on 64 f-lanes per (l, e); only passing (e, f)
// are expanded in scalar code.  Same lists, same order as gen_label (checked in selfcheck).
static long gen_label_vec(const Orb& O, const Env& E, const PiCtx& C, int l, OptList& L, long cap) {
    L.clear();
    if (!E.okS[l]) return 0;
    const int k = E.k; const int dqv = (C.nC > 0 && C.dq[C.nC - 1] == 3) ? 1 : 0;
    V BFv[3]; for (int j = 0; j < k; j++) BFv[j] = _mm512_loadu_si512(E.BF[j]);
    const V zero = _mm512_setzero_si512();
    for (u64 em = E.eAllL[l]; em; em &= em - 1) {
        const int e = __builtin_ctzll(em);
        u64 fm = E.rawm[l][e];
        if (k > 0) {
            V b[3];
            for (int j = 0; j < k; j++) b[j] = red21(_mm512_add_epi8(_mm512_set1_epi8((char)(E.c0[l][j] + E.BE[j][e])), BFv[j]));
            if (C.rho == 0) { for (int j = 0; j < k; j++) fm &= _mm512_cmpeq_epi8_mask(b[j], zero); }
            else { const V t = b[C.pivc]; for (int j = 0; j < k; j++) if (j != C.pivc) fm &= _mm512_cmpeq_epi8_mask(b[j], _mm512_shuffle_epi8(TAB_MUL[C.pi[j]], t)); }
        }
        if (!fm) continue;
        const int pre = (E.cHc[l] + 4 * (E.dXX[e] + 7 - E.EPS[l][e])) % 7;
        for (; fm; fm &= fm - 1) {
            const int f = __builtin_ctzll(fm);
            const int bhb = (pre + 4 * (E.dYY[f] + 7 - E.PHI[l][f]) + E.Txy[e][f]) % 7;
            if (C.rho == 0) {
                const vector<int>& cs = QSOL[C.nC][dqv][md(5 - bhb)];
                for (int c : cs) {
                    int x1 = 0, x2 = 0;
                    if (C.nC == 1) x1 = c; else if (C.nC == 2) x1 = (c % 7) * 8 + c / 7; else if (C.nC == 3) { x1 = (c % 7) * 8 + (c / 7) % 7; x2 = c / 49; }
                    L.push(e, f, x1, x2);
                }
            } else {
                const int t = (E.c0[l][C.pivc] + E.BE[C.pivc][e] + E.BF[C.pivc][f]) % 7;
                const int w = (C.W0[l] + C.WE[e] + C.WF[f]) % 7;
                const int nrm0 = md(bhb - 2 * t * w + t * t * C.kappa);
                const int nct = NCODE_[C.nC];
                for (int c = 0; c < nct; c++) {
                    const int Q = (C.nC == 1) ? C.dq[0] * c * c : 0;
                    const int s = md(5 - nrm0 - Q);
                    if (t) { int a = s * inv7[(2 * t) % 7] % 7; L.push(e, f, t * 8 + md(a - w), c); }
                    else if (s == 0) { for (int a = 0; a < 7; a++) L.push(e, f, md(a - w), c); }
                }
            }
        }
        if (L.n > cap) return L.n;
    }
    return L.n;
}

// option count of a label without building the list (same number as gen_label_vec(...).n; checked in selfcheck)
static long count_label(const Orb& O, const Env& E, const PiCtx& C, int l) {
    if (!E.okS[l]) return 0;
    const int k = E.k; const int dqv = (C.nC > 0 && C.dq[C.nC - 1] == 3) ? 1 : 0;
    alignas(64) u8 ns0[16] = {0}, nsT0[16] = {0}, m5[16] = {0}, tk[16] = {0}, x8[16] = {0}; alignas(64) u8 t2w[64] = {0};
    for (int v = 0; v < 7; v++) { m5[v] = md(5 - v); x8[v] = 8 * v; tk[v] = (v * v * C.kappa) % 7; }
    if (C.rho == 0) for (int sv = 0; sv < 7; sv++) ns0[sv] = QSOL[C.nC][dqv][sv].size();
    else for (int nr = 0; nr < 7; nr++) nsT0[nr] = (C.nC == 0) ? (nr == 5 ? 7 : 0) : 7 * QSOL[1][dqv][md(5 - nr)].size();   // t = 0, by nrm0
    for (int a = 0; a < 7; a++) for (int b = 0; b < 7; b++) t2w[a * 8 + b] = (2 * a * b) % 7;
    const V Vns0 = bc16(ns0), VnsT0 = bc16(nsT0), Vm5 = bc16(m5), Vtk = bc16(tk), Vx8 = bc16(x8), Vt2w = _mm512_load_si512(t2w);
    const V VtNZ = _mm512_set1_epi8((char)NCODE_[C.nC]);        // t != 0: one option per c
    alignas(64) u8 fy[64]; memset(fy, 0, 64);
    for (int f = 0; f < O.nf; f++) fy[f] = (4 * (E.dYY[f] + 7 - E.PHI[l][f])) % 7;
    const V FY = _mm512_load_si512(fy), zero = _mm512_setzero_si512();
    V BFv[3]; for (int j = 0; j < k; j++) BFv[j] = _mm512_loadu_si512(E.BF[j]);
    const V WFv = _mm512_loadu_si512(C.WF);
    long cnt = 0;
    for (u64 em = E.eAllL[l]; em; em &= em - 1) {
        const int e = __builtin_ctzll(em);
        u64 fm = E.rawm[l][e];
        V b[3] = {zero, zero, zero};
        for (int j = 0; j < k; j++) b[j] = red21(_mm512_add_epi8(_mm512_set1_epi8((char)(E.c0[l][j] + E.BE[j][e])), BFv[j]));
        if (C.rho == 0) { for (int j = 0; j < k; j++) fm &= _mm512_cmpeq_epi8_mask(b[j], zero); }
        else { const V t = b[C.pivc]; for (int j = 0; j < k; j++) if (j != C.pivc) fm &= _mm512_cmpeq_epi8_mask(b[j], _mm512_shuffle_epi8(TAB_MUL[C.pi[j]], t)); }
        if (!fm) continue;
        const int pre = (E.cHc[l] + 4 * (E.dXX[e] + 7 - E.EPS[l][e])) % 7;
        const V bh = red21(_mm512_add_epi8(_mm512_add_epi8(_mm512_set1_epi8((char)pre), FY), _mm512_load_si512(E.Txy[e])));
        V n;
        if (C.rho == 0) n = _mm512_shuffle_epi8(Vns0, _mm512_shuffle_epi8(Vm5, bh));
        else {
            const V t = b[C.pivc];
            const V w = red21(_mm512_add_epi8(_mm512_set1_epi8((char)(C.W0[l] + C.WE[e])), WFv));
            const V tw = _mm512_permutexvar_epi8(_mm512_add_epi8(_mm512_shuffle_epi8(Vx8, t), w), Vt2w);
            const V nr = red21(_mm512_add_epi8(_mm512_sub_epi8(_mm512_add_epi8(bh, _mm512_set1_epi8(7)), tw), _mm512_shuffle_epi8(Vtk, t)));
            const __mmask64 tz = _mm512_cmpeq_epi8_mask(t, zero);
            n = _mm512_mask_blend_epi8(tz, VtNZ, _mm512_shuffle_epi8(VnsT0, nr));
        }
        cnt += _mm512_reduce_add_epi64(_mm512_sad_epu8(_mm512_maskz_mov_epi8(fm, n), zero));
    }
    return cnt;
}

// ============================================================== Witt symmetry tables (subspaces of F_7^n, n <= 3)
struct SymTab {
    int n = 0, NC = 1, nsub = 0;
    vector<vector<int>> basis;          // generators (codes)
    vector<int> span;                   // [S*NC + c]
    vector<u8> allowed[2];              // [dqvariant][S*NC + c]
};
static SymTab SYM[4];
static void dec(int c, int n, int* v) { for (int i = 0; i < n; i++) { v[i] = c % 7; c /= 7; } }
static int enc(const int* v, int n) { int c = 0; for (int i = n - 1; i >= 0; i--) c = c * 7 + v[i]; return c; }
static void init_sym() {
    for (int n = 1; n <= 3; n++) {
        SymTab& T = SYM[n]; T.n = n; T.NC = NCODE_[n];
        int NC = T.NC;
        map<vector<u64>, int> idx; vector<vector<u64>> keys;
        auto closure = [&](const vector<int>& gens) {
            vector<u64> key((NC + 63) / 64, 0);
            int ng = gens.size(); long tot = 1; for (int i = 0; i < ng; i++) tot *= 7;
            for (long cmb = 0; cmb < tot; cmb++) { long x = cmb; int v[3] = {0, 0, 0};
                for (int i = 0; i < ng; i++) { int co = x % 7; x /= 7; int g[3]; dec(gens[i], n, g); for (int j = 0; j < n; j++) v[j] = (v[j] + co * g[j]) % 7; }
                int c = enc(v, n); key[c >> 6] |= 1ULL << (c & 63); }
            return key; };
        vector<int> empty; auto k0 = closure(empty); idx[k0] = 0; keys.push_back(k0); T.basis.push_back(empty);
        for (size_t s = 0; s < T.basis.size(); s++) {
            for (int c = 0; c < NC; c++) {
                if (keys[s][c >> 6] >> (c & 63) & 1) continue;
                vector<int> g = T.basis[s]; g.push_back(c);
                auto key = closure(g);
                if (!idx.count(key)) { idx[key] = T.basis.size(); keys.push_back(key); T.basis.push_back(g); }
            }
        }
        T.nsub = T.basis.size();
        T.span.assign(T.nsub * NC, 0);
        for (int s = 0; s < T.nsub; s++) for (int c = 0; c < NC; c++) {
            if (keys[s][c >> 6] >> (c & 63) & 1) { T.span[s * NC + c] = s; continue; }
            vector<int> g = T.basis[s]; g.push_back(c); T.span[s * NC + c] = idx[closure(g)];
        }
        for (int v = 0; v < 2; v++) {
            int dq[3] = {1, 1, 1}; if (v) dq[n - 1] = 3;
            auto bil = [&](int x, int y) { int a[3], b[3]; dec(x, n, a); dec(y, n, b); int s = 0; for (int j = 0; j < n; j++) s += dq[j] * a[j] * b[j]; return s % 7; };
            T.allowed[v].assign(T.nsub * NC, 1);
            for (int s = 0; s < T.nsub; s++) for (int c = 0; c < NC; c++) {
                if (keys[s][c >> 6] >> (c & 63) & 1) continue;   // in S (includes 0)
                bool ok = true;
                for (int d = 0; d < c && ok; d++) {
                    if (keys[s][d >> 6] >> (d & 63) & 1) continue;
                    bool same = bil(d, d) == bil(c, c);
                    for (int b : T.basis[s]) if (same && bil(d, b) != bil(c, b)) same = false;
                    if (same) ok = false;
                }
                T.allowed[v][s * NC + c] = ok;
            }
        }
    }
}

// ============================================================== search
static const int MAXL = 60;
#ifdef STATS
static long ST_att = 0, ST_lab = 0, ST_chunk = 0, ST_sym = 0, ST_sortc = 0, ST_surv = 0;
static long ST_dnodes[64], ST_datt[64], ST_dsurv[64]; static long ST_staropts = 0, ST_stars = 0;
static unsigned long long CYC[8]; static long ST_kcsurv = 0, ST_labf = 0; static long FS_att = 0, FS_chunk = 0, FS_lanes = 0;
#define TSC() __rdtsc()
#endif
static const u64 ALL60 = (1ULL << 60) - 1;
struct Lvl {
    int n[MAXL], off[MAXL], ord[MAXL]; int nun;
    u8 asg[MAXL];
    int deg[MAXL]; int capE[12], capF[12]; u8 kc[12][12]; u16 tz[16];   // tz[S] = {T : kc[S][T] <= 0}
    u64 usedE, usedF; u64 em[MAXL], fm[MAXL]; u8 tnz[MAXL]; bool spanned; int Sidx;
};
static inline u64 bits_of_bytes(const u8* p, int n) {
    V acc = _mm512_setzero_si512(); const V one = _mm512_set1_epi64(1);
    for (int i = 0; i < n; i += 8) {
        __mmask8 mk = (n - i >= 8) ? 0xFF : (__mmask8)((1u << (n - i)) - 1);
        V idx = _mm512_cvtepu8_epi64(_mm_loadl_epi64((const __m128i*)(p + i)));
        acc = _mm512_or_si512(acc, _mm512_maskz_sllv_epi64(mk, one, idx));
    }
    return _mm512_reduce_or_epi64(acc);
}
struct Search {
    const Orb* O = nullptr; const Env* E = nullptr; const PiCtx* C = nullptr;
    bool deg = false, full = false, sym = false, cov = true; int P = 0;
    long nodelimit = 0, nodes = 0; bool limit = false; long symFiltered = 0;
    int nl = 0; int lab[MAXL];
    u8 K0[MAXL][MAXL], P0[MAXL][MAXL], SH[MAXL][MAXL];
    alignas(64) u8 UtL[24][64];          // U transposed, local label order
    alignas(64) u8 K0v[MAXL][64];        // K0 row of a local label
    alignas(64) u8 P07v[MAXL][64];       // 7 * P0 row
    bool killerFirst = true;
    const u8* allowed = nullptr; const int* spanT = nullptr; int NCODE = 1;
    alignas(64) u8 d0Ev[64], d0Fv[64], EAv[64], EBv[64], FAv[64], FBv[64];
    alignas(64) u8 FBlo[64], FBhi[64]; u16 EBITS[64], FBITS[64], PABITS[256];
    vector<Lvl> L; size_t arena = 0;
    vector<u8> bufE, bufF, bufX1, bufX2, bufP;
    int solE[MAXL], solF[MAXL], solX1[MAXL], solX2[MAXL];   // current path (by local label)
    inline u8* AE(int d) { return bufE.data() + (size_t)d * arena; }
    inline u8* AF(int d) { return bufF.data() + (size_t)d * arena; }
    inline u8* AX1(int d) { return bufX1.data() + (size_t)d * arena; }
    inline u8* AX2(int d) { return bufX2.data() + (size_t)d * arena; }
    inline u8* AP(int d) { return bufP.data() + (size_t)d * arena; }
    inline int code_of(int x1, int x2) const {
        switch (C->mode) { case 1: return x1; case 2: return (x1 >> 3) + 7 * (x1 & 7); case 3: return (x1 >> 3) + 7 * (x1 & 7) + 49 * x2; case 5: return x2; default: return 0; }
    }
    template<int MODE, bool DEG> bool rec(int d);
    // returns 0 infeasible, 1 feasible, 2 limit
    int run(const vector<int>& labs, const vector<const OptList*>& opts);
};

template<int MODE, bool DEG>
bool Search::rec(int d) {
    if (++nodes > nodelimit) { limit = true; return false; }
#ifdef STATS
    ST_dnodes[d]++;
#endif
    Lvl& s = L[d];
    const int nun = s.nun;
    if (nun == 0) {
        if (DEG) { for (int l = 0; l < nl; l++) if (s.deg[l] != 1) return false; }
        if (full && C->rho > 0) return s.spanned;
        return true;
    }
    int* ord = s.ord;
#ifndef USESORT
    // branching label = min domain size, ties -> lowest index (as imp20); the filter order is the killer-first order
    { int bi = 0; for (int i = 1; i < nun; i++) { int x = ord[i], y = ord[bi]; if (s.n[x] < s.n[y] || (s.n[x] == s.n[y] && x < y)) bi = i; } int tmp = ord[0]; ord[0] = ord[bi]; ord[bi] = tmp; }
#else
    for (int i = 1; i < nun; i++) { int x = ord[i]; int nx = s.n[x]; int j = i - 1;
        while (j >= 0 && (s.n[ord[j]] > nx || (s.n[ord[j]] == nx && ord[j] > x))) { ord[j + 1] = ord[j]; j--; } ord[j + 1] = x; }
#endif
    const int bl = ord[0];
    if (s.n[bl] == 0) return false;
    if (full) {
        u64 ce = 0, cf = 0; u8 tz = 0;
        for (int i = 0; i < nun; i++) { int l = ord[i]; ce |= s.em[l]; cf |= s.fm[l]; tz |= s.tnz[l]; }
        if (cov && ((ALL60 & ~s.usedE & ~ce) || (ALL60 & ~s.usedF & ~cf))) return false;
        if (C->rho > 0 && !s.spanned && !tz) return false;
    }
    Lvl& t = L[d + 1];
    const int Lb = lab[bl];
    const int nb = s.n[bl];
    const u8* bE = AE(d) + s.off[bl]; const u8* bF = AF(d) + s.off[bl]; const u8* bX1 = AX1(d) + s.off[bl]; const u8* bX2 = AX2(d) + s.off[bl];
    const u8* bP = AP(d) + s.off[bl];
    const Env& Ev = *E; const Orb& Ob = *O;
    const V v4tab = TAB_MUL[4], v5tab = TAB_MUL[5];
    const V epsB = _mm512_load_si512(Ev.EPS[Lb]), phiB = _mm512_load_si512(Ev.PHI[Lb]);
    const V e5 = _mm512_shuffle_epi8(v5tab, epsB), p5 = _mm512_shuffle_epi8(v5tab, phiB);
    u8* nE = AE(d + 1); u8* nF = AF(d + 1); u8* nX1 = AX1(d + 1); u8* nX2 = AX2(d + 1); u8* nP = AP(d + 1);
    const int nfo = nun - 1; int ford[MAXL]; memcpy(ford, ord + 1, sizeof(int) * nfo);
    for (int ii = 0; ii < nb; ii++) {
        const int e = bE[ii], f = bF[ii], x1 = bX1[ii], x2 = bX2[ii];
        const int pa0 = DEG ? bP[ii] : 255;
        int code = 0;
        if (sym) { code = code_of(x1, x2); if (!allowed[s.Sidx * NCODE + code]) { symFiltered++; continue; } }
#ifdef STATS
        unsigned long long c0 = TSC();
#endif
        const int ea = Ob.ea[e], eb = Ob.eb[e], fa = Ob.fa[f], fb = Ob.fb[f];
#ifdef STATS
        ST_att++; ST_datt[d]++;
#endif
        // per-candidate rows
        const V EIr = _mm512_load_si512(Ob.EI[e]), FIr = _mm512_load_si512(Ob.FI[f]);
        V rowE = _mm512_add_epi8(_mm512_shuffle_epi8(v4tab, _mm512_add_epi8(_mm512_load_si512(Ev.Txx[e]), _mm512_load_si512(Ev.Tyx[f]))), e5);
        V rowF = _mm512_add_epi8(_mm512_shuffle_epi8(v4tab, _mm512_add_epi8(_mm512_load_si512(Ev.Txy[e]), _mm512_load_si512(Ev.Tyy[f]))), p5);
        rowE = red14(rowE); rowF = red14(rowF);
        V xt1 = _mm512_setzero_si512(), xt2 = _mm512_setzero_si512();
        int tval = 0;
        if (MODE == 1) { xt2 = TAB_MUL[(C->dq[0] * x1) % 7]; }
        if (MODE == 2 || MODE == 3) { int g1 = (C->dq[0] * (x1 >> 3)) % 7, g2 = (C->dq[1] * (x1 & 7)) % 7; xt1 = _mm512_load_si512(XC[g1 * 7 + g2]); }
        if (MODE == 3) { xt2 = TAB_MUL[(C->dq[2] * x2) % 7]; }
        if (MODE == 4 || MODE == 5) { tval = x1 >> 3; int aw = x1 & 7; int al = (aw + tval * C->kappa) % 7; xt1 = _mm512_load_si512(XT[al * 7 + tval]); }
        if (MODE == 5) { xt2 = TAB_MUL[(C->dq[0] * x2) % 7]; }
        // deg bookkeeping (r02)
        alignas(64) u8 degv[64]; V vokE = _mm512_setzero_si512(), vokF = _mm512_setzero_si512(), vdeg = _mm512_setzero_si512();
        V tzeL = _mm512_setzero_si512(), tzeH = _mm512_setzero_si512();
        if (DEG) {
            memcpy(t.asg, s.asg, nl); memcpy(t.deg, s.deg, sizeof(int) * nl);
            t.asg[bl] = 1;
            memcpy(t.capE, s.capE, sizeof t.capE); memcpy(t.capF, s.capF, sizeof t.capF); memcpy(t.kc, s.kc, sizeof t.kc);
            t.capE[ea]--; t.capE[eb]--; t.capF[fa]--; t.capF[fb]--;
            t.kc[ea][fa]--; t.kc[ea][fb]--; t.kc[eb][fa]--; t.kc[eb][fb]--;
            int d0 = (ea == P || eb == P) + (fa == P || fb == P);
            t.deg[bl] = d0 + (pa0 != 255);
            if (pa0 != 255) t.deg[pa0]++;
            memset(degv, 0, 64); for (int l = 0; l < nl; l++) degv[l] = t.deg[l] ? 1 : 0;
            alignas(64) u8 ce[64], cf[64]; memset(ce, 0, 64); memset(cf, 0, 64);
            for (int S = 0; S < 12; S++) { ce[S] = t.capE[S] > 0; cf[S] = t.capF[S] > 0; }
            V cev = _mm512_load_si512(ce), cfv = _mm512_load_si512(cf);
            vokE = _mm512_and_si512(_mm512_permutexvar_epi8(_mm512_load_si512(EAv), cev), _mm512_permutexvar_epi8(_mm512_load_si512(EBv), cev));
            vokF = _mm512_and_si512(_mm512_permutexvar_epi8(_mm512_load_si512(FAv), cfv), _mm512_permutexvar_epi8(_mm512_load_si512(FBv), cfv));
            vdeg = _mm512_load_si512(degv);
            memcpy(t.tz, s.tz, sizeof t.tz);
            if (t.kc[ea][fa] <= 0) t.tz[ea] |= 1 << fa; if (t.kc[ea][fb] <= 0) t.tz[ea] |= 1 << fb;
            if (t.kc[eb][fa] <= 0) t.tz[eb] |= 1 << fa; if (t.kc[eb][fb] <= 0) t.tz[eb] |= 1 << fb;
            alignas(64) u8 tzl[64], tzh[64];
            for (int q = 0; q < 16; q++) { tzl[q] = t.tz[q] & 255; tzh[q] = t.tz[q] >> 8; }
            const V vtzl = _mm512_broadcast_i32x4(_mm_load_si128((const __m128i*)tzl)), vtzh = _mm512_broadcast_i32x4(_mm_load_si128((const __m128i*)tzh));
            tzeL = _mm512_or_si512(_mm512_shuffle_epi8(vtzl, _mm512_load_si512(EAv)), _mm512_shuffle_epi8(vtzl, _mm512_load_si512(EBv)));
            tzeH = _mm512_or_si512(_mm512_shuffle_epi8(vtzh, _mm512_load_si512(EAv)), _mm512_shuffle_epi8(vtzh, _mm512_load_si512(EBv)));
        }
        const V vd0E = DEG ? _mm512_load_si512(d0Ev) : _mm512_setzero_si512(), vd0F = DEG ? _mm512_load_si512(d0Fv) : _mm512_setzero_si512();
        bool ok = true; int mE = 0, mF = 0, orAdj = 0;
        size_t pos = 0;
#ifdef STATS
        unsigned long long c1 = TSC(); CYC[0] += c1 - c0;
#endif
        alignas(64) u8 tidx[64];
        {   // TBLK index for every label at once: 7*p0 + K,  K = K0 + 5 (U[ea] + U[eb] + U[12+fa] + U[12+fb])
            V su = _mm512_add_epi8(_mm512_add_epi8(_mm512_load_si512(UtL[ea]), _mm512_load_si512(UtL[eb])), _mm512_add_epi8(_mm512_load_si512(UtL[12 + fa]), _mm512_load_si512(UtL[12 + fb])));
            V kv = red14(_mm512_add_epi8(_mm512_load_si512(K0v[bl]), _mm512_shuffle_epi8(v5tab, red21(su))));
            _mm512_store_si512(tidx, _mm512_add_epi8(_mm512_load_si512(P07v[bl]), kv));
        }
        for (int oi = 0; oi < nfo && ok; oi++) {
            const int l2 = ford[oi];
            const V tbl = _mm512_load_si512(TBLK[tidx[l2]]);
            const V vsh = _mm512_set1_epi8(SH[bl][l2]);
            const int n0 = s.n[l2];
            const u8* E0 = AE(d) + s.off[l2]; const u8* F0 = AF(d) + s.off[l2]; const u8* X10 = AX1(d) + s.off[l2]; const u8* X20 = AX2(d) + s.off[l2]; const u8* PA0 = AP(d) + s.off[l2];
            u8* oE = nE + pos; u8* oF = nF + pos; u8* oX1 = nX1 + pos; u8* oX2 = nX2 + pos; u8* oP = nP + pos;
            int n2 = 0; __mmask64 tzm = 0;
#ifdef STATS
            ST_lab++; ST_chunk += (n0 + 63) / 64;
#endif
            for (int i = 0; i < n0; i += 64) {
                const __mmask64 valid = (n0 - i >= 64) ? ~0ULL : ((1ULL << (n0 - i)) - 1);
                const V ev = _mm512_maskz_loadu_epi8(valid, E0 + i), fv = _mm512_maskz_loadu_epi8(valid, F0 + i);
                const V cnt = _mm512_add_epi8(vsh, _mm512_add_epi8(_mm512_permutexvar_epi8(ev, EIr), _mm512_permutexvar_epi8(fv, FIr)));
                __mmask64 m = valid & _mm512_cmple_epu8_mask(cnt, _mm512_set1_epi8(2));
                V val = _mm512_add_epi8(_mm512_permutexvar_epi8(ev, rowE), _mm512_permutexvar_epi8(fv, rowF));
                V x1v = _mm512_setzero_si512(), x2v = _mm512_setzero_si512();
                if (MODE >= 1) x1v = _mm512_maskz_loadu_epi8(valid, X10 + i);
                if (MODE == 3 || MODE == 5) x2v = _mm512_maskz_loadu_epi8(valid, X20 + i);
                if (MODE == 1) val = _mm512_add_epi8(val, _mm512_shuffle_epi8(xt2, x1v));
                if (MODE >= 2) val = _mm512_add_epi8(val, _mm512_permutexvar_epi8(x1v, xt1));
                if (MODE == 3 || MODE == 5) val = _mm512_add_epi8(val, _mm512_shuffle_epi8(xt2, x2v));
                const V cls = _mm512_permutexvar_epi8(val, tbl);
                const __mmask64 nonm = _mm512_test_epi8_mask(cls, _mm512_set1_epi8(1));
                const __mmask64 adjm = _mm512_test_epi8_mask(cls, _mm512_set1_epi8(2)) & _mm512_cmple_epu8_mask(cnt, _mm512_set1_epi8(1));
                m &= (nonm | adjm);
                V pa2 = _mm512_setzero_si512();
                if (DEG) {
                    m &= _mm512_test_epi8_mask(_mm512_permutexvar_epi8(ev, vokE), _mm512_permutexvar_epi8(ev, vokE));
                    m &= _mm512_test_epi8_mask(_mm512_permutexvar_epi8(fv, vokF), _mm512_permutexvar_epi8(fv, vokF));
                    const V pav = _mm512_maskz_loadu_epi8(valid, PA0 + i);
                    const __mmask64 hadp = _mm512_cmpneq_epi8_mask(pav, _mm512_set1_epi8((char)255));
                    m &= ~(adjm & hadp);
                    pa2 = _mm512_mask_blend_epi8(adjm, pav, _mm512_set1_epi8(bl));
                    const __mmask64 has = _mm512_cmpneq_epi8_mask(pa2, _mm512_set1_epi8((char)255));
                    const V d0v = _mm512_add_epi8(_mm512_permutexvar_epi8(ev, vd0E), _mm512_permutexvar_epi8(fv, vd0F));
                    m &= ~(has & _mm512_cmpgt_epi8_mask(d0v, _mm512_setzero_si512()));
                    const V dg = _mm512_permutexvar_epi8(_mm512_and_si512(pa2, _mm512_set1_epi8(63)), vdeg);
                    m &= ~(has & _mm512_test_epi8_mask(dg, dg));
                    const V hit = _mm512_or_si512(_mm512_and_si512(_mm512_permutexvar_epi8(ev, tzeL), _mm512_permutexvar_epi8(fv, _mm512_load_si512(FBlo))),
                                                  _mm512_and_si512(_mm512_permutexvar_epi8(ev, tzeH), _mm512_permutexvar_epi8(fv, _mm512_load_si512(FBhi))));
                    m &= ~_mm512_test_epi8_mask(hit, hit);
                }
                _mm512_storeu_si512(oE + n2, _mm512_maskz_compress_epi8(m, ev));
                _mm512_storeu_si512(oF + n2, _mm512_maskz_compress_epi8(m, fv));
                if (MODE >= 1) _mm512_storeu_si512(oX1 + n2, _mm512_maskz_compress_epi8(m, x1v));
                if (MODE == 3 || MODE == 5) _mm512_storeu_si512(oX2 + n2, _mm512_maskz_compress_epi8(m, x2v));
                if (DEG) _mm512_storeu_si512(oP + n2, _mm512_maskz_compress_epi8(m, pa2));
                if (MODE >= 4) tzm |= m & _mm512_cmpge_epu8_mask(x1v, _mm512_set1_epi8(8));
                n2 += __builtin_popcountll(m);
            }
#ifdef STATS
            unsigned long long c2 = TSC(); ST_labf++;
#endif
            (void)oP;
#ifdef STATS
            CYC[2] += TSC() - c2; ST_kcsurv += n2;
#endif
            t.n[l2] = n2; t.off[l2] = pos; pos += n2;
#ifdef STATS
            ST_surv += n2;
#endif
            if (n2 == 0) { ok = false; if (killerFirst && oi > 0) { for (int q = oi; q > 0; q--) ford[q] = ford[q - 1]; ford[0] = l2; } break; }
            if (full) { t.em[l2] = cov ? bits_of_bytes(oE, n2) : 0; t.fm[l2] = cov ? bits_of_bytes(oF, n2) : 0; t.tnz[l2] = tzm != 0; }
        }
#ifdef STATS
        unsigned long long c3 = TSC(); CYC[1] += c3 - c1;
#endif
        if (ok && DEG) {
            { const u8* cE = nE; const u8* cF = nF; const u8* cP = nP; int tot = (int)pos; int me = 0, mf = 0, oa = 0;
              for (int k = 0; k < tot; k++) { me |= EBITS[cE[k]]; mf |= FBITS[cF[k]]; oa |= PABITS[cP[k]]; }
              mE = me; mF = mf; orAdj = oa; }
            bool dead = false;
            for (int S = 0; S < 12; S++) { if (t.capE[S] > 0 && !(mE >> S & 1)) dead = true; if (t.capF[S] > 0 && !(mF >> S & 1)) dead = true; }
            if (dead) ok = false;
            else {
                int z = 0, un = 0;
                for (int l = 0; l < nl; l++) { if (t.asg[l]) { if (t.deg[l] == 0) { z++; if (!(orAdj >> l & 1)) ok = false; } } else un++; }
                if (z > un) ok = false;
                if (un == 0) for (int l = 0; l < nl; l++) if (t.deg[l] != 1) ok = false;
            }
        }
#ifdef STATS
        CYC[3] += TSC() - c3;
#endif
        if (!ok) continue;
        t.nun = nfo; memcpy(t.ord, ford, sizeof(int) * nfo);
        t.usedE = s.usedE | (1ULL << e); t.usedF = s.usedF | (1ULL << f);
        t.spanned = s.spanned || (MODE >= 4 && tval != 0);
        t.Sidx = sym ? spanT[s.Sidx * NCODE + code] : 0;
        solE[bl] = e; solF[bl] = f; solX1[bl] = x1; solX2[bl] = x2;
        if (rec<MODE, DEG>(d + 1)) return true;
        if (limit) return false;
    }
    return false;
}

int Search::run(const vector<int>& labs, const vector<const OptList*>& opts) {
    nl = labs.size();
    for (int a = 0; a < nl; a++) lab[a] = labs[a];
    for (int a = 0; a < nl; a++) for (int b = 0; b < nl; b++) {
        int la = lab[a], lb = lab[b];
        int cc = 0; for (int w = 0; w < 24; w++) cc += CL[la][w] * E->U[lb][w];
        K0[a][b] = cc % 7; P0[a][b] = P0L[la][lb]; SH[a][b] = SHL[la][lb];
    }
    memset(UtL, 0, sizeof UtL); memset(K0v, 0, sizeof K0v); memset(P07v, 0, sizeof P07v);
    for (int a = 0; a < nl; a++) { for (int w = 0; w < 24; w++) UtL[w][a] = E->U[lab[a]][w]; for (int b = 0; b < nl; b++) { K0v[a][b] = K0[a][b]; P07v[a][b] = 7 * P0[a][b]; } }
    size_t tot = 0; for (int a = 0; a < nl; a++) tot += opts[a]->n;
    arena = tot + 256;
    size_t need = arena * (nl + 2);
    if (bufE.size() < need) { bufE.resize(need); bufF.resize(need); bufX1.resize(need); bufX2.resize(need); bufP.resize(need); }
    if ((int)L.size() < nl + 2) L.resize(nl + 2);
    memset(d0Ev, 0, 64); memset(d0Fv, 0, 64); memset(EAv, 0, 64); memset(EBv, 0, 64); memset(FAv, 0, 64); memset(FBv, 0, 64);
    for (int e = 0; e < O->ne; e++) { EAv[e] = O->ea[e]; EBv[e] = O->eb[e]; d0Ev[e] = (O->ea[e] == P || O->eb[e] == P); }
    for (int f = 0; f < O->nf; f++) { FAv[f] = O->fa[f]; FBv[f] = O->fb[f]; d0Fv[f] = (O->fa[f] == P || O->fb[f] == P); }
    memset(FBlo, 0, 64); memset(FBhi, 0, 64); memset(EBITS, 0, sizeof EBITS); memset(FBITS, 0, sizeof FBITS); memset(PABITS, 0, sizeof PABITS);
    for (int e = 0; e < O->ne; e++) EBITS[e] = (1 << O->ea[e]) | (1 << O->eb[e]);
    for (int f = 0; f < O->nf; f++) { FBITS[f] = (1 << O->fa[f]) | (1 << O->fb[f]); FBlo[f] = FBITS[f] & 255; FBhi[f] = FBITS[f] >> 8; }
    for (int q = 0; q < MAXL && q < 16; q++) PABITS[q] = 1 << q;     // PABITS[255] = 0
    Lvl& s0 = L[0];
    size_t pos = 0;
    nodes = 0; limit = false; symFiltered = 0;
    for (int a = 0; a < nl; a++) {
        const OptList& Lo = *opts[a];
        int n = 0;
        for (int i = 0; i < Lo.n; i++) {
            if (deg && d0Ev[Lo.E[i]] && d0Fv[Lo.F[i]]) continue;
            AE(0)[pos + n] = Lo.E[i]; AF(0)[pos + n] = Lo.F[i]; AX1(0)[pos + n] = Lo.X1[i]; AX2(0)[pos + n] = Lo.X2[i]; AP(0)[pos + n] = 255; n++;
        }
        s0.n[a] = n; s0.off[a] = pos; pos += n;
        s0.asg[a] = 0; s0.deg[a] = 0; s0.ord[a] = a;
        if (n == 0) return 0;
        if (full) { s0.em[a] = bits_of_bytes(AE(0) + s0.off[a], n); s0.fm[a] = bits_of_bytes(AF(0) + s0.off[a], n);
            u8 tz = 0; if (C->rho > 0) for (int i = 0; i < n; i++) if (AX1(0)[s0.off[a] + i] >= 8) tz = 1; s0.tnz[a] = tz; }
    }
    s0.nun = nl; s0.usedE = s0.usedF = 0; s0.spanned = false; s0.Sidx = 0;
    if (deg) {
        long sE = 0, sF = 0;
        for (int S = 0; S < 12; S++) { s0.capE[S] = E->Nx[P][S]; s0.capF[S] = E->Ny[P][S]; sE += s0.capE[S]; sF += s0.capF[S]; }
        for (int S = 0; S < 12; S++) for (int T = 0; T < 12; T++) s0.kc[S][T] = E->Kt[S][T];
        memset(s0.tz, 0, sizeof s0.tz); for (int S = 0; S < 12; S++) for (int T = 0; T < 12; T++) if (E->Kt[S][T] <= 0) s0.tz[S] |= 1 << T;
        if (nl == 10 && (sE != 20 || sF != 20)) return 0;
    }
    if (sym && C->nC >= 1) { int v = (C->dq[C->nC - 1] == 3) ? 1 : 0; allowed = SYM[C->nC].allowed[v].data(); spanT = SYM[C->nC].span.data(); NCODE = SYM[C->nC].NC; }
    else sym = false;
    bool r = false;
    switch (C->mode * 2 + (deg ? 1 : 0)) {
        case 0: r = rec<0, false>(0); break;  case 1: r = rec<0, true>(0); break;
        case 2: r = rec<1, false>(0); break;  case 3: r = rec<1, true>(0); break;
        case 4: r = rec<2, false>(0); break;  case 5: r = rec<2, true>(0); break;
        case 6: r = rec<3, false>(0); break;  case 7: r = rec<3, true>(0); break;
        case 8: r = rec<4, false>(0); break;  case 9: r = rec<4, true>(0); break;
        case 10: r = rec<5, false>(0); break; case 11: r = rec<5, true>(0); break;
    }
    return r ? 1 : (limit ? 2 : 0);
}

// ============================================================== full search with memoised bitset rows
// Same constraint set and the same tree as Search with full=true, cov=false (min domain, lowest index; candidates in
// option order; Witt filter; span check at the leaf and the t != 0 availability pruning). The domain of a label is a
// bitset over its initial options; the compatibility row of (assigned option, other label) is computed once with the
// same vector test (mask per 64 options) and cached, so a child costs one AND (+ popcount) per unassigned label.
struct BitSearch {
    const Orb* O = nullptr; const Env* E = nullptr; const PiCtx* C = nullptr;
    bool sym = false; long nodelimit = 0, nodes = 0; bool limit = false; long symFiltered = 0, rowsComputed = 0;
    int nl = 0; int lab[MAXL]; int nopt[MAXL]; int W = 1;          // words per domain (multiple of 8)
    vector<u8> OE[MAXL], OF[MAXL], OX1[MAXL], OX2[MAXL];
    vector<u64> TNZ;                                                // [a*W + w]: options with t != 0
    u8 K0[MAXL][MAXL], P0[MAXL][MAXL], SH[MAXL][MAXL];
    alignas(64) u8 UtL[24][64]; alignas(64) u8 K0v[MAXL][64]; alignas(64) u8 P07v[MAXL][64];
    const u8* allowed = nullptr; const int* spanT = nullptr; int NCODE = 1;
    vector<u64> dom;                                                // [(d*nl + a)*W + w]
    vector<int> cnt;                                                // [d*nl + a]
    vector<vector<int>> ordv; vector<int> nunv; vector<char> spannedv; vector<int> Sidxv;
    vector<u64*> blk; vector<u64> rowdone;                          // per global option index: row block / done mask
    vector<int> optBase; vector<vector<u64>> pool; size_t poolUsed = 0, poolsUsed = 0;
    inline int code_of(int x1, int x2) const {
        switch (C->mode) { case 1: return x1; case 2: return (x1 >> 3) + 7 * (x1 & 7); case 3: return (x1 >> 3) + 7 * (x1 & 7) + 49 * x2; case 5: return x2; default: return 0; }
    }
    u64* alloc_block() {
        size_t need = (size_t)nl * W;
        if (pool.empty() || poolUsed + need > pool.back().size()) { pool.emplace_back(max(need, (size_t)1 << 20)); poolUsed = 0; }
        u64* p = pool.back().data() + poolUsed; poolUsed += need; return p;
    }
    template<int MODE> void compute_row(int a, int i, int b, u64* out);
    template<int MODE> bool rec(int d);
    int run(const vector<int>& labs, const vector<const OptList*>& opts);
};
template<int MODE>
void BitSearch::compute_row(int a, int i, int b, u64* out) {
    const Env& Ev = *E; const Orb& Ob = *O;
    const int e = OE[a][i], f = OF[a][i], x1 = OX1[a][i], x2 = OX2[a][i];
    const int ea = Ob.ea[e], eb = Ob.eb[e], fa = Ob.fa[f], fb = Ob.fb[f];
    const int La = lab[a];
    const V v4tab = TAB_MUL[4], v5tab = TAB_MUL[5];
    const V EIr = _mm512_load_si512(Ob.EI[e]), FIr = _mm512_load_si512(Ob.FI[f]);
    V rowE = _mm512_add_epi8(_mm512_shuffle_epi8(v4tab, _mm512_add_epi8(_mm512_load_si512(Ev.Txx[e]), _mm512_load_si512(Ev.Tyx[f]))), _mm512_shuffle_epi8(v5tab, _mm512_load_si512(Ev.EPS[La])));
    V rowF = _mm512_add_epi8(_mm512_shuffle_epi8(v4tab, _mm512_add_epi8(_mm512_load_si512(Ev.Txy[e]), _mm512_load_si512(Ev.Tyy[f]))), _mm512_shuffle_epi8(v5tab, _mm512_load_si512(Ev.PHI[La])));
    rowE = red14(rowE); rowF = red14(rowF);
    V xt1 = _mm512_setzero_si512(), xt2 = _mm512_setzero_si512();
    if (MODE == 1) xt2 = TAB_MUL[(C->dq[0] * x1) % 7];
    if (MODE == 2 || MODE == 3) { int g1 = (C->dq[0] * (x1 >> 3)) % 7, g2 = (C->dq[1] * (x1 & 7)) % 7; xt1 = _mm512_load_si512(XC[g1 * 7 + g2]); }
    if (MODE == 3) xt2 = TAB_MUL[(C->dq[2] * x2) % 7];
    if (MODE == 4 || MODE == 5) { int tv = x1 >> 3, aw = x1 & 7; int al = (aw + tv * C->kappa) % 7; xt1 = _mm512_load_si512(XT[al * 7 + tv]); }
    if (MODE == 5) xt2 = TAB_MUL[(C->dq[0] * x2) % 7];
    const int K = (K0[a][b] + 5 * (UtL[ea][b] + UtL[eb][b] + UtL[12 + fa][b] + UtL[12 + fb][b])) % 7;
    const V tbl = _mm512_load_si512(TBLK[P0[a][b] * 7 + K]);
    const V vsh = _mm512_set1_epi8(SH[a][b]);
    const int n0 = nopt[b]; const u8* E0 = OE[b].data(); const u8* F0 = OF[b].data(); const u8* X10 = OX1[b].data(); const u8* X20 = OX2[b].data();
    int w = 0;
    for (int i0 = 0; i0 < n0; i0 += 64, w++) {
        const __mmask64 valid = (n0 - i0 >= 64) ? ~0ULL : ((1ULL << (n0 - i0)) - 1);
        const V ev = _mm512_maskz_loadu_epi8(valid, E0 + i0), fv = _mm512_maskz_loadu_epi8(valid, F0 + i0);
        const V cn = _mm512_add_epi8(vsh, _mm512_add_epi8(_mm512_permutexvar_epi8(ev, EIr), _mm512_permutexvar_epi8(fv, FIr)));
        __mmask64 m = valid & _mm512_cmple_epu8_mask(cn, _mm512_set1_epi8(2));
        V val = _mm512_add_epi8(_mm512_permutexvar_epi8(ev, rowE), _mm512_permutexvar_epi8(fv, rowF));
        V x1v = _mm512_setzero_si512(), x2v = _mm512_setzero_si512();
        if (MODE >= 1) x1v = _mm512_maskz_loadu_epi8(valid, X10 + i0);
        if (MODE == 3 || MODE == 5) x2v = _mm512_maskz_loadu_epi8(valid, X20 + i0);
        if (MODE == 1) val = _mm512_add_epi8(val, _mm512_shuffle_epi8(xt2, x1v));
        if (MODE >= 2) val = _mm512_add_epi8(val, _mm512_permutexvar_epi8(x1v, xt1));
        if (MODE == 3 || MODE == 5) val = _mm512_add_epi8(val, _mm512_shuffle_epi8(xt2, x2v));
        const V cls = _mm512_permutexvar_epi8(val, tbl);
        const __mmask64 nonm = _mm512_test_epi8_mask(cls, _mm512_set1_epi8(1));
        const __mmask64 adjm = _mm512_test_epi8_mask(cls, _mm512_set1_epi8(2)) & _mm512_cmple_epu8_mask(cn, _mm512_set1_epi8(1));
        out[w] = m & (nonm | adjm);
    }
    for (; w < W; w++) out[w] = 0;
    rowsComputed++;
}
template<int MODE>
bool BitSearch::rec(int d) {
    if (++nodes > nodelimit) { limit = true; return false; }
    const int nun = nunv[d];
    if (nun == 0) return C->rho > 0 ? spannedv[d] != 0 : true;
    int* ord = ordv[d].data();
    const int* cn = &cnt[(size_t)d * nl];
    for (int i = 1; i < nun; i++) { int x = ord[i]; int nx = cn[x]; int j = i - 1;
        while (j >= 0 && (cn[ord[j]] > nx || (cn[ord[j]] == nx && ord[j] > x))) { ord[j + 1] = ord[j]; j--; } ord[j + 1] = x; }
    const int bl = ord[0];
    if (cn[bl] == 0) return false;
    const u64* D = &dom[(size_t)d * nl * W];
    if (C->rho > 0 && !spannedv[d]) {
        bool any = false;
        for (int q = 0; q < nun && !any; q++) { int a = ord[q]; const u64* x = D + (size_t)a * W; const u64* tz = &TNZ[(size_t)a * W]; for (int w = 0; w < W; w++) if (x[w] & tz[w]) { any = true; break; } }
        if (!any) return false;
    }
    const int nfo = nun - 1; int ford[MAXL]; memcpy(ford, ord + 1, sizeof(int) * nfo);
    u64* ND = &dom[(size_t)(d + 1) * nl * W]; int* ncn = &cnt[(size_t)(d + 1) * nl];
    const u64* Dbl = D + (size_t)bl * W;
    const __mmask8 wm = (W >= 8) ? 0xFF : (__mmask8)((1u << W) - 1);
    for (int w0 = 0; w0 < W; w0++) for (u64 bits = Dbl[w0]; bits; bits &= bits - 1) {
        const int ii = w0 * 64 + __builtin_ctzll(bits);
        const int x1 = OX1[bl][ii], x2 = OX2[bl][ii];
        int code = 0;
        if (sym) { code = code_of(x1, x2); if (!allowed[Sidxv[d] * NCODE + code]) { symFiltered++; continue; } }
        const int gi = optBase[bl] + ii;
        if (!blk[gi]) { blk[gi] = alloc_block(); rowdone[gi] = 0; }
        u64* B = blk[gi];
        bool ok = true;
        for (int oi = 0; oi < nfo; oi++) {
            const int b = ford[oi];
            u64* R = B + (size_t)b * W;
            if (!(rowdone[gi] >> b & 1)) { compute_row<MODE>(bl, ii, b, R); rowdone[gi] |= 1ULL << b; }
            int c = 0;
            const u64* Db = D + (size_t)b * W; u64* NDb = ND + (size_t)b * W;
            for (int w = 0; w < W; w += 8) {
                __mmask8 mk = (W - w >= 8) ? 0xFF : wm;
                V x = _mm512_and_si512(_mm512_maskz_loadu_epi64(mk, Db + w), _mm512_maskz_loadu_epi64(mk, R + w));
                _mm512_mask_storeu_epi64(NDb + w, mk, x);
                c += (int)_mm512_reduce_add_epi64(_mm512_popcnt_epi64(x));
            }
            ncn[b] = c;
            if (c == 0) { ok = false; if (oi > 0) { for (int q = oi; q > 0; q--) ford[q] = ford[q - 1]; ford[0] = b; } break; }
        }
        if (!ok) continue;
        nunv[d + 1] = nfo; memcpy(ordv[d + 1].data(), ford, sizeof(int) * nfo);
        spannedv[d + 1] = spannedv[d] || (MODE >= 4 && (x1 >> 3) != 0);
        Sidxv[d + 1] = sym ? spanT[Sidxv[d] * NCODE + code] : 0;
        if (rec<MODE>(d + 1)) return true;
        if (limit) return false;
    }
    return false;
}
int BitSearch::run(const vector<int>& labs, const vector<const OptList*>& opts) {
    nl = labs.size(); int maxn = 1;
    for (int a = 0; a < nl; a++) { lab[a] = labs[a]; nopt[a] = opts[a]->n; maxn = max(maxn, nopt[a]);
        OE[a] = opts[a]->E; OF[a] = opts[a]->F; OX1[a] = opts[a]->X1; OX2[a] = opts[a]->X2;
        OE[a].resize(nopt[a] + 64, 0); OF[a].resize(nopt[a] + 64, 0); OX1[a].resize(nopt[a] + 64, 0); OX2[a].resize(nopt[a] + 64, 0); }
    W = ((maxn + 63) / 64 + 7) / 8 * 8;
    for (int a = 0; a < nl; a++) for (int b = 0; b < nl; b++) {
        int la = lab[a], lb = lab[b]; int cc = 0; for (int w = 0; w < 24; w++) cc += CL[la][w] * E->U[lb][w];
        K0[a][b] = cc % 7; P0[a][b] = P0L[la][lb]; SH[a][b] = SHL[la][lb];
    }
    memset(UtL, 0, sizeof UtL);
    for (int a = 0; a < nl; a++) for (int w = 0; w < 24; w++) UtL[w][a] = E->U[lab[a]][w];
    dom.assign((size_t)(nl + 2) * nl * W, 0); cnt.assign((size_t)(nl + 2) * nl, 0);
    ordv.assign(nl + 2, vector<int>(MAXL, 0)); nunv.assign(nl + 2, 0); spannedv.assign(nl + 2, 0); Sidxv.assign(nl + 2, 0);
    TNZ.assign((size_t)nl * W, 0);
    optBase.assign(nl + 1, 0); for (int a = 0; a < nl; a++) optBase[a + 1] = optBase[a] + nopt[a];
    blk.assign(optBase[nl], nullptr); rowdone.assign(optBase[nl], 0); pool.clear(); poolUsed = 0;
    nodes = 0; limit = false; symFiltered = 0; rowsComputed = 0;
    for (int a = 0; a < nl; a++) {
        if (nopt[a] == 0) return 0;
        u64* D0 = &dom[(size_t)a * W];
        for (int i = 0; i < nopt[a]; i++) { D0[i >> 6] |= 1ULL << (i & 63); if (C->rho > 0 && OX1[a][i] >= 8) TNZ[(size_t)a * W + (i >> 6)] |= 1ULL << (i & 63); }
        cnt[a] = nopt[a]; ordv[0][a] = a;
    }
    nunv[0] = nl; spannedv[0] = 0; Sidxv[0] = 0;
    if (sym && C->nC >= 1) { int v = (C->dq[C->nC - 1] == 3) ? 1 : 0; allowed = SYM[C->nC].allowed[v].data(); spanT = SYM[C->nC].span.data(); NCODE = SYM[C->nC].NC; }
    else sym = false;
    bool r = false;
    switch (C->mode) { case 0: r = rec<0>(0); break; case 1: r = rec<1>(0); break; case 2: r = rec<2>(0); break;
                       case 3: r = rec<3>(0); break; case 4: r = rec<4>(0); break; case 5: r = rec<5>(0); break; }
    poolsUsed = pool.size(); pool.clear(); blk.clear(); rowdone.clear();
    return r ? 1 : (limit ? 2 : 0);
}

// 64-byte aligned growable buffer of zmm words (std::vector<__m512i> drops the alignment attribute)
struct ZBuf {
    V* p = nullptr; size_t n = 0, cap = 0;
    void assign(size_t m) { if (m > cap) { free(p); p = (V*)aligned_alloc(64, max((size_t)1, m) * 64); cap = m; } n = m; memset((void*)p, 0, m * 64); }
    V& operator[](size_t i) { return p[i]; } const V& operator[](size_t i) const { return p[i]; }
    ~ZBuf() { free(p); }
};
// ============================================================== bitset star search with degree constraints (production)
// Exact replica of Search<MODE, DEG=true> (r02 degree/capacity logic) on bitset domains:
//   child of option o = (bl, i):  X_b = D_b & C[o][b] & ~(newly exhausted capacity masks) & ~(A[o][b] & (HAS_b | D0M_b))
//                                 & (deg(bl) >= 1 ? ~A[o][b] : 1) & (pa0 assigned ? ~A[sol(pa0)][b] : 1)
//   HAS_b = candidates with a partner (adjacent to an assigned label); a surviving candidate adjacent to a has partner a.
//   C/A = compatible / adjacent rows (same vector test as Search), computed lazily per (option, label) and cached.
// Branching (min domain, lowest index), candidate order and all checks equal Search's, so node counts are equal.
struct BitStar {
    static const int MAXS = 12;
    const Orb* O = nullptr; const Env* E = nullptr; const PiCtx* C = nullptr;
    bool sym = false; int P = 0; long nodelimit = 0, nodes = 0; bool limit = false; long symFiltered = 0, rowsComputed = 0;
    int nl = 0, Z = 1; int lab[MAXS], nopt[MAXS], nch[MAXS];
    vector<u8> OE[MAXS], OF[MAXS], OX1[MAXS], OX2[MAXS];
    ZBuf EMv, FMv, D0Mv;                      // [(a*12+S)*Z + z], [a*Z + z]
    u8 K0[MAXS][MAXS], P0[MAXS][MAXS], SH[MAXS][MAXS];
    alignas(64) u8 UtL[24][64];
    const u8* allowed = nullptr; const int* spanT = nullptr; int NCODE = 1;
    vector<int> optBase; vector<V*> blk; vector<u32> rowdone; vector<V*> pool; size_t poolUsed = 0, poolCap = 0; int blkV = 0;
    void pool_clear() { for (V* q : pool) free(q); pool.clear(); poolUsed = poolCap = 0; }
    struct St { u8 asg[MAXS], deg[MAXS]; int8_t capE[16], capF[16]; int8_t kc[12][16]; int sol[MAXS]; int ord[MAXS]; int n[MAXS]; int nun, Sidx; };
    vector<St> S; ZBuf DOM, HAS;             // [(d*nl + a)*Z + z]
    inline int d0of(int e, int f) const { return (O->ea[e] == P || O->eb[e] == P) + (O->fa[f] == P || O->fb[f] == P); }
    inline V* D(int d, int a) { return &DOM[((size_t)d * nl + a) * Z]; }
    inline V* H(int d, int a) { return &HAS[((size_t)d * nl + a) * Z]; }
    inline int code_of(int x1, int x2) const {
        switch (C->mode) { case 1: return x1; case 2: return (x1 >> 3) + 7 * (x1 & 7); case 3: return (x1 >> 3) + 7 * (x1 & 7) + 49 * x2; case 5: return x2; default: return 0; }
    }
    V* get_block(int a, int i) {
        int g = optBase[a] + i;
        if (!blk[g]) {
            if (pool.empty() || poolUsed + blkV > poolCap) { poolCap = (size_t)max(blkV * 256, 1 << 14); pool.push_back((V*)aligned_alloc(64, poolCap * 64)); poolUsed = 0; }
            blk[g] = pool.back() + poolUsed; poolUsed += blkV; rowdone[g] = 0;
            // header: rowE, rowF, xt1, xt2
            const Env& Ev = *E; const int e = OE[a][i], f = OF[a][i], x1 = OX1[a][i], x2 = OX2[a][i]; const int La = lab[a];
            V rowE = _mm512_add_epi8(_mm512_shuffle_epi8(TAB_MUL[4], _mm512_add_epi8(_mm512_load_si512(Ev.Txx[e]), _mm512_load_si512(Ev.Tyx[f]))), _mm512_shuffle_epi8(TAB_MUL[5], _mm512_load_si512(Ev.EPS[La])));
            V rowF = _mm512_add_epi8(_mm512_shuffle_epi8(TAB_MUL[4], _mm512_add_epi8(_mm512_load_si512(Ev.Txy[e]), _mm512_load_si512(Ev.Tyy[f]))), _mm512_shuffle_epi8(TAB_MUL[5], _mm512_load_si512(Ev.PHI[La])));
            V xt1 = _mm512_setzero_si512(), xt2 = _mm512_setzero_si512();
            switch (C->mode) {
                case 1: xt2 = TAB_MUL[(C->dq[0] * x1) % 7]; break;
                case 2: case 3: { int g1 = (C->dq[0] * (x1 >> 3)) % 7, g2 = (C->dq[1] * (x1 & 7)) % 7; xt1 = _mm512_load_si512(XC[g1 * 7 + g2]); if (C->mode == 3) xt2 = TAB_MUL[(C->dq[2] * x2) % 7]; } break;
                case 4: case 5: { int tv = x1 >> 3, aw = x1 & 7; int al = (aw + tv * C->kappa) % 7; xt1 = _mm512_load_si512(XT[al * 7 + tv]); if (C->mode == 5) xt2 = TAB_MUL[(C->dq[0] * x2) % 7]; } break;
            }
            V* B = blk[g]; B[0] = red14(rowE); B[1] = red14(rowF); B[2] = xt1; B[3] = xt2;
        }
        return blk[g];
    }
    template<int MODE> inline void compute_row(int a, int i, int b, V* B) {
        const Orb& Ob = *O;
        const int e = OE[a][i], f = OF[a][i]; const int ea = Ob.ea[e], eb = Ob.eb[e], fa = Ob.fa[f], fb = Ob.fb[f];
        const V rowE = B[0], rowF = B[1], xt1 = B[2], xt2 = B[3];
        const V EIr = _mm512_load_si512(Ob.EI[e]), FIr = _mm512_load_si512(Ob.FI[f]);
        const int K = (K0[a][b] + 5 * (UtL[ea][b] + UtL[eb][b] + UtL[12 + fa][b] + UtL[12 + fb][b])) % 7;
        const V tbl = _mm512_load_si512(TBLK[P0[a][b] * 7 + K]);
        const V vsh = _mm512_set1_epi8(SH[a][b]);
        u64* Cw = (u64*)(B + 4 + (size_t)b * 2 * Z); u64* Aw = Cw + 8 * Z;
        const int n0 = nopt[b]; const u8* E0 = OE[b].data(); const u8* F0 = OF[b].data(); const u8* X10 = OX1[b].data(); const u8* X20 = OX2[b].data();
        int w = 0;
        for (int i0 = 0; i0 < n0; i0 += 64, w++) {
            const __mmask64 valid = (n0 - i0 >= 64) ? ~0ULL : ((1ULL << (n0 - i0)) - 1);
            const V ev = _mm512_loadu_si512(E0 + i0), fv = _mm512_loadu_si512(F0 + i0);
            const V cn = _mm512_add_epi8(vsh, _mm512_add_epi8(_mm512_permutexvar_epi8(ev, EIr), _mm512_permutexvar_epi8(fv, FIr)));
            V val = _mm512_add_epi8(_mm512_permutexvar_epi8(ev, rowE), _mm512_permutexvar_epi8(fv, rowF));
            if (MODE == 1) val = _mm512_add_epi8(val, _mm512_shuffle_epi8(xt2, _mm512_loadu_si512(X10 + i0)));
            if (MODE >= 2) val = _mm512_add_epi8(val, _mm512_permutexvar_epi8(_mm512_loadu_si512(X10 + i0), xt1));
            if (MODE == 3 || MODE == 5) val = _mm512_add_epi8(val, _mm512_shuffle_epi8(xt2, _mm512_loadu_si512(X20 + i0)));
            const V cls = _mm512_permutexvar_epi8(val, tbl);
            const __mmask64 nonm = _mm512_test_epi8_mask(cls, _mm512_set1_epi8(1));
            const __mmask64 adjm = _mm512_test_epi8_mask(cls, _mm512_set1_epi8(2)) & _mm512_cmple_epu8_mask(cn, _mm512_set1_epi8(1));
            Cw[w] = valid & _mm512_cmple_epu8_mask(cn, _mm512_set1_epi8(2)) & (nonm | adjm);
            Aw[w] = valid & adjm;
        }
        for (; w < 8 * Z; w++) { Cw[w] = 0; Aw[w] = 0; }
        rowsComputed++;
    }
    template<int MODE> inline const V* row(int a, int i, int b, V* B) {
        const int g = optBase[a] + i;
        if (!(rowdone[g] >> b & 1)) { compute_row<MODE>(a, i, b, B); rowdone[g] |= 1u << b; }
        return B + 4 + (size_t)b * 2 * Z;
    }
    static inline int popc(const V* x, int Z) { V s = _mm512_popcnt_epi64(x[0]); for (int z = 1; z < Z; z++) s = _mm512_add_epi64(s, _mm512_popcnt_epi64(x[z])); return (int)_mm512_reduce_add_epi64(s); }
    static inline bool anyand(const V* x, const V* y, int Z) { for (int z = 0; z < Z; z++) if (_mm512_test_epi64_mask(x[z], y[z])) return true; return false; }
    template<int MODE> bool rec(int d);
    int run(const vector<int>& labs, const vector<const OptList*>& opts);
};

template<int MODE>
bool BitStar::rec(int d) {
    if (++nodes > nodelimit) { limit = true; return false; }
    St& s = S[d];
    const int nun = s.nun;
    if (nun == 0) { for (int l = 0; l < nl; l++) if (s.deg[l] != 1) return false; return true; }
    int* ord = s.ord;
    { int bi = 0; for (int q = 1; q < nun; q++) { int x = ord[q], y = ord[bi]; if (s.n[x] < s.n[y] || (s.n[x] == s.n[y] && x < y)) bi = q; } int tmp = ord[0]; ord[0] = ord[bi]; ord[bi] = tmp; }
    const int bl = ord[0];
    if (s.n[bl] == 0) return false;
    const Orb& Ob = *O;
    St& t = S[d + 1];
    const int nfo = nun - 1; int ford[MAXS]; memcpy(ford, ord + 1, sizeof(int) * nfo);
    const V* Dbl = D(d, bl); const V* Hbl = H(d, bl);
    alignas(64) u64 dw[32], hw[32]; for (int z = 0; z < Z; z++) { _mm512_store_si512(dw + 8 * z, Dbl[z]); _mm512_store_si512(hw + 8 * z, Hbl[z]); }
    for (int w0 = 0; w0 < 8 * Z; w0++) for (u64 bits = dw[w0]; bits; bits &= bits - 1) {
        const int ii = w0 * 64 + __builtin_ctzll(bits);
        const int x1 = OX1[bl][ii], x2 = OX2[bl][ii];
        int code = 0;
        if (sym) { code = code_of(x1, x2); if (!allowed[s.Sidx * NCODE + code]) { symFiltered++; continue; } }
        const int e = OE[bl][ii], f = OF[bl][ii];
        const int ea = Ob.ea[e], eb = Ob.eb[e], fa = Ob.fa[f], fb = Ob.fb[f];
        V* B = get_block(bl, ii);
        // partner of the chosen option
        int pa0 = -1;
        if (hw[w0] >> (ii & 63) & 1) {
            for (int a = 0; a < nl; a++) if (s.asg[a]) { const u64* Ar = (const u64*)(get_block(a, s.sol[a]) + 4 + (size_t)bl * 2 * Z) + 8 * Z; if (Ar[w0] >> (ii & 63) & 1) { pa0 = a; break; } }
        }
        const int d0 = (ea == P || eb == P) + (fa == P || fb == P);
        const int degbl = d0 + (pa0 >= 0);
        // newly exhausted capacities
        int zE[2], nzE = 0, zF[2], nzF = 0, zK[4][2], nzK = 0;
        if (s.capE[ea] == 1) zE[nzE++] = ea; if (s.capE[eb] == 1) zE[nzE++] = eb;
        if (s.capF[fa] == 1) zF[nzF++] = fa; if (s.capF[fb] == 1) zF[nzF++] = fb;
        { const int es[2] = {ea, eb}, fs[2] = {fa, fb}; for (int p = 0; p < 2; p++) for (int q = 0; q < 2; q++) if (s.kc[es[p]][fs[q]] == 1) { zK[nzK][0] = es[p]; zK[nzK][1] = fs[q]; nzK++; } }
        const V* Apa = nullptr; if (pa0 >= 0) Apa = get_block(pa0, s.sol[pa0]);
        bool ok = true;
        for (int oi = 0; oi < nfo; oi++) {
            const int b = ford[oi];
            const V* R = row<MODE>(bl, ii, b, B); const V* Ar = R + Z;
            const V* Db = D(d, b); const V* Hb = H(d, b); const V* D0b = &D0Mv[(size_t)b * Z];
            V* NDb = D(d + 1, b); V* NHb = H(d + 1, b);
            V acc = _mm512_setzero_si512();
            for (int z = 0; z < Z; z++) {
                V x = _mm512_and_si512(Db[z], R[z]);
                for (int q = 0; q < nzE; q++) x = _mm512_andnot_si512(EMv[((size_t)b * 12 + zE[q]) * Z + z], x);
                for (int q = 0; q < nzF; q++) x = _mm512_andnot_si512(FMv[((size_t)b * 12 + zF[q]) * Z + z], x);
                for (int q = 0; q < nzK; q++) x = _mm512_andnot_si512(_mm512_and_si512(EMv[((size_t)b * 12 + zK[q][0]) * Z + z], FMv[((size_t)b * 12 + zK[q][1]) * Z + z]), x);
                const V a = Ar[z];
                x = _mm512_andnot_si512(_mm512_and_si512(a, _mm512_or_si512(Hb[z], D0b[z])), x);
                if (degbl >= 1) x = _mm512_andnot_si512(a, x);
                if (Apa) x = _mm512_andnot_si512(Apa[4 + (size_t)b * 2 * Z + Z + z], x);
                NDb[z] = x; NHb[z] = _mm512_and_si512(_mm512_or_si512(Hb[z], a), x);
                acc = _mm512_add_epi64(acc, _mm512_popcnt_epi64(x));
            }
            const int c = (int)_mm512_reduce_add_epi64(acc);
            t.n[b] = c;
            if (c == 0) { ok = false; if (oi > 0) { for (int q = oi; q > 0; q--) ford[q] = ford[q - 1]; ford[0] = b; } break; }
        }
        if (!ok) continue;
        // child scalar state
        memcpy(t.asg, s.asg, nl); memcpy(t.deg, s.deg, nl); memcpy(t.capE, s.capE, 16); memcpy(t.capF, s.capF, 16); memcpy(t.kc, s.kc, sizeof t.kc); memcpy(t.sol, s.sol, sizeof(int) * nl);
        t.asg[bl] = 1; t.sol[bl] = ii; t.deg[bl] = degbl; if (pa0 >= 0) t.deg[pa0]++;
        t.capE[ea]--; t.capE[eb]--; t.capF[fa]--; t.capF[fb]--; t.kc[ea][fa]--; t.kc[ea][fb]--; t.kc[eb][fa]--; t.kc[eb][fb]--;
        // capacity coverage (r02: every point with remaining capacity is used by some candidate)
        bool dead = false;
        for (int Sp = 0; Sp < 12 && !dead; Sp++) {
            if (t.capE[Sp] > 0) { bool cov = false; for (int q = 0; q < nfo && !cov; q++) { int b = ford[q]; cov = anyand(D(d + 1, b), &EMv[((size_t)b * 12 + Sp) * Z], Z); } if (!cov) dead = true; }
            if (!dead && t.capF[Sp] > 0) { bool cov = false; for (int q = 0; q < nfo && !cov; q++) { int b = ford[q]; cov = anyand(D(d + 1, b), &FMv[((size_t)b * 12 + Sp) * Z], Z); } if (!cov) dead = true; }
        }
        if (dead) continue;
        { int z0 = 0, un = nfo; bool okd = true;
          for (int a = 0; a < nl && okd; a++) if (t.asg[a] && t.deg[a] == 0) {
              z0++;
              const V* Ab = get_block(a, t.sol[a]); bool has = false;
              for (int q = 0; q < nfo && !has; q++) { int b = ford[q]; has = anyand(D(d + 1, b), Ab + 4 + (size_t)b * 2 * Z + Z, Z); }
              if (!has) okd = false;
          }
          if (z0 > un) okd = false;
          if (un == 0) for (int a = 0; a < nl; a++) if (t.deg[a] != 1) okd = false;
          if (!okd) continue; }
        t.nun = nfo; memcpy(t.ord, ford, sizeof(int) * nfo);
        t.Sidx = sym ? spanT[s.Sidx * NCODE + code] : 0;
        if (rec<MODE>(d + 1)) return true;
        if (limit) return false;
    }
    return false;
}

int BitStar::run(const vector<int>& labs, const vector<const OptList*>& opts) {
    nl = labs.size();
    if (nl > MAXS) return 2;
    int maxn = 1;
    for (int a = 0; a < nl; a++) {
        lab[a] = labs[a];
        const OptList& L = *opts[a];
        OE[a].clear(); OF[a].clear(); OX1[a].clear(); OX2[a].clear();
        for (int i = 0; i < L.n; i++) {
            if (d0of(L.E[i], L.F[i]) == 2) continue;   // adjacent to both (x;P) and (x';P): degree 2
            OE[a].push_back(L.E[i]); OF[a].push_back(L.F[i]); OX1[a].push_back(L.X1[i]); OX2[a].push_back(L.X2[i]);
        }
        nopt[a] = OE[a].size(); maxn = max(maxn, nopt[a]);
        int padn = (nopt[a] + 63) / 64 * 64 + 64;
        OE[a].resize(padn, 0); OF[a].resize(padn, 0); OX1[a].resize(padn, 0); OX2[a].resize(padn, 0);
        if (nopt[a] == 0) { nodes = 0; return 0; }
    }
    Z = ((maxn + 63) / 64 + 7) / 8; if (Z > 4) return 2;
    for (int a = 0; a < nl; a++) for (int b = 0; b < nl; b++) {
        int la = lab[a], lb = lab[b]; int cc = 0; for (int w = 0; w < 24; w++) cc += CL[la][w] * E->U[lb][w];
        K0[a][b] = cc % 7; P0[a][b] = P0L[la][lb]; SH[a][b] = SHL[la][lb];
    }
    memset(UtL, 0, sizeof UtL);
    for (int a = 0; a < nl; a++) for (int w = 0; w < 24; w++) UtL[w][a] = E->U[lab[a]][w];
    // unary masks
    EMv.assign((size_t)nl * 12 * Z); FMv.assign((size_t)nl * 12 * Z); D0Mv.assign((size_t)nl * Z);
    for (int a = 0; a < nl; a++) for (int i = 0; i < nopt[a]; i++) {
        int e = OE[a][i], f = OF[a][i]; u64 bit = 1ULL << (i & 63); int w = i >> 6;
        ((u64*)&EMv[((size_t)a * 12 + O->ea[e]) * Z])[w] |= bit; ((u64*)&EMv[((size_t)a * 12 + O->eb[e]) * Z])[w] |= bit;
        ((u64*)&FMv[((size_t)a * 12 + O->fa[f]) * Z])[w] |= bit; ((u64*)&FMv[((size_t)a * 12 + O->fb[f]) * Z])[w] |= bit;
        if (d0of(e, f)) ((u64*)&D0Mv[(size_t)a * Z])[w] |= bit;
    }
    blkV = 4 + nl * 2 * Z;
    optBase.assign(nl + 1, 0); for (int a = 0; a < nl; a++) optBase[a + 1] = optBase[a] + nopt[a];
    blk.assign(optBase[nl], nullptr); rowdone.assign(optBase[nl], 0); pool_clear();
    if ((int)S.size() < nl + 2) S.resize(nl + 2);
    DOM.assign((size_t)(nl + 2) * nl * Z); HAS.assign((size_t)(nl + 2) * nl * Z);
    St& s0 = S[0];
    for (int a = 0; a < nl; a++) {
        V* D0 = D(0, a); for (int i = 0; i < nopt[a]; i++) ((u64*)D0)[i >> 6] |= 1ULL << (i & 63);
        s0.n[a] = nopt[a]; s0.asg[a] = 0; s0.deg[a] = 0; s0.ord[a] = a; s0.sol[a] = -1;
    }
    s0.nun = nl; s0.Sidx = 0;
    long sE = 0, sF = 0;
    for (int Sp = 0; Sp < 16; Sp++) { s0.capE[Sp] = 0; s0.capF[Sp] = 0; }
    for (int Sp = 0; Sp < 12; Sp++) { s0.capE[Sp] = E->Nx[P][Sp]; s0.capF[Sp] = E->Ny[P][Sp]; sE += s0.capE[Sp]; sF += s0.capF[Sp]; }
    for (int Sp = 0; Sp < 12; Sp++) for (int T = 0; T < 16; T++) s0.kc[Sp][T] = T < 12 ? E->Kt[Sp][T] : 0;
    nodes = 0; limit = false; symFiltered = 0; rowsComputed = 0;
    if (nl == 10 && (sE != 20 || sF != 20)) return 0;
    if (sym && C->nC >= 1) { int v = (C->dq[C->nC - 1] == 3) ? 1 : 0; allowed = SYM[C->nC].allowed[v].data(); spanT = SYM[C->nC].span.data(); NCODE = SYM[C->nC].NC; }
    else sym = false;
    bool r = false;
    switch (C->mode) { case 0: r = rec<0>(0); break; case 1: r = rec<1>(0); break; case 2: r = rec<2>(0); break;
                       case 3: r = rec<3>(0); break; case 4: r = rec<4>(0); break; case 5: r = rec<5>(0); break; }
    pool_clear();
    return r ? 1 : (limit ? 2 : 0);
}

// ============================================================== fused star search with degree constraints (production)
// Exact replica of Search<MODE, DEG=true>: same domains, branching (min size, lowest local index), candidate order,
// r02 degree/capacity/partner rules and post-checks, hence the same node counts (checked with RF_CHECKFUSED).
// All unassigned labels' candidates of a node live in one array (segments, one per label), each candidate =
// E, F, X1, X2, LP = (local label << 4) | partner (15 = none). A child is one pass over full 64-lane chunks:
//   sum = RE[e'] + RF[f'] + extra(x') + 32 shl(label)  with RE = rowE + 32 [e' meets e] (3 for e' = e), RF alike:
//   low 5 bits = product part (mod 7 by a table), high bits = shared neighbours (cnt <= 2 <=> sum < 96, <= 1 <=> < 64);
//   targets (1-p0-K) and (-1-p0-K) per label by vpermb on the label nibble; capacity / K(S,T) / d0 state as two
//   byte tables per side (TE1/TE2 by e', TF1/TF2 by f'); partner degree by vpermb on the partner nibble.
struct FusedStar {
    static const int MAXS = 12;
    const Orb* O = nullptr; const Env* E = nullptr; const PiCtx* C = nullptr;
    bool sym = false; int P = 0; long nodelimit = 0, nodes = 0; bool limit = false; long symFiltered = 0;
    int nl = 0; int lab[MAXS];
    alignas(64) u8 UtL[24][64]; alignas(64) u8 K0v[MAXS][64]; alignas(64) u8 VNONv[MAXS][64]; alignas(64) u8 SH32v[MAXS][64];
    alignas(64) u8 EAv[64], EBv[64], FAv[64], FBv[64], D0E20[64], D0F20[64], FBlo[64], FBhi16[64], MOD7T[64];
    alignas(16) u8 EIND[64][16], FIND[64][16];      // indicator of the two points of e / f (for capacity updates)
    u16 EBITS[64], FBITS[64], PABITS[16];
    const u8* allowed = nullptr; const int* spanT = nullptr; int NCODE = 1;
    struct alignas(16) St { u8 asg[16], deg[16]; int8_t capE[16], capF[16]; u8 tzl[16], tzh[16]; int8_t kc[12][16]; int nun, Sidx, ntot; int ordA[MAXS]; int segS[MAXS], segN[MAXS]; };
    vector<St> S; size_t arena = 0; vector<u8> bE, bF, bX1, bX2, bLP;
    inline u8* AE(int d) { return bE.data() + (size_t)d * arena; } inline u8* AF(int d) { return bF.data() + (size_t)d * arena; }
    inline u8* AX1(int d) { return bX1.data() + (size_t)d * arena; } inline u8* AX2(int d) { return bX2.data() + (size_t)d * arena; }
    inline u8* ALP(int d) { return bLP.data() + (size_t)d * arena; }
    inline int code_of(int x1, int x2) const {
        switch (C->mode) { case 1: return x1; case 2: return (x1 >> 3) + 7 * (x1 & 7); case 3: return (x1 >> 3) + 7 * (x1 & 7) + 49 * x2; case 5: return x2; default: return 0; }
    }
    template<int MODE> bool rec(int d);
    int run(const vector<int>& labs, const vector<const OptList*>& opts);
};

template<int MODE>
bool FusedStar::rec(int d) {
    if (++nodes > nodelimit) { limit = true; return false; }
    St& s = S[d];
    const int nun = s.nun;
    if (nun == 0) { for (int l = 0; l < nl; l++) if (s.deg[l] != 1) return false; return true; }
    // branching label: min segment size, ties -> lowest local index
    int bl = -1, bn = 1 << 30;
    for (int q = 0; q < nun; q++) { int l = s.ordA[q]; if (s.segN[l] < bn || (s.segN[l] == bn && l < bl)) { bn = s.segN[l]; bl = l; } }
    if (bn == 0) return false;
    const Orb& Ob = *O; const Env& Ev = *E;
    St& t = S[d + 1];
    const u8* iE = AE(d); const u8* iF = AF(d); const u8* iX1 = AX1(d); const u8* iX2 = AX2(d); const u8* iLP = ALP(d);
    u8* oE = AE(d + 1); u8* oF = AF(d + 1); u8* oX1 = AX1(d + 1); u8* oX2 = AX2(d + 1); u8* oLP = ALP(d + 1);
    const int ntot = s.ntot, bS = s.segS[bl], bN = s.segN[bl];
    // child label order (array order without bl) and the input ranges
    int cord[MAXS], nco = 0; for (int q = 0; q < nun; q++) if (s.ordA[q] != bl) cord[nco++] = s.ordA[q];
    const V v4tab = TAB_MUL[4], v5tab = TAB_MUL[5];
    const int Lb = lab[bl];
    const V e5 = _mm512_shuffle_epi8(v5tab, _mm512_load_si512(Ev.EPS[Lb])), p5 = _mm512_shuffle_epi8(v5tab, _mm512_load_si512(Ev.PHI[Lb]));
    const V sh32 = _mm512_load_si512(SH32v[bl]), vnon = _mm512_load_si512(VNONv[bl]), k0v = _mm512_load_si512(K0v[bl]);
    const V mod7 = _mm512_load_si512(MOD7T), d0e20 = _mm512_load_si512(D0E20), d0f20 = _mm512_load_si512(D0F20);
    const V eav = _mm512_load_si512(EAv), ebv = _mm512_load_si512(EBv), fav = _mm512_load_si512(FAv), fbv = _mm512_load_si512(FBv);
    const V fblo = _mm512_load_si512(FBlo), fbhi = _mm512_load_si512(FBhi16);
    const __m128i capE0 = _mm_loadu_si128((const __m128i*)s.capE), capF0 = _mm_loadu_si128((const __m128i*)s.capF);
    for (int ii = bS; ii < bS + bN; ii++) {
        const int e = iE[ii], f = iF[ii], x1 = iX1[ii], x2 = iX2[ii], pa0 = iLP[ii] & 15;
        int code = 0;
        if (sym) { code = code_of(x1, x2); if (!allowed[s.Sidx * NCODE + code]) { symFiltered++; continue; } }
        const int ea = Ob.ea[e], eb = Ob.eb[e], fa = Ob.fa[f], fb = Ob.fb[f];
#ifdef STATS
        FS_att++;
#endif
        // product rows with the shared-neighbour count in the high bits
        V rowE = red14(_mm512_add_epi8(_mm512_shuffle_epi8(v4tab, _mm512_add_epi8(_mm512_load_si512(Ev.Txx[e]), _mm512_load_si512(Ev.Tyx[f]))), e5));
        V rowF = red14(_mm512_add_epi8(_mm512_shuffle_epi8(v4tab, _mm512_add_epi8(_mm512_load_si512(Ev.Txy[e]), _mm512_load_si512(Ev.Tyy[f]))), p5));
        const V RE = _mm512_add_epi8(rowE, _mm512_load_si512(Ob.EI32[e])), RF = _mm512_add_epi8(rowF, _mm512_load_si512(Ob.FI32[f]));
        V xt1 = _mm512_setzero_si512(), xt2 = _mm512_setzero_si512();
        if (MODE == 1) xt2 = TAB_MUL[(C->dq[0] * x1) % 7];
        if (MODE == 2 || MODE == 3) { int g1 = (C->dq[0] * (x1 >> 3)) % 7, g2 = (C->dq[1] * (x1 & 7)) % 7; xt1 = _mm512_load_si512(XC[g1 * 7 + g2]); }
        if (MODE == 3) xt2 = TAB_MUL[(C->dq[2] * x2) % 7];
        if (MODE == 4 || MODE == 5) { int tv = x1 >> 3, aw = x1 & 7; int al = (aw + tv * C->kappa) % 7; xt1 = _mm512_load_si512(XT[al * 7 + tv]); }
        if (MODE == 5) xt2 = TAB_MUL[(C->dq[0] * x2) % 7];
        // per-label targets: tN = 1 - p0 - K, tA = tN - 2  (K = K0 + 5 (U[ea] + U[eb] + U[fa'] + U[fb']))
        const V su = red21(_mm512_add_epi8(_mm512_add_epi8(_mm512_load_si512(UtL[ea]), _mm512_load_si512(UtL[eb])), _mm512_add_epi8(_mm512_load_si512(UtL[12 + fa]), _mm512_load_si512(UtL[12 + fb]))));
        const V kv = red14(_mm512_add_epi8(k0v, _mm512_shuffle_epi8(v5tab, su)));
        const V tN = red14(_mm512_sub_epi8(_mm512_add_epi8(vnon, _mm512_set1_epi8(7)), kv));
        const V tA = red14(_mm512_add_epi8(tN, _mm512_set1_epi8(5)));
        // degree / capacity state of the child
        const int d0 = (ea == P || eb == P) + (fa == P || fb == P);
        const int degbl = d0 + (pa0 != 15);
        alignas(16) u8 dg16[16]; _mm_store_si128((__m128i*)dg16, _mm_load_si128((const __m128i*)s.deg)); dg16[bl] = degbl; if (pa0 != 15) dg16[pa0]++;
        // partner degree table (entry 15 = no partner -> 0); deg[l] = 0 for l >= nl
        const V vdeg = _mm512_broadcast_i32x4(_mm_andnot_si128(_mm_cmpeq_epi8(_mm_load_si128((const __m128i*)dg16), _mm_setzero_si128()), _mm_setr_epi8(1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,0)));
        const __m128i cE = _mm_sub_epi8(capE0, _mm_load_si128((const __m128i*)EIND[e])), cF = _mm_sub_epi8(capF0, _mm_load_si128((const __m128i*)FIND[f]));
        const V okEs = _mm512_broadcast_i32x4(_mm_and_si128(_mm_cmpgt_epi8(cE, _mm_setzero_si128()), _mm_set1_epi8(0x10)));
        const V okFs = _mm512_broadcast_i32x4(_mm_and_si128(_mm_cmpgt_epi8(cF, _mm_setzero_si128()), _mm_set1_epi8(0x10)));
        alignas(16) u8 tzl[16], tzh[16];
        _mm_store_si128((__m128i*)tzl, _mm_load_si128((const __m128i*)s.tzl)); _mm_store_si128((__m128i*)tzh, _mm_load_si128((const __m128i*)s.tzh));
        { const int es[2] = {ea, eb}, fs[2] = {fa, fb};
          for (int p2 = 0; p2 < 2; p2++) for (int q2 = 0; q2 < 2; q2++) if (s.kc[es[p2]][fs[q2]] <= 1) { int T = fs[q2]; if (T < 8) tzl[es[p2]] |= 1 << T; else tzh[es[p2]] |= 1 << (T - 8); } }
        const V vtzl = _mm512_broadcast_i32x4(_mm_load_si128((const __m128i*)tzl)), vtzh = _mm512_broadcast_i32x4(_mm_load_si128((const __m128i*)tzh));
        const V TE1 = _mm512_or_si512(_mm512_shuffle_epi8(vtzl, eav), _mm512_shuffle_epi8(vtzl, ebv));
        const V TE2 = _mm512_or_si512(_mm512_or_si512(_mm512_shuffle_epi8(vtzh, eav), _mm512_shuffle_epi8(vtzh, ebv)),
                                      _mm512_or_si512(_mm512_and_si512(_mm512_shuffle_epi8(okEs, eav), _mm512_shuffle_epi8(okEs, ebv)), d0e20));
        const V TF2 = _mm512_or_si512(fbhi, _mm512_or_si512(_mm512_and_si512(_mm512_shuffle_epi8(okFs, fav), _mm512_shuffle_epi8(okFs, fbv)), d0f20));
        const V vbl = _mm512_set1_epi8((char)bl);
        // one pass over all candidates of the other labels
        int cnt[MAXS] = {0};
        int n2 = 0; int ci = 0;
        for (int i0 = 0; i0 < ntot; i0 += 64) {
            __mmask64 valid = (ntot - i0 >= 64) ? ~0ULL : ((1ULL << (ntot - i0)) - 1);
            { int lo = bS - i0, hi = bS + bN - i0;           // exclude the segment of bl
              if (hi > 0 && lo < 64) { int a = max(lo, 0), b2 = min(hi, 64); u64 r = (b2 - a >= 64) ? ~0ULL : (((1ULL << (b2 - a)) - 1) << a); valid &= ~r; } }
            if (!valid) continue;
#ifdef STATS
            FS_chunk++; FS_lanes += __builtin_popcountll(valid);
#endif
            const V ev = _mm512_maskz_loadu_epi8(valid, iE + i0), fv = _mm512_maskz_loadu_epi8(valid, iF + i0);
            const V lp = _mm512_maskz_loadu_epi8(valid, iLP + i0);
            const V lb = _mm512_and_si512(_mm512_srli_epi16(lp, 4), _mm512_set1_epi8(15));
            V sum = _mm512_add_epi8(_mm512_add_epi8(_mm512_permutexvar_epi8(ev, RE), _mm512_permutexvar_epi8(fv, RF)), _mm512_permutexvar_epi8(lb, sh32));
            V x1v = _mm512_setzero_si512(), x2v = _mm512_setzero_si512();
            if (MODE >= 1) x1v = _mm512_maskz_loadu_epi8(valid, iX1 + i0);
            if (MODE == 3 || MODE == 5) x2v = _mm512_maskz_loadu_epi8(valid, iX2 + i0);
            if (MODE == 1) sum = _mm512_add_epi8(sum, _mm512_shuffle_epi8(xt2, x1v));
            if (MODE >= 2) sum = _mm512_add_epi8(sum, _mm512_permutexvar_epi8(x1v, xt1));
            if (MODE == 3 || MODE == 5) sum = _mm512_add_epi8(sum, _mm512_shuffle_epi8(xt2, x2v));
            const V v7 = _mm512_permutexvar_epi8(_mm512_and_si512(sum, _mm512_set1_epi8(31)), mod7);
            const __mmask64 c2 = _mm512_cmplt_epu8_mask(sum, _mm512_set1_epi8(96)), c1 = _mm512_cmplt_epu8_mask(sum, _mm512_set1_epi8(64));
            const __mmask64 nonm = _mm512_cmpeq_epi8_mask(v7, _mm512_permutexvar_epi8(lb, tN));
            const __mmask64 adjm = _mm512_cmpeq_epi8_mask(v7, _mm512_permutexvar_epi8(lb, tA)) & c1;
            __mmask64 m = valid & c2 & (nonm | adjm);
            // capacities, K(S,T), partner degree (r02)
            const V te2 = _mm512_permutexvar_epi8(ev, TE2), tf2 = _mm512_permutexvar_epi8(fv, TF2);
            const V x = _mm512_and_si512(te2, tf2);
            const V bad = _mm512_or_si512(_mm512_and_si512(_mm512_xor_si512(x, _mm512_set1_epi8(0x10)), _mm512_set1_epi8(0x1F)),
                                          _mm512_and_si512(_mm512_permutexvar_epi8(ev, TE1), _mm512_permutexvar_epi8(fv, fblo)));
            m &= ~_mm512_test_epi8_mask(bad, bad);
            const V pav = _mm512_and_si512(lp, _mm512_set1_epi8(15));
            const __mmask64 hadp = _mm512_cmpneq_epi8_mask(pav, _mm512_set1_epi8(15));
            m &= ~(adjm & hadp);
            const V pa2 = _mm512_mask_blend_epi8(adjm, pav, vbl);
            const __mmask64 has = _mm512_cmpneq_epi8_mask(pa2, _mm512_set1_epi8(15));
            m &= ~(has & _mm512_test_epi8_mask(_mm512_or_si512(te2, tf2), _mm512_set1_epi8(0x20)));
            const V dgl = _mm512_permutexvar_epi8(pa2, vdeg);
            m &= ~(has & _mm512_test_epi8_mask(dgl, dgl));
            const V lp2 = _mm512_or_si512(_mm512_andnot_si512(_mm512_set1_epi8(15), lp), pa2);
            _mm512_storeu_si512(oE + n2, _mm512_maskz_compress_epi8(m, ev));
            _mm512_storeu_si512(oF + n2, _mm512_maskz_compress_epi8(m, fv));
            if (MODE >= 1) _mm512_storeu_si512(oX1 + n2, _mm512_maskz_compress_epi8(m, x1v));
            if (MODE == 3 || MODE == 5) _mm512_storeu_si512(oX2 + n2, _mm512_maskz_compress_epi8(m, x2v));
            _mm512_storeu_si512(oLP + n2, _mm512_maskz_compress_epi8(m, lp2));
            n2 += __builtin_popcountll(m);
            // per-label counts: labels whose segment meets [i0, i0+64)
            while (ci < nco && s.segS[cord[ci]] + s.segN[cord[ci]] <= i0) ci++;
            for (int q = ci; q < nco; q++) { int l = cord[q]; int lo = s.segS[l] - i0, hi = s.segS[l] + s.segN[l] - i0; if (lo >= 64) break;
                int a = max(lo, 0), b2 = min(hi, 64); u64 r = (b2 - a >= 64) ? ~0ULL : (((1ULL << (b2 - a)) - 1) << a); cnt[l] += __builtin_popcountll(m & r); }
        }
        bool ok = true; for (int q = 0; q < nco; q++) if (cnt[cord[q]] == 0) { ok = false; break; }
        if (!ok) continue;
        // child state and r02 post-checks
        memcpy(t.asg, s.asg, 16); memcpy(t.deg, dg16, 16); t.asg[bl] = 1;
        _mm_storeu_si128((__m128i*)t.capE, cE); _mm_storeu_si128((__m128i*)t.capF, cF);
        memcpy(t.kc, s.kc, sizeof t.kc); t.kc[ea][fa]--; t.kc[ea][fb]--; t.kc[eb][fa]--; t.kc[eb][fb]--;
        memcpy(t.tzl, tzl, 16); memcpy(t.tzh, tzh, 16);
        int mE = 0, mF = 0, orAdj = 0;
        for (int k = 0; k < n2; k++) { mE |= EBITS[oE[k]]; mF |= FBITS[oF[k]]; orAdj |= PABITS[oLP[k] & 15]; }
        bool dead = false;
        for (int Sp = 0; Sp < 12; Sp++) { if (t.capE[Sp] > 0 && !(mE >> Sp & 1)) dead = true; if (t.capF[Sp] > 0 && !(mF >> Sp & 1)) dead = true; }
        if (dead) continue;
        { int z0 = 0, un = nco; bool okd = true;
          for (int l = 0; l < nl; l++) if (t.asg[l] && t.deg[l] == 0) { z0++; if (!(orAdj >> l & 1)) okd = false; }
          if (z0 > un) okd = false;
          if (un == 0) for (int l = 0; l < nl; l++) if (t.deg[l] != 1) okd = false;
          if (!okd) continue; }
        t.nun = nco; t.ntot = n2; int off = 0;
        for (int q = 0; q < nco; q++) { int l = cord[q]; t.ordA[q] = l; t.segS[l] = off; t.segN[l] = cnt[l]; off += cnt[l]; }
        t.Sidx = sym ? spanT[s.Sidx * NCODE + code] : 0;
        if (rec<MODE>(d + 1)) return true;
        if (limit) return false;
    }
    return false;
}

int FusedStar::run(const vector<int>& labs, const vector<const OptList*>& opts) {
    nl = labs.size(); if (nl > MAXS) return 2;
    size_t tot = 0;
    for (int a = 0; a < nl; a++) { lab[a] = labs[a]; tot += opts[a]->n; }
    arena = tot + 256;
    size_t need = arena * (nl + 2);
    if (bE.size() < need) { bE.resize(need); bF.resize(need); bX1.resize(need); bX2.resize(need); bLP.resize(need); }
    if ((int)S.size() < nl + 2) S.resize(nl + 2);
    memset(UtL, 0, sizeof UtL); memset(K0v, 0, sizeof K0v); memset(VNONv, 0, sizeof VNONv); memset(SH32v, 0, sizeof SH32v);
    for (int a = 0; a < nl; a++) {
        for (int w = 0; w < 24; w++) UtL[w][a] = E->U[lab[a]][w];
        for (int b = 0; b < nl; b++) { int cc = 0; for (int w = 0; w < 24; w++) cc += CL[lab[a]][w] * E->U[lab[b]][w];
            K0v[a][b] = cc % 7; VNONv[a][b] = md(1 - P0L[lab[a]][lab[b]]); SH32v[a][b] = 32 * SHL[lab[a]][lab[b]]; }
    }
    memset(EAv, 0, 64); memset(EBv, 0, 64); memset(FAv, 0, 64); memset(FBv, 0, 64); memset(D0E20, 0, 64); memset(D0F20, 0, 64);
    memset(FBlo, 0, 64); memset(FBhi16, 0, 64); memset(EIND, 0, sizeof EIND); memset(FIND, 0, sizeof FIND);
    memset(EBITS, 0, sizeof EBITS); memset(FBITS, 0, sizeof FBITS);
    for (int x = 0; x < 64; x++) MOD7T[x] = x % 7;
    for (int e = 0; e < O->ne; e++) { EAv[e] = O->ea[e]; EBv[e] = O->eb[e]; D0E20[e] = (O->ea[e] == P || O->eb[e] == P) ? 0x20 : 0; EIND[e][O->ea[e]] = 1; EIND[e][O->eb[e]] = 1; EBITS[e] = (1 << O->ea[e]) | (1 << O->eb[e]); }
    for (int f = 0; f < O->nf; f++) { FAv[f] = O->fa[f]; FBv[f] = O->fb[f]; D0F20[f] = (O->fa[f] == P || O->fb[f] == P) ? 0x20 : 0; FIND[f][O->fa[f]] = 1; FIND[f][O->fb[f]] = 1;
        FBITS[f] = (1 << O->fa[f]) | (1 << O->fb[f]); FBlo[f] = FBITS[f] & 255; FBhi16[f] = FBITS[f] >> 8; }
    for (int q = 0; q < 16; q++) PABITS[q] = (q < 15) ? (1 << q) : 0;
    St& s0 = S[0];
    size_t pos = 0;
    nodes = 0; limit = false; symFiltered = 0;
    for (int a = 0; a < nl; a++) {
        const OptList& Lo = *opts[a]; int n = 0;
        for (int i = 0; i < Lo.n; i++) {
            int e = Lo.E[i], f = Lo.F[i];
            if ((O->ea[e] == P || O->eb[e] == P) && (O->fa[f] == P || O->fb[f] == P)) continue;
            AE(0)[pos + n] = e; AF(0)[pos + n] = f; AX1(0)[pos + n] = Lo.X1[i]; AX2(0)[pos + n] = Lo.X2[i]; ALP(0)[pos + n] = (a << 4) | 15; n++;
        }
        s0.ordA[a] = a; s0.segS[a] = pos; s0.segN[a] = n; pos += n;
        if (n == 0) return 0;
    }
    s0.ntot = pos; s0.nun = nl; s0.Sidx = 0;
    memset(s0.asg, 0, 16); memset(s0.deg, 0, 16);
    long sE = 0, sF = 0;
    for (int Sp = 0; Sp < 16; Sp++) { s0.capE[Sp] = 0; s0.capF[Sp] = 0; s0.tzl[Sp] = 0; s0.tzh[Sp] = 0; }
    for (int Sp = 0; Sp < 12; Sp++) { s0.capE[Sp] = E->Nx[P][Sp]; s0.capF[Sp] = E->Ny[P][Sp]; sE += s0.capE[Sp]; sF += s0.capF[Sp]; }
    for (int Sp = 0; Sp < 12; Sp++) for (int T = 0; T < 16; T++) { s0.kc[Sp][T] = T < 12 ? E->Kt[Sp][T] : 0;
        if (T < 12 && E->Kt[Sp][T] <= 0) { if (T < 8) s0.tzl[Sp] |= 1 << T; else s0.tzh[Sp] |= 1 << (T - 8); } }
    if (nl == 10 && (sE != 20 || sF != 20)) return 0;
    if (sym && C->nC >= 1) { int v = (C->dq[C->nC - 1] == 3) ? 1 : 0; allowed = SYM[C->nC].allowed[v].data(); spanT = SYM[C->nC].span.data(); NCODE = SYM[C->nC].NC; }
    else sym = false;
    bool r = false;
    switch (C->mode) { case 0: r = rec<0>(0); break; case 1: r = rec<1>(0); break; case 2: r = rec<2>(0); break;
                       case 3: r = rec<3>(0); break; case 4: r = rec<4>(0); break; case 5: r = rec<5>(0); break; }
    return r ? 1 : (limit ? 2 : 0);
}

// ============================================================== FStar: fast22b-style star search (production)
// Port of r18 fast22b's techniques to ranks 22..19 (product test with the t/a/c byte lookups):
//   candidate = E, F, X1, X2, KP = label | state<<4 (state: partner label 0..9, 14 = no partner and adjacent to (x;P)
//   or (x';P), 15 = free). Inside a star every two labels share P (shl = 1), so with
//     RE[e'] = pE + 0x20 [e' meets e] + 0x40 [e' = e or e' has an exhausted point],  RF likewise,
//     sum = RE[e'] + RF[f'] + extra(x'),  v7 = (sum & 31) mod 7,
//   non-adjacent <=> ((sum & 0xC0) | v7) == kn(label),  adjacent <=> ((sum & 0xE0) | (v7+2 mod 7)) == kn(label),
//   kn = 1 - p0 - K by vpermb on KP (16-byte table replicated per lane). Partner rules: adjacency only for free
//   candidates (state 15) and only if the chosen option is free; a chosen option with partner p removes p's other
//   partner candidates. K(S,T) capacities are dropped: inside a star they are implied by the shared-neighbour
//   bound (r18). r02's coverage / partner / count checks at depth >= dchk (0 = all depths: same tree as Search).
//   relax: depth-2 relaxed probes (all rules except the probe's own capacity exhaustion), exact search below.
struct FStar {
    static const int MAXS = 12, MAXCH = 160;
    const Orb* O = nullptr; const Env* E = nullptr; const PiCtx* C = nullptr;
    bool sym = false; int P = 0; long nodelimit = 0, nodes = 0; bool limit = false; long symFiltered = 0;
    int dchk = 0; bool relax = false, selftest = false; long nprobe = 0, nprobekill = 0, nselfbad = 0;
    int nl = 0; int lab[MAXS];
    alignas(64) u8 UtL[24][64]; alignas(16) u8 K0s[MAXS][16], VNs[MAXS][16];
    alignas(64) u8 EI2[64][64], FI2[64][64];       // 0x20 [meets], 0x40 [equal]
    u64 ERM[12], FCM[12];                           // e' / f' containing a point
    u16 EBITS[64], FBITS[64];
    const u8* allowed = nullptr; const int* spanT = nullptr; int NCODE = 1;
    struct alignas(64) St {
        int nun, ntot, nch, Sidx, nslot; int ordA[MAXS]; int segS[MAXS], segN[MAXS]; int slotlab[MAXS];
        u16 asg, open; int8_t capE[16], capF[16];
        u64 VALID[MAXCH], S15[MAXCH], SEG[MAXCH][16];
    };
    vector<St> S; size_t arena = 0; vector<u8> bE, bF, bX1, bX2, bKP;
    inline u8* AE(int d) { return bE.data() + (size_t)d * arena; } inline u8* AF(int d) { return bF.data() + (size_t)d * arena; }
    inline u8* AX1(int d) { return bX1.data() + (size_t)d * arena; } inline u8* AX2(int d) { return bX2.data() + (size_t)d * arena; }
    inline u8* AKP(int d) { return bKP.data() + (size_t)d * arena; }
    inline int code_of(int x1, int x2) const {
        switch (C->mode) { case 1: return x1; case 2: return (x1 >> 3) + 7 * (x1 & 7); case 3: return (x1 >> 3) + 7 * (x1 & 7) + 49 * x2; case 5: return x2; default: return 0; }
    }
    static inline u64 rmask(int lo, int hi) { return _bzhi_u64(~0ULL, hi) & ~_bzhi_u64(~0ULL, lo); }
    // table cache per (label, e, f): index = ROWB[l][e] + popcount(ROWM[l][e] below f)
    u16 ROWB[MAXS][64]; u64 ROWM[MAXS][64]; ZBuf TCR, TCF; vector<u8> TCK;   // RE, RF (no dead bits), kn (16 B)
    inline int ridx(int l, int e, int f) const { return ROWB[l][e] + __builtin_popcountll(ROWM[l][e] & _bzhi_u64(~0ULL, f)); }
    // tables of option (e, f, x1, x2) of local label bl; dead rows RM / cols CM
    template<int MODE> inline void tables(int bl, int e, int f, int x1, int x2, u64 RM, u64 CM, V& RE, V& RF, V& KN, V& XT1, V& XT2) const {
        const Env& Ev = *E; const Orb& Ob = *O; const int Lb = lab[bl];
        V rowE = red14(_mm512_add_epi8(_mm512_shuffle_epi8(TAB_MUL[4], _mm512_add_epi8(_mm512_load_si512(Ev.Txx[e]), _mm512_load_si512(Ev.Tyx[f]))), _mm512_shuffle_epi8(TAB_MUL[5], _mm512_load_si512(Ev.EPS[Lb]))));
        V rowF = red14(_mm512_add_epi8(_mm512_shuffle_epi8(TAB_MUL[4], _mm512_add_epi8(_mm512_load_si512(Ev.Txy[e]), _mm512_load_si512(Ev.Tyy[f]))), _mm512_shuffle_epi8(TAB_MUL[5], _mm512_load_si512(Ev.PHI[Lb]))));
        RE = _mm512_or_si512(rowE, _mm512_load_si512(EI2[e])); RF = _mm512_or_si512(rowF, _mm512_load_si512(FI2[f]));
        const V x40 = _mm512_set1_epi8(0x40);
        RE = _mm512_mask_mov_epi8(RE, RM, _mm512_or_si512(RE, x40)); RF = _mm512_mask_mov_epi8(RF, CM, _mm512_or_si512(RF, x40));
        const int ea = Ob.ea[e], eb = Ob.eb[e], fa = Ob.fa[f], fb = Ob.fb[f];
        __m128i su = _mm_add_epi8(_mm_add_epi8(_mm_loadu_si128((const __m128i*)UtL[ea]), _mm_loadu_si128((const __m128i*)UtL[eb])), _mm_add_epi8(_mm_loadu_si128((const __m128i*)UtL[12 + fa]), _mm_loadu_si128((const __m128i*)UtL[12 + fb])));
        const __m128i k7 = _mm_set1_epi8(7), k14 = _mm_set1_epi8(14);
        su = _mm_min_epu8(su, _mm_sub_epi8(su, k14)); su = _mm_min_epu8(su, _mm_sub_epi8(su, k7));
        __m128i kv = _mm_add_epi8(_mm_load_si128((const __m128i*)K0s[bl]), _mm_shuffle_epi8(_mm512_castsi512_si128(TAB_MUL[5]), su));
        kv = _mm_min_epu8(kv, _mm_sub_epi8(kv, k7));
        __m128i kn = _mm_sub_epi8(_mm_add_epi8(_mm_load_si128((const __m128i*)VNs[bl]), k7), kv);
        kn = _mm_min_epu8(kn, _mm_sub_epi8(kn, k7));
        KN = _mm512_broadcast_i32x4(kn);
        XT1 = _mm512_setzero_si512(); XT2 = _mm512_setzero_si512();
        if (MODE == 1) XT2 = TAB_MUL[(C->dq[0] * x1) % 7];
        if (MODE == 2 || MODE == 3) { int g1 = (C->dq[0] * (x1 >> 3)) % 7, g2 = (C->dq[1] * (x1 & 7)) % 7; XT1 = _mm512_load_si512(XC[g1 * 7 + g2]); }
        if (MODE == 3) XT2 = TAB_MUL[(C->dq[2] * x2) % 7];
        if (MODE == 4 || MODE == 5) { int tv = x1 >> 3, aw = x1 & 7; int al = (aw + tv * C->kappa) % 7; XT1 = _mm512_load_si512(XT[al * 7 + tv]); }
        if (MODE == 5) XT2 = TAB_MUL[(C->dq[0] * x2) % 7];
    }
    // survivor mask of one chunk (masks vN / vA already contain validity and the partner rules)
    template<int MODE> static inline __mmask64 test_chunk(V ev, V fv, V kv, V x1v, V x2v, const V& RE, const V& RF, const V& KN, const V& XT1, const V& XT2, u64 vN, u64 vA, __mmask64& mAout) {
        V sum = _mm512_add_epi8(_mm512_permutexvar_epi8(ev, RE), _mm512_permutexvar_epi8(fv, RF));
        if (MODE == 1) sum = _mm512_add_epi8(sum, _mm512_shuffle_epi8(XT2, x1v));
        if (MODE >= 2) sum = _mm512_add_epi8(sum, _mm512_permutexvar_epi8(x1v, XT1));
        if (MODE == 3 || MODE == 5) sum = _mm512_add_epi8(sum, _mm512_shuffle_epi8(XT2, x2v));
        const V v7c = _mm512_set1_epi8(7);
        V s7 = _mm512_and_si512(sum, _mm512_set1_epi8(31));
        s7 = _mm512_min_epu8(s7, _mm512_sub_epi8(s7, _mm512_set1_epi8(14))); s7 = _mm512_min_epu8(s7, _mm512_sub_epi8(s7, v7c));
        V s7p = _mm512_add_epi8(s7, _mm512_set1_epi8(2)); s7p = _mm512_min_epu8(s7p, _mm512_sub_epi8(s7p, v7c));
        const V knv = _mm512_permutexvar_epi8(kv, KN);
        const V un = _mm512_ternarylogic_epi32(sum, _mm512_set1_epi8((char)0xC0), s7, 0xEA);    // (sum & 0xC0) | s7
        const V ua = _mm512_ternarylogic_epi32(sum, _mm512_set1_epi8((char)0xE0), s7p, 0xEA);   // (sum & 0xE0) | s7p
        const __mmask64 mN = _mm512_mask_cmpeq_epi8_mask(vN, un, knv);
        const __mmask64 mA = _mm512_mask_cmpeq_epi8_mask(vA, ua, knv);
        mAout = mA; return mN | mA;
    }
    void prep_node(int d, int bl) {
        St& s = S[d]; const u8* iKP = AKP(d);
        const int nt = s.ntot, nch = s.nch, sb = s.segS[bl], se = sb + s.segN[bl];
        int ns = 0; for (int q = 0; q < s.nun; q++) { int l = s.ordA[q]; if (l != bl) s.slotlab[ns++] = l; }
        s.nslot = ns;
        for (int c = 0; c < nch; c++) {
            const int b0 = c << 6; u64 v = (nt - b0 >= 64) ? ~0ULL : _bzhi_u64(~0ULL, nt - b0);
            if (se > b0 && sb < b0 + 64) v &= ~rmask(max(sb - b0, 0), min(se - b0, 64));
            s.VALID[c] = v;
            const V kv = _mm512_maskz_loadu_epi8(v, iKP + b0);
            s.S15[c] = _mm512_mask_cmpge_epu8_mask(v, kv, _mm512_set1_epi8((char)0xF0));
            for (int j = 0; j < 16; j++) s.SEG[c][j] = 0;
        }
        for (int j = 0; j < ns; j++) { const int l = s.slotlab[j]; const int a = s.segS[l], b = a + s.segN[l];
            for (int c = a >> 6; c <= (b - 1) >> 6; c++) { const int b0 = c << 6; s.SEG[c][j] = rmask(max(a - b0, 0), min(b - b0, 64)); } }
    }
    bool deg_checks(int d1, int un, int z) {     // r02 checks on the complete child level d1
        if (z > un) return false;
        St& t = S[d1]; const u8* E1 = AE(d1); const u8* F1 = AF(d1); const u8* K1 = AKP(d1);
        int mE = 0, mF = 0, orAdj = 0;
        for (int k = 0; k < t.ntot; k++) { mE |= EBITS[E1[k]]; mF |= FBITS[F1[k]]; int st = K1[k] >> 4; orAdj |= (st < 10) ? (1 << st) : 0; }
        if ((orAdj & t.open) != t.open) return false;
        for (int Sp = 0; Sp < 12; Sp++) if ((t.capE[Sp] > 0 && !(mE >> Sp & 1)) || (t.capF[Sp] > 0 && !(mF >> Sp & 1))) return false;
        return true;
    }
    template<int MODE> bool rec(int d);
    int run(const vector<int>& labs, const vector<const OptList*>& opts);
};

template<int MODE>
bool FStar::rec(int d) {
    if (++nodes > nodelimit) { limit = true; return false; }
    St& s = S[d];
    if (s.nun == 0) return s.open == 0;     // every label has exactly one neighbour (deg checks guarantee the rest)
    int bl = -1, bn = 1 << 30;
    for (int q = 0; q < s.nun; q++) { int l = s.ordA[q]; if (s.segN[l] < bn || (s.segN[l] == bn && l < bl)) { bn = s.segN[l]; bl = l; } }
    if (bn == 0) return false;
    prep_node(d, bl);
    const Orb& Ob = *O;
    St& t = S[d + 1];
    const u8* iE = AE(d); const u8* iF = AF(d); const u8* iX1 = AX1(d); const u8* iX2 = AX2(d); const u8* iKP = AKP(d);
    u8* oE = AE(d + 1); u8* oF = AF(d + 1); u8* oX1 = AX1(d + 1); u8* oX2 = AX2(d + 1); u8* oKP = AKP(d + 1);
    const int nch = s.nch, ns = s.nslot;
    const u64 allslots = (ns >= 64) ? ~0ULL : ((1ULL << ns) - 1);
    // dead rows / cols from the node's exhausted capacities
    u64 RM0 = 0, CM0 = 0; for (int Sp = 0; Sp < 12; Sp++) { if (s.capE[Sp] <= 0) RM0 |= ERM[Sp]; if (s.capF[Sp] <= 0) CM0 |= FCM[Sp]; }
    const int bS = s.segS[bl], bN = s.segN[bl];
    alignas(64) u64 M[MAXCH], MA[MAXCH];
    for (int ii = bS; ii < bS + bN; ii++) {
        const int e = iE[ii], f = iF[ii], x1 = iX1[ii], x2 = iX2[ii], kp = iKP[ii], st = kp >> 4;
        int code = 0;
        if (sym) { code = code_of(x1, x2); if (!allowed[s.Sidx * NCODE + code]) { symFiltered++; continue; } }
        const int ea = Ob.ea[e], eb = Ob.eb[e], fa = Ob.fa[f], fb = Ob.fb[f];
        u64 RM = RM0, CM = CM0;
        if (s.capE[ea] == 1) RM |= ERM[ea]; if (s.capE[eb] == 1) RM |= ERM[eb];
        if (s.capF[fa] == 1) CM |= FCM[fa]; if (s.capF[fb] == 1) CM |= FCM[fb];
        const int gi = ridx(bl, e, f);
        const V x40 = _mm512_set1_epi8(0x40);
        V RE = TCR[gi], RF = TCF[gi];
        RE = _mm512_mask_mov_epi8(RE, RM, _mm512_or_si512(RE, x40)); RF = _mm512_mask_mov_epi8(RF, CM, _mm512_or_si512(RF, x40));
        const V KN = _mm512_broadcast_i32x4(_mm_loadu_si128((const __m128i*)(TCK.data() + (size_t)gi * 16)));
        V XT1 = _mm512_setzero_si512(), XT2 = _mm512_setzero_si512();
        if (MODE == 1) XT2 = TAB_MUL[(C->dq[0] * x1) % 7];
        if (MODE == 2 || MODE == 3) { int g1 = (C->dq[0] * (x1 >> 3)) % 7, g2 = (C->dq[1] * (x1 & 7)) % 7; XT1 = _mm512_load_si512(XC[g1 * 7 + g2]); }
        if (MODE == 3) XT2 = TAB_MUL[(C->dq[2] * x2) % 7];
        if (MODE == 4 || MODE == 5) { int tv = x1 >> 3, aw = x1 & 7; int al = (aw + tv * C->kappa) % 7; XT1 = _mm512_load_si512(XT[al * 7 + tv]); }
        if (MODE == 5) XT2 = TAB_MUL[(C->dq[0] * x2) % 7];
        const u64 amask = (st == 15) ? ~0ULL : 0ULL;          // the chosen option may take a neighbour only if free
        const V vst = _mm512_set1_epi8((char)(st << 4)), vxf0 = _mm512_set1_epi8((char)0xF0);
        V cntLo = _mm512_setzero_si512(), cntHi = cntLo;
        for (int c = 0; c < nch; c++) {
            const u64 valid = s.VALID[c];
            if (!valid) { M[c] = 0; MA[c] = 0; continue; }
            const int b0 = c << 6;
            const V ev = _mm512_maskz_loadu_epi8(valid, iE + b0), fv = _mm512_maskz_loadu_epi8(valid, iF + b0), kv = _mm512_maskz_loadu_epi8(valid, iKP + b0);
            V x1v = _mm512_setzero_si512(), x2v = x1v;
            if (MODE >= 1) x1v = _mm512_maskz_loadu_epi8(valid, iX1 + b0);
            if (MODE == 3 || MODE == 5) x2v = _mm512_maskz_loadu_epi8(valid, iX2 + b0);
            u64 vN = valid;
            if (st < 10) vN &= ~_mm512_mask_cmpeq_epi8_mask(valid, _mm512_and_si512(kv, vxf0), vst);   // p's other partner candidates
            const u64 vA = valid & s.S15[c] & amask;
            __mmask64 mA; const __mmask64 m = test_chunk<MODE>(ev, fv, kv, x1v, x2v, RE, RF, KN, XT1, XT2, vN, vA, mA);
            M[c] = m; MA[c] = mA;
            const V bm = _mm512_set1_epi64((long long)m);
            cntLo = _mm512_add_epi64(cntLo, _mm512_popcnt_epi64(_mm512_and_si512(bm, _mm512_load_si512(s.SEG[c]))));
            if (ns > 8) cntHi = _mm512_add_epi64(cntHi, _mm512_popcnt_epi64(_mm512_and_si512(bm, _mm512_load_si512(s.SEG[c] + 8))));
        }
        alignas(64) u64 cnt[16]; _mm512_store_si512(cnt, cntLo); _mm512_store_si512(cnt + 8, cntHi);
        u64 alive = 0; for (int j = 0; j < ns; j++) alive |= (cnt[j] != 0 ? 1ULL : 0ULL) << j;
        if (alive != allslots) continue;
        // compact the survivors (adjacent ones get partner bl)
        const V vbl = _mm512_set1_epi8((char)(bl << 4)), x0f = _mm512_set1_epi8(0x0F);
        int w = 0;
        for (int c = 0; c < nch; c++) {
            const u64 m = M[c]; if (!m) continue;
            const int b0 = c << 6;
            V kv = _mm512_loadu_si512(iKP + b0);
            kv = _mm512_mask_blend_epi8(MA[c], kv, _mm512_or_si512(_mm512_and_si512(kv, x0f), vbl));
            _mm512_storeu_si512(oE + w, _mm512_maskz_compress_epi8(m, _mm512_loadu_si512(iE + b0)));
            _mm512_storeu_si512(oF + w, _mm512_maskz_compress_epi8(m, _mm512_loadu_si512(iF + b0)));
            if (MODE >= 1) _mm512_storeu_si512(oX1 + w, _mm512_maskz_compress_epi8(m, _mm512_loadu_si512(iX1 + b0)));
            if (MODE == 3 || MODE == 5) _mm512_storeu_si512(oX2 + w, _mm512_maskz_compress_epi8(m, _mm512_loadu_si512(iX2 + b0)));
            _mm512_storeu_si512(oKP + w, _mm512_maskz_compress_epi8(m, kv));
            w += __builtin_popcountll(m);
        }
        // child state
        t.asg = s.asg | (1 << bl);
        t.open = s.open; if (st < 10) t.open &= ~(1 << st); if (st == 15) t.open |= 1 << bl;
        memcpy(t.capE, s.capE, 16); memcpy(t.capF, s.capF, 16); t.capE[ea]--; t.capE[eb]--; t.capF[fa]--; t.capF[fb]--;
        t.nun = ns; t.ntot = w; t.nch = (w + 63) >> 6; int off = 0;
        for (int j = 0; j < ns; j++) { int l = s.slotlab[j]; t.ordA[j] = l; t.segS[l] = off; t.segN[l] = (int)cnt[j]; off += (int)cnt[j]; }
        t.Sidx = sym ? spanT[s.Sidx * NCODE + code] : 0;
        const int un = ns, z = __builtin_popcount(t.open);
        if (un == 0) { if (z != 0) continue; }
        else if (d + 1 >= dchk && !deg_checks(d + 1, un, z)) continue;
        if (rec<MODE>(d + 1)) return true;
        if (limit) return false;
    }
    return false;
}

int FStar::run(const vector<int>& labs, const vector<const OptList*>& opts) {
    nl = labs.size(); if (nl > MAXS) return 2;
    size_t tot = 0;
    for (int a = 0; a < nl; a++) { lab[a] = labs[a]; tot += opts[a]->n; }
    if (tot > (size_t)(MAXCH - 2) * 64) return -1;
    arena = tot + 256;
    size_t need = arena * (nl + 2);
    if (bE.size() < need) { bE.resize(need); bF.resize(need); bX1.resize(need); bX2.resize(need); bKP.resize(need); }
    if ((int)S.size() < nl + 2) S.resize(nl + 2);
    memset(UtL, 0, sizeof UtL); memset(K0s, 0, sizeof K0s); memset(VNs, 0, sizeof VNs);
    for (int a = 0; a < nl; a++) {
        for (int w = 0; w < 24; w++) UtL[w][a] = E->U[lab[a]][w];
        for (int b = 0; b < nl; b++) { int cc = 0; for (int w = 0; w < 24; w++) cc += CL[lab[a]][w] * E->U[lab[b]][w];
            K0s[a][b] = cc % 7; VNs[a][b] = md(1 - P0L[lab[a]][lab[b]]); }
    }
    memset(EI2, 0, sizeof EI2); memset(FI2, 0, sizeof FI2); memset(ERM, 0, sizeof ERM); memset(FCM, 0, sizeof FCM);
    for (int i = 0; i < O->ne; i++) { for (int j = 0; j < O->ne; j++) { int x = O->EI[i][j]; EI2[i][j] = (x == 9) ? 0x40 : (x ? 0x20 : 0); }
        ERM[O->ea[i]] |= 1ULL << i; ERM[O->eb[i]] |= 1ULL << i; EBITS[i] = (1 << O->ea[i]) | (1 << O->eb[i]); }
    for (int i = 0; i < O->nf; i++) { for (int j = 0; j < O->nf; j++) { int x = O->FI[i][j]; FI2[i][j] = (x == 9) ? 0x40 : (x ? 0x20 : 0); }
        FCM[O->fa[i]] |= 1ULL << i; FCM[O->fb[i]] |= 1ULL << i; FBITS[i] = (1 << O->fa[i]) | (1 << O->fb[i]); }
    St& s0 = S[0];
    size_t pos = 0;
    nodes = 0; limit = false; symFiltered = 0;
    for (int a = 0; a < nl; a++) {
        const OptList& Lo = *opts[a]; int n = 0;
        for (int i = 0; i < Lo.n; i++) {
            int e = Lo.E[i], f = Lo.F[i];
            int d0 = (O->ea[e] == P || O->eb[e] == P) + (O->fa[f] == P || O->fb[f] == P);
            if (d0 == 2) continue;
            AE(0)[pos + n] = e; AF(0)[pos + n] = f; AX1(0)[pos + n] = Lo.X1[i]; AX2(0)[pos + n] = Lo.X2[i]; AKP(0)[pos + n] = a | ((d0 ? 14 : 15) << 4); n++;
        }
        s0.ordA[a] = a; s0.segS[a] = pos; s0.segN[a] = n; pos += n;
        if (n == 0) return 0;
    }
    s0.ntot = pos; s0.nch = (pos + 63) >> 6; s0.nun = nl; s0.Sidx = 0; s0.asg = 0; s0.open = 0;
    { int ng = 0;
      for (int a = 0; a < nl; a++) for (int e = 0; e < 64; e++) { ROWB[a][e] = 0; ROWM[a][e] = 0; }
      for (int a = 0; a < nl; a++) { const u8* E0 = AE(0) + s0.segS[a]; const u8* F0 = AF(0) + s0.segS[a];
          for (int i = 0; i < s0.segN[a]; i++) { int e = E0[i], f = F0[i]; if (ROWM[a][e] >> f & 1) continue; if (!ROWM[a][e]) ROWB[a][e] = 0; ROWM[a][e] |= 1ULL << f; } }
      for (int a = 0; a < nl; a++) for (int e = 0; e < 64; e++) { ROWB[a][e] = ng; ng += __builtin_popcountll(ROWM[a][e]); }
      TCR.assign(ng + 1); TCF.assign(ng + 1); TCK.assign((size_t)(ng + 1) * 16, 0);
      for (int a = 0; a < nl; a++) for (int e = 0; e < 64; e++) for (u64 fm = ROWM[a][e]; fm; fm &= fm - 1) {
          int f = __builtin_ctzll(fm); int g = ridx(a, e, f);
          V RE, RF, KN, X1t, X2t;
          switch (C->mode) { case 0: tables<0>(a, e, f, 0, 0, 0, 0, RE, RF, KN, X1t, X2t); break; default: tables<0>(a, e, f, 0, 0, 0, 0, RE, RF, KN, X1t, X2t); break; }
          TCR[g] = RE; TCF[g] = RF; _mm_storeu_si128((__m128i*)(TCK.data() + (size_t)g * 16), _mm512_castsi512_si128(KN));
      } }
    long sE = 0, sF = 0;
    for (int Sp = 0; Sp < 16; Sp++) { s0.capE[Sp] = 0; s0.capF[Sp] = 0; }
    for (int Sp = 0; Sp < 12; Sp++) { s0.capE[Sp] = E->Nx[P][Sp]; s0.capF[Sp] = E->Ny[P][Sp]; sE += s0.capE[Sp]; sF += s0.capF[Sp]; }
    if (nl == 10 && (sE != 20 || sF != 20)) return 0;
    if (sym && C->nC >= 1) { int v = (C->dq[C->nC - 1] == 3) ? 1 : 0; allowed = SYM[C->nC].allowed[v].data(); spanT = SYM[C->nC].span.data(); NCODE = SYM[C->nC].NC; }
    else sym = false;
    bool r = false;
    switch (C->mode) { case 0: r = rec<0>(0); break; case 1: r = rec<1>(0); break; case 2: r = rec<2>(0); break;
                       case 3: r = rec<3>(0); break; case 4: r = rec<4>(0); break; case 5: r = rec<5>(0); break; }
    return r ? 1 : (limit ? 2 : 0);
}

// ============================================================== input
static MI DMX; static vector<MI> DMB;
static bool load_data(const char* path) {
    FILE* f = fopen(path, "r"); if (!f) return false; int t;
    for (int i = 0; i < 576; i++) if (fscanf(f, "%d", &t) != 1) return false;
    int nx; if (fscanf(f, "%d", &nx) != 1) return false;
    DMX.resize(nx); DMB.resize(nx);
    for (int x = 0; x < nx; x++) {
        int pr[12], ty, st, nb; for (int j = 0; j < 12; j++) if (fscanf(f, "%d", &pr[j]) != 1) return false;
        if (fscanf(f, "%d %d %d", &ty, &st, &nb) != 3) return false;
        DMX[x].assign(12, 0); for (int e = 0; e < 6; e++) { DMX[x][pr[2 * e]] = pr[2 * e + 1]; DMX[x][pr[2 * e + 1]] = pr[2 * e]; }
        DMB[x].resize(nb);
        for (int b = 0; b < nb; b++) {
            int q[12], t2, sz; for (int j = 0; j < 12; j++) if (fscanf(f, "%d", &q[j]) != 1) return false;
            if (fscanf(f, "%d %d", &t2, &sz) != 2) return false;
            DMB[x][b].assign(12, 0); for (int e = 0; e < 6; e++) { DMB[x][b][q[2 * e]] = q[2 * e + 1]; DMB[x][b][q[2 * e + 1]] = q[2 * e]; }
        }
    }
    fclose(f); return true;
}
static bool parse_line(char* line, bool leaves, VI& v) {
    v.clear();
    if (leaves) {
        char* q = line; if (!strncmp(q, "LEAF", 4)) q += 4;
        int x, b, rr; char ph[256]; if (sscanf(q, "%d %d %d %255s", &x, &b, &rr, ph) != 4) return false;
        if (x < 0 || x >= (int)DMX.size() || b < 0 || b >= (int)DMB[x].size()) return false;
        for (int i = 0; i < 12; i++) v.push_back(DMX[x][i]);
        for (int i = 0; i < 12; i++) v.push_back(DMB[x][b][i]);
        char* t = ph; for (int i = 0; i < 12; i++) { v.push_back((int)strtol(t, &t, 10)); t++; }
    } else {
        char* s = line; char* endp;
        while (*s) { long x = strtol(s, &endp, 10); if (endp == s) { s++; continue; } v.push_back((int)x); s = endp; }
        if (v.size() == 37) v.erase(v.begin());
    }
    return v.size() == 36;
}

// ============================================================== subset spec (RIGID_SUB)
static bool parse_sub(const char* spec, vector<char>& SUB) {
    SUB.assign(NL, 0); string sp = spec; size_t pos = 0;
    while (pos < sp.size()) {
        size_t e = sp.find(',', pos); if (e == string::npos) e = sp.size();
        string tok = sp.substr(pos, e - pos); pos = e + 1; int val = atoi(tok.substr(tok.find(':') + 1).c_str());
        for (int l = 0; l < NL; l++) { int a = LA[l], b = LB[l];
            if (tok.rfind("line:", 0) == 0 && (a / 2 == val - 1 || b / 2 == val - 1)) SUB[l] = 1;
            if (tok.rfind("star:", 0) == 0 && (a == val || b == val)) SUB[l] = 1;
            if (tok.rfind("lab:", 0) == 0 && l == val) SUB[l] = 1; }
    }
    return true;
}

// ============================================================== Pi enumeration (imp20 order)
static void enum_pis(const Env& E, int rho, const vector<char>& act, bool anyEmptyRaw, vector<VI>& PIS) {
    PIS.clear();
    if (anyEmptyRaw) return;
    if (rho == 0) { PIS.push_back(VI()); return; }
    int NC = 1; for (int i = 0; i < E.k; i++) NC *= 7;
    for (int c = 1; c < NC; c++) {
        int vv[8]; int x = c; for (int i = 0; i < E.k; i++) { vv[i] = x % 7; x /= 7; }
        int lead = -1; for (int i = 0; i < E.k; i++) if (vv[i]) { lead = i; break; }
        if (vv[lead] != 1) continue;
        bool ok = true;
        for (int l = 0; l < NL && ok; l++) if (act[l] && !(E.hasZero[l] || (E.dirs[l][c >> 6] >> (c & 63) & 1))) ok = false;
        if (ok) PIS.push_back(VI(vv, vv + E.k));
    }
}

// ============================================================== imp mode driver
static Orb GO; static Env GE; static Search SE; static BitSearch BS; static BitStar BT; static FusedStar FS; static FStar FT; static OptList OPT[NL];
static bool USE_BITSTAR = false, CHECK_BITSTAR = false, USE_FUSED = false, CHECK_FUSED = false, USE_FSTAR = false; static int FSTAR_DCHK = 0; static bool FSTAR_RELAX = false, FSTAR_SELF = false; static long CHK_runs = 0, CHK_bad = 0, ROWS_TOT = 0, OPTS_TOT = 0;
struct RhoStat { long npi = 0, feas = 0, dead = 0, lim = 0, nodes = 0; double secs = 0; double optsum = 0; long optn = 0; };
static int run_imp(int argc, char** argv) {
    bool leaves = false; int ai = 2;
    if (ai < argc && !strcmp(argv[ai], "--leaves")) { if (!load_data(argv[ai + 1])) { fprintf(stderr, "bad data\n"); return 1; } leaves = true; ai += 2; }
    if (ai >= argc) { fprintf(stderr, "usage\n"); return 1; }
    FILE* f = fopen(argv[ai], "r"); if (!f) { fprintf(stderr, "no file\n"); return 1; }
    long nodelimit = ai + 1 < argc ? atol(argv[ai + 1]) : 20000000L;
    int maxrho = getenv("RIGID_MAXRHO") ? atoi(getenv("RIGID_MAXRHO")) : 2;
    bool nosym = getenv("IMP20_NOSYM") != nullptr; bool nocov = getenv("RF_NOCOV") != nullptr; bool usebits = getenv("RF_BITS") != nullptr;
    bool submode = getenv("RIGID_SUB") != nullptr; vector<char> act(NL, 1);
    if (submode) parse_sub(getenv("RIGID_SUB"), act);
    vector<int> labs; for (int l = 0; l < NL; l++) if (act[l]) labs.push_back(l);
    const int delta = -1;   // forced class at m = 22
    // RF_DEG=1 with RIGID_SUB=star:P : add r02's degree/capacity constraints of star P (production constraint set)
    int degP = -1;
    if (getenv("RF_DEG") && submode) { string sp = getenv("RIGID_SUB"); if (sp.rfind("star:", 0) == 0) degP = atoi(sp.c_str() + 5); }
    if (getenv("RF_ANYDISC")) anydisc = true;
    char line[4096]; int cfg = 0; VI v;
    double totsec = 0;
    while (fgets(line, sizeof line, f)) {
        if (!parse_line(line, leaves, v)) continue;
        cfg++;
        double t0 = cpunow();
        prep_orbit(GO, &v[0], &v[12]);
        int st = setup_env(GO, GE, &v[24]);
        if (st == 1) { printf("cfg %d: rank %d SIGN\n", cfg, GE.r); fflush(stdout); continue; }
        if (st == 2) { printf("cfg %d: rank %d > m=%d INFEASIBLE(rank)\n", cfg, GE.r, MRES); fflush(stdout); continue; }
        if (st == 3) { printf("cfg %d: rank %d unsupported (rank <= 18: use imp20)\n", cfg, GE.r); fflush(stdout); continue; }
        if (st != 0) { printf("cfg %d: rank %d setup error %d\n", cfg, GE.r, st); fflush(stdout); continue; }
        int rhomax = min(min(GE.n0 / 2, maxrho), GE.k); if (rhomax > 1) rhomax = 1;
        build_tables(GO, GE); build_raw(GO, GE, rhomax >= 1);
        bool anyEmptyRaw = false; for (int l = 0; l < NL; l++) if (act[l] && GE.nraw[l] == 0) anyEmptyRaw = true;
        string detail; long totnodes = 0; bool anyFeas = false, anyLim = false;
        RhoStat RS[2];
        for (int rho = 0; rho <= rhomax; rho++) {
            double tr0 = cpunow();
            vector<VI> PIS; enum_pis(GE, rho, act, anyEmptyRaw, PIS);
            RhoStat& R = RS[rho]; R.npi = PIS.size();
            for (auto& pi : PIS) {
                PiCtx C; if (!make_pictx(GO, GE, rho, rho ? pi.data() : nullptr, delta, C)) { R.dead++; continue; }
                bool empty = false, toomany = false;
                vector<const OptList*> ol;
                for (int l : labs) { long n = gen_label_vec(GO, GE, C, l, OPT[l], 200000); if (n > 200000) toomany = true; if (n == 0) { empty = true; break; } ol.push_back(&OPT[l]); }
                if (toomany) { R.lim++; continue; }
                if (empty) { R.dead++; continue; }
                int res;
                if (!submode && usebits) {
                    BS.O = &GO; BS.E = &GE; BS.C = &C; BS.sym = (C.nC >= 1 && C.nC <= 4 && !nosym); BS.nodelimit = nodelimit;
                    res = BS.run(labs, ol); R.nodes += BS.nodes;
                    if (getenv("RF_BITSTAT")) fprintf(stderr, "bits: nodes %ld rows %ld pools %zu\n", BS.nodes, BS.rowsComputed, BS.poolsUsed);
                } else {
                    SE.O = &GO; SE.E = &GE; SE.C = &C; SE.deg = (degP >= 0); SE.full = !submode; SE.cov = !nocov; SE.sym = (C.nC >= 1 && C.nC <= 4 && !nosym); SE.P = degP >= 0 ? degP : 0;
                    SE.nodelimit = nodelimit;
                    res = SE.run(labs, ol);
                    R.nodes += SE.nodes;
                }
                if (res == 1) R.feas++; else if (res == 2) R.lim++; else R.dead++;
            }
            R.secs = cpunow() - tr0;
            char buf[256]; snprintf(buf, sizeof buf, " rho%d(nC=%d):Pi=%ld feas=%ld dead=%ld lim=%ld", rho, GE.n0 - 2 * rho, R.npi, R.feas, R.dead, R.lim);
            detail += buf; if (R.feas) anyFeas = true; if (R.lim) anyLim = true; totnodes += R.nodes;
        }
        double secs = cpunow() - t0; totsec += secs;
        const char* vd = anyFeas ? "FEASIBLE" : (anyLim ? "LIMIT" : "INFEASIBLE");
        printf("cfg %d: rank %d k=%d disc=%s opts_raw/label=%.0f%s nodes=%ld t=%.3fs -> %s", cfg, GE.r, GE.k, GE.detsq ? "sq" : "nsq", (double)GE.nrawtot / NL, detail.c_str(), totnodes, secs, vd);
        printf(" | rho0 nodes=%ld t=%.4f", RS[0].nodes, RS[0].secs);
        if (rhomax >= 1) printf(" rho1 nodes=%ld t=%.4f", RS[1].nodes, RS[1].secs);
        printf("\n");
        fflush(stdout);
    }
    fprintf(stderr, "total cpu %.3f s\n", totsec);
#ifdef STATS
    fprintf(stderr, "STATS attempts %ld labels %ld chunks %ld survivors %ld\n", ST_att, ST_lab, ST_chunk, ST_surv);
#endif
    return 0;
}

// ============================================================== production driver
static int run_prod(int argc, char** argv) {
    bool leaves = false; int ai = 2;
    if (ai < argc && !strcmp(argv[ai], "--leaves")) { if (!load_data(argv[ai + 1])) { fprintf(stderr, "bad data\n"); return 1; } leaves = true; ai += 2; }
    if (ai >= argc) { fprintf(stderr, "usage\n"); return 1; }
    FILE* f = fopen(argv[ai], "r"); if (!f) { fprintf(stderr, "no file\n"); return 1; }
    long nodelimit = ai + 1 < argc ? atol(argv[ai + 1]) : 20000000L;
    int maxstars = ai + 2 < argc ? atoi(argv[ai + 2]) : 12;
    bool nosym = getenv("IMP20_NOSYM") != nullptr;
    bool verbose = getenv("RF_VERBOSE") != nullptr;
    // round-2 production defaults: OCN filter, FStar search, r02 degree checks for children at depth >= 3 (= parent depth >= 2)
    OCN_ON = getenv("RF_NOOCN") == nullptr; USE_BITSTAR = getenv("RF_BITSTAR") != nullptr; CHECK_BITSTAR = getenv("RF_CHECKBIT") != nullptr;
    USE_FUSED = getenv("RF_FUSED") != nullptr; CHECK_FUSED = getenv("RF_CHECKFUSED") != nullptr;
    USE_FSTAR = getenv("RF_LIST") == nullptr && !USE_FUSED && !USE_BITSTAR; FSTAR_DCHK = getenv("RF_DCHK") ? atoi(getenv("RF_DCHK")) : 3; FSTAR_RELAX = getenv("RF_RELAX") != nullptr; FSTAR_SELF = getenv("RF_SELFTEST") != nullptr;
    if (FSTAR_SELF) CHECK_FUSED = true;
    const int delta = -1;
    char line[4096]; int cfg = 0; VI v;
    vector<char> act(NL, 1);
    vector<int> all60; for (int l = 0; l < NL; l++) all60.push_back(l);
    double totsec = 0;
    while (fgets(line, sizeof line, f)) {
        if (!parse_line(line, leaves, v)) continue;
        cfg++;
        double t0 = cpunow();
        prep_orbit(GO, &v[0], &v[12]);
        int st = setup_env(GO, GE, &v[24]);
        if (st == 1) { printf("cfg %d: rank %d SIGN -> INFEASIBLE\n", cfg, GE.r); fflush(stdout); continue; }
        if (st == 2) { printf("cfg %d: rank %d > m INFEASIBLE(rank)\n", cfg, GE.r); fflush(stdout); continue; }
        if (st == 3) { printf("cfg %d: rank %d unsupported (rank <= 18: use imp20)\n", cfg, GE.r); fflush(stdout); continue; }
        if (st != 0) { printf("cfg %d: rank %d setup error %d\n", cfg, GE.r, st); fflush(stdout); continue; }
        int rhomax = min(GE.n0 / 2, GE.k); if (rhomax > 1) rhomax = 1;
        build_tables(GO, GE);
        if (OCN_ON) { build_raw(GO, GE, false); apply_ocn(GO, GE); if (rhomax >= 1) build_dirs(GE); }
        else build_raw(GO, GE, rhomax >= 1);
        bool anyEmptyRaw = false; for (int l = 0; l < NL; l++) if (GE.nraw[l] == 0) anyEmptyRaw = true;
        string detail; long totnodes = 0; bool anyFeas = false, anyLim = false;
        long nEsc = 0; double tSetup = cpunow() - t0, tGen = 0, tSearch = 0;
        RhoStat RS[2];
        for (int rho = 0; rho <= rhomax; rho++) {
            double tr0 = cpunow();
            vector<VI> PIS; enum_pis(GE, rho, act, anyEmptyRaw, PIS);
            RhoStat& R = RS[rho]; R.npi = PIS.size();
            long nEmpty = 0, nStarDead = 0, nStars = 0;
            for (auto& pi : PIS) {
                PiCtx C; if (!make_pictx(GO, GE, rho, rho ? pi.data() : nullptr, delta, C)) { R.dead++; continue; }
                bool empty = false; double tg0 = cpunow(); long cntl[NL]; bool have[NL];
                for (int l = 0; l < NL; l++) { cntl[l] = count_label(GO, GE, C, l); have[l] = false; if (cntl[l] == 0) { empty = true; break; } }
                if (!empty) { long sumc = 0; for (int l = 0; l < NL; l++) sumc += cntl[l]; R.optsum += (double)sumc / NL; R.optn++; }
                tGen += cpunow() - tg0;
                if (empty) { R.dead++; nEmpty++; continue; }
                // star order by r02 score
                vector<pair<double,int>> sc;
                for (int Pp = 0; Pp < 12; Pp++) { double s = 0; for (int l = 0; l < NL; l++) if (LA[l] == Pp || LB[l] == Pp) s += log2(cntl[l] + 1.0); sc.push_back({s, Pp}); }
                sort(sc.begin(), sc.end());
                auto need = [&](int l) { if (!have[l]) { double tg1 = cpunow(); gen_label_vec(GO, GE, C, l, OPT[l], 1000000); have[l] = true; tGen += cpunow() - tg1; } };
                bool dead = false; bool lim = false;
                for (int si = 0; si < maxstars && si < 12 && !dead; si++) {
                    int Pp = sc[si].second; vector<int> labs; vector<const OptList*> ol;
                    for (int l = 0; l < NL; l++) if (LA[l] == Pp || LB[l] == Pp) { need(l); labs.push_back(l); ol.push_back(&OPT[l]); }
                    SE.O = &GO; SE.E = &GE; SE.C = &C; SE.deg = true; SE.full = false; SE.cov = false; SE.sym = (C.nC >= 1 && !nosym); SE.P = Pp; SE.nodelimit = nodelimit;
#ifdef STATS
                    { long tot = 0; for (int l : labs) tot += OPT[l].n; ST_staropts += tot; ST_stars++; }
#endif
                    double ts0 = cpunow(); int res; long nn;
                    if (USE_FSTAR) { FT.O = &GO; FT.E = &GE; FT.C = &C; FT.sym = (C.nC >= 1 && !nosym); FT.P = Pp; FT.nodelimit = nodelimit; FT.dchk = FSTAR_DCHK; FT.relax = FSTAR_RELAX; FT.selftest = FSTAR_SELF;
                        res = FT.run(labs, ol); nn = FT.nodes; if (res == -1) { res = SE.run(labs, ol); nn = SE.nodes; } }
                    else if (USE_FUSED || CHECK_FUSED) { FS.O = &GO; FS.E = &GE; FS.C = &C; FS.sym = (C.nC >= 1 && !nosym); FS.P = Pp; FS.nodelimit = nodelimit; res = FS.run(labs, ol); nn = FS.nodes; }
                    else if (USE_BITSTAR || CHECK_BITSTAR) { BT.O = &GO; BT.E = &GE; BT.C = &C; BT.sym = (C.nC >= 1 && !nosym); BT.P = Pp; BT.nodelimit = nodelimit; res = BT.run(labs, ol); nn = BT.nodes; ROWS_TOT += BT.rowsComputed; OPTS_TOT += BT.optBase[BT.nl]; }
                    else { res = SE.run(labs, ol); nn = SE.nodes; }
                    tSearch += cpunow() - ts0;
                    if (CHECK_BITSTAR || CHECK_FUSED) { SE.O = &GO; SE.E = &GE; SE.C = &C; SE.deg = true; SE.full = false; SE.cov = false; SE.sym = (C.nC >= 1 && !nosym); SE.P = Pp; SE.nodelimit = nodelimit;
                        int r2 = SE.run(labs, ol); CHK_runs++; bool exact = !(USE_FSTAR && FSTAR_DCHK != 0);
                        if (r2 != res || (exact && SE.nodes != nn)) { CHK_bad++; if (CHK_bad < 10) fprintf(stderr, "MISMATCH cfg %d star %d: new %d/%ld list %d/%ld\n", cfg, Pp, res, nn, r2, SE.nodes); } }
                    R.nodes += nn; nStars++;
                    if (verbose) printf("   rho%d Pi star %d -> %d nodes %ld\n", rho, Pp, res, SE.nodes);
                    if (res == 0) { dead = true; nStarDead++; }
                    else if (res == 2) lim = true;
                }
                if (dead) { R.dead++; continue; }
                // escalate: full 60-label search, imp20 constraint set
                nEsc++;
                vector<const OptList*> ol; for (int l = 0; l < NL; l++) { need(l); ol.push_back(&OPT[l]); }
                SE.O = &GO; SE.E = &GE; SE.C = &C; SE.deg = false; SE.full = true; SE.cov = false; SE.sym = (C.nC >= 1 && !nosym); SE.P = 0; SE.nodelimit = nodelimit;
                double ts1 = cpunow(); int res = SE.run(all60, ol); tSearch += cpunow() - ts1; R.nodes += SE.nodes;
                if (res == 1) R.feas++; else if (res == 2 || lim) { if (res == 2) R.lim++; else R.dead++; } else R.dead++;
            }
            R.secs = cpunow() - tr0;
            char buf[320]; snprintf(buf, sizeof buf, " rho%d(nC=%d):Pi=%ld empty=%ld stardead=%ld feas=%ld dead=%ld lim=%ld stars=%ld nodes=%ld t=%.4f opts/label=%.0f", rho, GE.n0 - 2 * rho, R.npi, nEmpty, nStarDead, R.feas, R.dead, R.lim, nStars, R.nodes, R.secs, R.optn ? R.optsum / R.optn : 0.0);
            detail += buf; if (R.feas) anyFeas = true; if (R.lim) anyLim = true; totnodes += R.nodes;
        }
        double secs = cpunow() - t0; totsec += secs;
        const char* vd = anyFeas ? "FEASIBLE" : (anyLim ? "LIMIT" : "INFEASIBLE");
        printf("cfg %d: rank %d k=%d disc=%s raw/label=%.0f%s esc=%ld nodes=%ld t=%.4fs -> %s | setup %.4f gen %.4f search %.4f\n", cfg, GE.r, GE.k, GE.detsq ? "sq" : "nsq", (double)GE.nrawtot / NL, detail.c_str(), nEsc, totnodes, secs, vd, tSetup, tGen, tSearch);
        fflush(stdout);
    }
    fprintf(stderr, "total cpu %.3f s\n", totsec);
    if (CHECK_BITSTAR || CHECK_FUSED) fprintf(stderr, "check vs exact list search (r02 rules incl. K(S,T)): %ld star searches compared (%s), %ld mismatches\n", CHK_runs, (USE_FSTAR && FSTAR_DCHK != 0) ? "verdicts" : "verdicts and node counts", CHK_bad);
    if (USE_BITSTAR) fprintf(stderr, "bitstar rows computed %ld, star options %ld\n", ROWS_TOT, OPTS_TOT);
#ifdef STATS
    for (int d = 0; d < 6; d++) fprintf(stderr, "depth %d: nodes %ld child-attempts %ld\n", d, ST_dnodes[d], ST_datt[d]);
    fprintf(stderr, "star searches %ld, mean options per star (10 labels) %.0f\n", ST_stars, (double)ST_staropts / max(1L, ST_stars));
    fprintf(stderr, "fused: attempts %ld, chunks %ld, valid lanes %ld (%.1f per chunk)\n", FS_att, FS_chunk, FS_lanes, (double)FS_lanes / max(1L, FS_chunk));
    fprintf(stderr, "cycles: per-candidate setup %.3g, label loop %.3g (of which kc scalar loop %.3g), post-checks %.3g; label filterings %ld, survivors %ld (%.2f per label)\n", (double)CYC[0], (double)CYC[1], (double)CYC[2], (double)CYC[3], ST_labf, ST_kcsurv, (double)ST_kcsurv / max(1L, ST_labf));
#endif
    return 0;
}

// ============================================================== selfcheck (independent scalar port of imp20 gen_options)
struct RefOpt { int e, f; int t, a; int c[3]; int F[24], Fp[24]; };
static void ref_options(const Env& E, const PiCtx& C, const Orb& O, int li, vector<RefOpt>& out) {
    out.clear();
    int Pp = LA[li], Q = LB[li];
    int pv[24]; for (int w = 0; w < 24; w++) pv[w] = md(1 - CL[li][w]);
    int c0[8]; for (int t = 0; t < E.k; t++) { int sd = 0; for (int w = 0; w < 24; w++) sd += (1 - pv[w] + 7) * E.K[t][w]; c0[t] = sd % 7; }
    { int sx = 0, sy = 0; for (int w = 0; w < 12; w++) { sx += md(1 - pv[w]); sy += md(1 - pv[12 + w]); } if (md(sx - 4) || md(sy - 4)) return; }
    for (int ei = 0; ei < 66; ei++) { int e1 = PAIRA[ei], e2 = PAIRB[ei]; if (E.mu[e1] == e2) continue;
        if (!E.Nx[Pp][e1] || !E.Nx[Pp][e2] || !E.Nx[Q][e1] || !E.Nx[Q][e2]) continue;
        for (int fi = 0; fi < 66; fi++) { int f1 = PAIRA[fi], f2 = PAIRB[fi]; if (E.nu[f1] == f2) continue;
            if (!E.Ny[Pp][f1] || !E.Ny[Pp][f2] || !E.Ny[Q][f1] || !E.Ny[Q][f2]) continue;
            if (!E.Kt[e1][f1] || !E.Kt[e1][f2] || !E.Kt[e2][f1] || !E.Kt[e2][f2]) continue;
            int beta[8]; for (int t = 0; t < E.k; t++) beta[t] = md(c0[t] - 2 * (E.K[t][e1] + E.K[t][e2] + E.K[t][12 + f1] + E.K[t][12 + f2]));
            int pcd = pcode(beta, E.k);
            int t0[3] = {0, 0, 0};
            if (C.rho == 0) { if (pcd >= 0) continue; }
            else { t0[0] = beta[C.pivc]; bool in = true; for (int j = 0; j < E.k; j++) if (md(t0[0] * C.pi[j] - beta[j])) in = false; if (!in) continue; }
            int b[24]; for (int w = 0; w < 24; w++) { int adj = (w < 12) ? (w == e1 || w == e2) : (w - 12 == f1 || w - 12 == f2); b[w] = md(1 - 2 * adj - pv[w]); }
            int g[24]; for (int w = 0; w < 24; w++) g[w] = md(b[w] - t0[0] * C.cvec[w]);
            int r = E.r; int gJ[24], hg[24]; for (int i = 0; i < r; i++) gJ[i] = g[E.piv[i]];
            int nrm0 = 0; for (int i = 0; i < r; i++) { int s = 0; for (int j = 0; j < r; j++) s += E.Hs[i][j] * gJ[j]; hg[i] = s % 7; nrm0 += gJ[i] * hg[i]; }
            nrm0 %= 7;
            int nct = NCODE_[C.nC]; int tnz = (C.rho == 1 && t0[0]) ? 0 : -1;
            for (int ci = 0; ci < nct; ci++) {
                int cc[3] = {0, 0, 0}; int x = ci, Qv = 0; for (int j = 0; j < C.nC; j++) { cc[j] = x % 7; x /= 7; Qv += C.dq[j] * cc[j] * cc[j]; }
                int s = md(5 - nrm0 - Qv);
                int nfree = (tnz >= 0) ? C.rho - 1 : C.rho; int nat = 1; for (int j = 0; j < nfree; j++) nat *= 7;
                if (tnz < 0 && s != 0) continue;
                for (int aidx = 0; aidx < nat; aidx++) {
                    int a = 0; if (C.rho == 1) { if (tnz >= 0) a = s * inv7[(2 * t0[0]) % 7] % 7; else a = aidx; }
                    RefOpt o; o.e = O.eidx[e1][e2]; o.f = O.fidx[f1][f2]; o.t = t0[0]; o.a = a; for (int j = 0; j < 3; j++) o.c[j] = cc[j];
                    memset(o.F, 0, sizeof o.F); memset(o.Fp, 0, sizeof o.Fp); int p = 0;
                    for (int i = 0; i < r; i++) { o.F[p] = gJ[i]; o.Fp[p] = hg[i]; p++; }
                    if (C.rho == 1) { o.F[p] = a; o.Fp[p] = t0[0]; p++; o.F[p] = t0[0]; o.Fp[p] = a; p++; }
                    for (int j = 0; j < C.nC; j++) { o.F[p] = cc[j]; o.Fp[p] = C.dq[j] * cc[j] % 7; p++; }
                    out.push_back(o);
                }
            }
        } }
}
// my scalar product (tables) between option i of label l and option j of label l2
static int my_val(const Env& E, const Orb& O, const PiCtx& C, int l, const OptList& A, int i, int l2, const OptList& B, int j) {
    int e = A.E[i], f = A.F[i], e2 = B.E[j], f2 = B.F[j];
    int ea = O.ea[e], eb = O.eb[e], fa = O.fa[f], fb = O.fb[f];
    int k0 = 0; for (int w = 0; w < 24; w++) k0 += CL[l][w] * E.U[l2][w];
    int K = (k0 + 5 * (E.U[l2][ea] + E.U[l2][eb] + E.U[l2][12 + fa] + E.U[l2][12 + fb])) % 7;
    int rowE = (4 * (E.Txx[e][e2] + E.Tyx[f][e2]) + 5 * E.EPS[l][e2]) % 7;
    int rowF = (4 * (E.Txy[e][f2] + E.Tyy[f][f2]) + 5 * E.PHI[l][f2]) % 7;
    int x1 = A.X1[i], x2 = A.X2[i], y1 = B.X1[j], y2 = B.X2[j];
    int ex = 0;
    switch (C.mode) {
        case 1: ex = C.dq[0] * x1 * y1; break;
        case 2: ex = C.dq[0] * (x1 >> 3) * (y1 >> 3) + C.dq[1] * (x1 & 7) * (y1 & 7); break;
        case 3: ex = C.dq[0] * (x1 >> 3) * (y1 >> 3) + C.dq[1] * (x1 & 7) * (y1 & 7) + C.dq[2] * x2 * y2; break;
        case 4: case 5: { int t = x1 >> 3, aw = x1 & 7, t2 = y1 >> 3, aw2 = y1 & 7; int al = (aw + t * C.kappa) % 7; ex = al * t2 + t * aw2; if (C.mode == 5) ex += C.dq[0] * x2 * y2; } break;
    }
    return (K + rowE + rowF + ex) % 7;
}
static int run_selfcheck(int argc, char** argv) {
    bool leaves = false; int ai = 2;
    if (ai < argc && !strcmp(argv[ai], "--leaves")) { if (!load_data(argv[ai + 1])) { fprintf(stderr, "bad data\n"); return 1; } leaves = true; ai += 2; }
    FILE* f = fopen(argv[ai], "r"); if (!f) { fprintf(stderr, "no file\n"); return 1; }
    int npairs = ai + 1 < argc ? atoi(argv[ai + 1]) : 20000;
    mt19937_64 rng(12345);
    char line[4096]; int cfg = 0; VI v; long badList = 0, badVal = 0, nVal = 0, nOpt = 0, badFilt = 0, nFilt = 0, nPi = 0;
    while (fgets(line, sizeof line, f)) {
        if (!parse_line(line, leaves, v)) continue;
        cfg++;
        prep_orbit(GO, &v[0], &v[12]);
        for (int m = 0; m < 4096; m += 7) { u64 x = 0, y = 0;
            for (int j = 0; j < GO.ne; j++) if ((m >> GO.ea[j] & 1) && (m >> GO.eb[j] & 1)) x |= 1ULL << j;
            for (int j = 0; j < GO.nf; j++) if ((m >> GO.fa[j] & 1) && (m >> GO.fb[j] & 1)) y |= 1ULL << j;
            if (x != GO.PME[m] || y != GO.PMF[m]) { badList++; printf("PME mismatch\n"); break; } }
        int st = setup_env(GO, GE, &v[24]); if (st) continue;
        int rhomax = min(GE.n0 / 2, GE.k); if (rhomax > 1) rhomax = 1;
        build_tables(GO, GE); build_raw(GO, GE, rhomax >= 1);
        // bHb check vs direct
        for (int rho = 0; rho <= rhomax; rho++) {
            vector<char> act(NL, 1); vector<VI> PIS; enum_pis(GE, rho, act, false, PIS);
            if (rho == 1 && PIS.size() > 4) { shuffle(PIS.begin(), PIS.end(), rng); PIS.resize(4); }
            for (auto& pi : PIS) {
                PiCtx C; if (!make_pictx(GO, GE, rho, rho ? pi.data() : nullptr, -1, C)) continue;
                nPi++;
                vector<vector<RefOpt>> R(NL);
                for (int l = 0; l < NL; l++) {
                    gen_label(GO, GE, C, l, OPT[l], 10000000); { OptList tmp; gen_label_vec(GO, GE, C, l, tmp, 10000000); if (tmp.E != OPT[l].E || tmp.F != OPT[l].F || tmp.X1 != OPT[l].X1 || tmp.X2 != OPT[l].X2) { badList++; printf("VEC GEN MISMATCH cfg %d label %d\n", cfg, l); } } ref_options(GE, C, GO, l, R[l]); nOpt += R[l].size(); if (count_label(GO, GE, C, l) != (long)R[l].size()) { badList++; printf("COUNT MISMATCH cfg %d label %d: %ld vs %zu\n", cfg, l, count_label(GO, GE, C, l), R[l].size()); }
                    bool same = (int)R[l].size() == OPT[l].n;
                    for (int i = 0; same && i < OPT[l].n; i++) {
                        const RefOpt& o = R[l][i]; int x1 = OPT[l].X1[i], x2 = OPT[l].X2[i];
                        if (o.e != OPT[l].E[i] || o.f != OPT[l].F[i]) same = false;
                        int code = 0, t = 0;
                        switch (C.mode) { case 1: code = x1; break; case 2: code = (x1 >> 3) + 7 * (x1 & 7); break; case 3: code = (x1 >> 3) + 7 * (x1 & 7) + 49 * x2; break; case 4: t = x1 >> 3; break; case 5: t = x1 >> 3; code = x2; break; }
                        int rcode = o.c[0] + 7 * o.c[1] + 49 * o.c[2];
                        if (code != rcode || t != o.t) same = false;
                    }
                    if (!same) { badList++; if (badList < 5) printf("LIST MISMATCH cfg %d rho %d label %d: mine %d ref %zu\n", cfg, rho, l, OPT[l].n, R[l].size()); }
                }
                // product formula
                for (int it = 0; it < npairs; it++) {
                    int l = rng() % NL, l2 = rng() % NL; if (l == l2 || !OPT[l].n || !OPT[l2].n) continue;
                    int i = rng() % OPT[l].n, j = rng() % OPT[l2].n;
                    if ((int)R[l].size() != OPT[l].n || (int)R[l2].size() != OPT[l2].n) continue;
                    int ref = 0; for (int q = 0; q < MRES; q++) ref += R[l][i].F[q] * R[l2][j].Fp[q]; ref %= 7;
                    int mine = my_val(GE, GO, C, l, OPT[l], i, l2, OPT[l2], j);
                    nVal++; if (ref != mine) { badVal++; if (badVal < 5) printf("VAL MISMATCH cfg %d rho %d (%d,%d)x(%d,%d): ref %d mine %d\n", cfg, rho, l, i, l2, j, ref, mine); }
                    // norm: option with itself must give 5
                    if (it < 200) { int nr = 0; for (int q = 0; q < MRES; q++) nr += R[l][i].F[q] * R[l][i].Fp[q]; if (nr % 7 != 5) { badVal++; printf("NORM != 5\n"); }
                        int mn = my_val(GE, GO, C, l, OPT[l], i, l, OPT[l], i); if (mn != 5) { badVal++; if (badVal < 10) printf("MY NORM %d != 5 (cfg %d rho %d mode %d)\n", mn, cfg, rho, C.mode); } }
                }
                // vector filter vs scalar compat: one search level from random assignment
                for (int it = 0; it < 30; it++) {
                    int l = rng() % NL; if (!OPT[l].n) continue; int i = rng() % OPT[l].n;
                    vector<int> labs = {l}; vector<const OptList*> ol = {&OPT[l]};
                    int l2 = rng() % NL; if (l2 == l || !OPT[l2].n) continue; labs.push_back(l2); ol.push_back(&OPT[l2]);
                    if (l2 < l) { swap(labs[0], labs[1]); swap(ol[0], ol[1]); }
                    // scalar expected survivors of l2 given (l,i)
                    int p0 = P0L[l][l2]; int vNon = md(1 - p0), vAdj = md(-1 - p0); int shl = SHL[l][l2];
                    int e = OPT[l].E[i], fq = OPT[l].F[i]; long expect = 0;
                    for (int j = 0; j < OPT[l2].n; j++) {
                        int e2 = OPT[l2].E[j], f2 = OPT[l2].F[j]; if (e2 == e || f2 == fq) continue;
                        int c = shl + (GO.ea[e] == GO.ea[e2]) + (GO.ea[e] == GO.eb[e2]) + (GO.eb[e] == GO.ea[e2]) + (GO.eb[e] == GO.eb[e2])
                                    + (GO.fa[fq] == GO.fa[f2]) + (GO.fa[fq] == GO.fb[f2]) + (GO.fb[fq] == GO.fa[f2]) + (GO.fb[fq] == GO.fb[f2]);
                        int val = my_val(GE, GO, C, l, OPT[l], i, l2, OPT[l2], j);
                        if ((val == vNon && c <= 2) || (val == vAdj && c <= 1)) expect++;
                    }
                    // run filter: restrict label l to option i only, search on 2 labels; count via nodes is not direct -> use a one-label list
                    OptList one; one.push(OPT[l].E[i], OPT[l].F[i], OPT[l].X1[i], OPT[l].X2[i]);
                    vector<const OptList*> ol2 = (labs[0] == l) ? vector<const OptList*>{&one, &OPT[l2]} : vector<const OptList*>{&OPT[l2], &one};
                    SE.O = &GO; SE.E = &GE; SE.C = &C; SE.deg = false; SE.full = false; SE.sym = false; SE.cov = false; SE.P = 0; SE.nodelimit = 1L << 40;
                    // count solutions: number of feasible completions = expect (each surviving option of l2 is a solution).
                    // Search finds feasibility only; check feasible <=> expect > 0 and, via a forced order, the filtered count.
                    int res = SE.run(labs, ol2);
                    nFilt++;
                    if ((res == 1) != (expect > 0)) { badFilt++; if (badFilt < 5) printf("FILTER MISMATCH cfg %d: res %d expect %ld\n", cfg, res, expect); }
                    // exact survivor count: the first level filtered list of l2 when l (singleton) is assigned first
                    if (OPT[l2].n > 1 && res == 1) {
                        // singleton label is chosen first (domain 1 < n2) unless OPT[l2].n == 1; survivors are L[1].n of l2's local index
                        int loc2 = (labs[0] == l2) ? 0 : 1;
                        if (SE.L[1].n[loc2] != expect) { badFilt++; if (badFilt < 5) printf("FILTER COUNT MISMATCH cfg %d: %d vs %ld\n", cfg, SE.L[1].n[loc2], expect); }
                    }
                }
            }
        }
    }
    printf("selfcheck: configs %d, Pi contexts %ld, options %ld, list mismatches %ld, product checks %ld mismatches %ld, filter checks %ld mismatches %ld\n",
           cfg, nPi, nOpt, badList, nVal, badVal, nFilt, badFilt);
    return (badList || badVal || badFilt) ? 1 : 0;
}

int main(int argc, char** argv) {
    init_geometry(); init_simd(); init_qsol(); init_sym();
    if (argc < 3) { fprintf(stderr, "usage: radfast imp|prod|selfcheck [--leaves DAT] cfgfile [nodelimit]\n"); return 1; }
    string mode = argv[1];
    if (mode == "imp") return run_imp(argc, argv);
    if (mode == "prod") return run_prod(argc, argv);
    if (mode == "selfcheck") return run_selfcheck(argc, argv);
    if (mode == "setupbench") {   // time the setup stages per configuration
        FILE* f = fopen(argv[2], "r"); if (!f) return 1; char line[4096]; VI v; double T[5] = {0, 0, 0, 0, 0}; int n = 0;
        while (fgets(line, sizeof line, f)) { if (!parse_line(line, false, v)) continue; n++;
            double a = cpunow(); orb_valid = false; prep_orbit(GO, &v[0], &v[12]); double b = cpunow(); int st = setup_env(GO, GE, &v[24]); double c = cpunow();
            if (st) continue; build_tables(GO, GE); double d = cpunow(); build_raw(GO, GE, false); double e = cpunow();
            T[0] += b - a; T[1] += c - b; T[2] += d - c; T[3] += e - d; }
        printf("configs %d: us/config prep_orbit %.1f setup_env %.1f build_tables %.1f build_raw %.1f\n", n, T[0] / n * 1e6, T[1] / n * 1e6, T[2] / n * 1e6, T[3] / n * 1e6);
        return 0;
    }
    if (mode == "ocndump") {   // OCN masks in the format of r18 tools/ocn_check.py (independent local-graph check)
        FILE* f = fopen(argv[2], "r"); if (!f) return 1; char line[4096]; VI v; int nc = 0, maxc = argc > 3 ? atoi(argv[3]) : 1000000;
        while (fgets(line, sizeof line, f) && nc < maxc) { if (!parse_line(line, false, v)) continue; nc++;
            orb_valid = false; prep_orbit(GO, &v[0], &v[12]); if (setup_env(GO, GE, &v[24]) == 1) continue;
            printf("CFG 0 0"); for (int i = 0; i < 36; i++) printf(" %d", v[i]); printf("\n");
            for (int l = 0; l < NL; l++) for (int e = 0; e < GO.ne; e++) printf("%d %d %d %d %llu\n", LA[l], LB[l], GO.ea[e], GO.eb[e], (unsigned long long)ocn_allowed(GO, GE, l, e));
            printf("FPAIRS"); for (int q = 0; q < GO.nf; q++) printf(" %d,%d", GO.fa[q], GO.fb[q]); printf("\n"); }
        return 0;
    }
    if (mode == "dump") {   // print configurations as 36 ints (mu nu phi)
        bool leaves = false; int ai = 2;
        if (!strcmp(argv[ai], "--leaves")) { if (!load_data(argv[ai + 1])) return 1; leaves = true; ai += 2; }
        FILE* f = fopen(argv[ai], "r"); if (!f) return 1; char line[4096]; VI v;
        while (fgets(line, sizeof line, f)) { if (!parse_line(line, leaves, v)) continue; for (int i = 0; i < 36; i++) printf("%d ", v[i]); printf("\n"); }
        return 0;
    }
    fprintf(stderr, "unknown mode\n"); return 1;
}
