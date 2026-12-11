// fast22p.cpp : production build of fast22b (round 3: aligned arrays, no zero event rows, star fallback + ESCALATE).
// fast22b.cpp : fast decision engine for one g=36 line configuration (mu, nu, phi), rank-22 case.
// Same pipeline and the same constraint problem as r02 (../r02-engine/engine.cpp):
//   sign (Lemma 10.5) -> invert G_J0J0 (rank 22) -> disc non-square -> option tables (norm 5, zero filters, star-sum
//   relations) -> cheapest star (r02 rule) -> star CSP with degree constraints (deg mode) / plain CSP (subset mode).
// The pre-stages are copied from r02 verbatim (identical option tables). The search is new:
//   per chosen option o = (e,f) of label l, the value b_o^T H b_o' of an option o' = (e',f') of another label splits as
//   K(o,l') + a_o(e') + b_o(f') (mod 7), so the forward-checking test of 64 options is 2 byte-permutes + compares;
//   capacities (N_x, N_x', K) are folded into one forbidden-pair table per node; deg bookkeeping is vectorised.
// Usage:
//   ./fast22 pipe cfgfile [opts]        verdict per configuration (r02 bench pipeline: deg=1 disc=1 starmode=1)
//   ./fast22 sub  subfile [opts]        subset mode (deg=0): lines "x b mu nu phi | l1,l2,.."
//   options: deg=0/1 disc=0/1 lim=N mode=K (search strength flags, see SEARCH FLAGS)
// Production verdicts of pipe mode (one line per configuration, stdout line-buffered; cfgfile '-' = stdin):
//   SIGN | RANK | DISC     pre-search filters of the r02 pipeline (sign test; not rank 22; disc square)
//   EMPTY                  a label of some star has no option (proved infeasible); star = that star
//   INFEASIBLE             a star search refuted the configuration (proved); star = the refuting star. The stars are
//                          searched in r02 score order (first = r02's star); if the first one does not refute
//                          (star solution found, or node limit), the next ones are tried and the line ends with
//                          'tried P:o:nodes,...' (o = I refuted, F star solution found, L node limit, B bad input)
//   ESCALATE               no star refuted (every star F or L): the line carries 'tried ...' and 'cfg <38 ints>'
//                          (the input configuration) for the offline full search.
// No path prints INFEASIBLE without a refutation: engine_search returns 0 only when the search space is exhausted
// without a solution and without hitting the node limit (or when a label domain is empty / capacities cannot sum).
#include <immintrin.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <random>
#include <chrono>
#include <x86intrin.h>
#include <cmath>
#include <ctime>
using namespace std;
typedef uint8_t u8; typedef uint16_t u16; typedef uint32_t u32; typedef uint64_t u64;
static inline int md(int a) { a %= 7; return a < 0 ? a + 7 : a; }
static const int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
// ---------------------------------------------------------------- geometry (r02)
struct Pt { int l, s; };
static Pt pt(int p) { return {p / 2 + 1, p % 2}; }
static int pvalv(const Pt* a, int na, const Pt* b, int nb) {
    int s = 4;
    for (int i = 0; i < na; i++) for (int j = 0; j < nb; j++) if (a[i].l == b[j].l) s += 4 + 2 * ((a[i].s == 0 ? 1 : -1) * (b[j].s == 0 ? 1 : -1));
    return md(s);
}
static const int NL = 60;
static int LA[NL], LB[NL];
static int labid[12][12];
static u8 PV24[24][24];
static u8 CL[NL][32];
static u8 P0L[NL][NL];
static int SHL[NL][NL];
static void init_geometry() {
    Pt LW[24][2];
    for (int w = 0; w < 24; w++) { LW[w][0] = {0, w < 12 ? 0 : 1}; LW[w][1] = pt(w % 12); }
    for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) PV24[i][j] = pvalv(LW[i], 2, LW[j], 2);
    int n = 0;
    for (int a = 0; a < 12; a++) for (int b = a + 1; b < 12; b++) if (a / 2 != b / 2) { LA[n] = a; LB[n] = b; labid[a][b] = labid[b][a] = n; n++; }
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
// ---------------------------------------------------------------- AVX-512 helpers (r02)
typedef __m512i V;
static V TAB_MUL[7], TAB_NEG;
static inline V bc16(const u8* t) { return _mm512_broadcast_i32x4(_mm_loadu_si128((const __m128i*)t)); }
static void init_simd() {
    for (int k = 0; k < 7; k++) { u8 t[16] = {0}; for (int x = 0; x < 7; x++) t[x] = (k * x) % 7; TAB_MUL[k] = bc16(t); }
    u8 t[16] = {0}; for (int x = 0; x < 7; x++) t[x] = (7 - x) % 7; TAB_NEG = bc16(t);
}
static inline V addmod(V a, V b) { V y = _mm512_add_epi8(a, b); return _mm512_min_epu8(y, _mm512_sub_epi8(y, _mm512_set1_epi8(7))); }
static inline V red132(V x) {
    x = _mm512_min_epu8(x, _mm512_sub_epi8(x, _mm512_set1_epi8(112)));
    x = _mm512_min_epu8(x, _mm512_sub_epi8(x, _mm512_set1_epi8(56)));
    x = _mm512_min_epu8(x, _mm512_sub_epi8(x, _mm512_set1_epi8(28)));
    x = _mm512_min_epu8(x, _mm512_sub_epi8(x, _mm512_set1_epi8(14)));
    x = _mm512_min_epu8(x, _mm512_sub_epi8(x, _mm512_set1_epi8(7)));
    return x;
}
static inline u64 hor_or8(V v) { u64 x = _mm512_reduce_or_epi64(v); x |= x >> 32; x |= x >> 16; x |= x >> 8; return x & 0xFF; }
// ---------------------------------------------------------------- per pair-orbit data (mu, nu) (r02 + extra tables)
struct Orb {
    int mu[12], nu[12];
    int ne, nf;
    int ea[64], eb[64], fa[64], fb[64];
    int eidx[12][12], fidx[12][12];
    V vE1, vE2, vF1, vF2;
    vector<u64> PME, PMF;
    alignas(64) u8 EI[64][64]; alignas(64) u8 FI[64][64];
    alignas(64) u8 Gfix[24][32];
    // extra (new engine)
    alignas(64) u8 EPLO[64], EPHI[64], FPLO[64], FPHI[64];   // point masks of e-pairs / f-pairs (points 0-7, 8-11)
    u64 ERM[12], FCM[12];                                    // e-pairs (rows) containing S; f-pairs containing T
    alignas(64) u8 TEI[64][64], TFI[64][64];                 // ([|e^e'|==1] << 4) | ([e'==e] << 6)
};
static void prep_orbit(Orb& O, const int* mu, const int* nu) {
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
    O.PME.assign(4096, 0); O.PMF.assign(4096, 0);
    for (int m = 0; m < 4096; m++) {
        u64 x = 0, y = 0;
        for (int j = 0; j < O.ne; j++) if ((m >> O.ea[j] & 1) && (m >> O.eb[j] & 1)) x |= 1ULL << j;
        for (int j = 0; j < O.nf; j++) if ((m >> O.fa[j] & 1) && (m >> O.fb[j] & 1)) y |= 1ULL << j;
        O.PME[m] = x; O.PMF[m] = y;
    }
    memset(O.EI, 0, sizeof O.EI); memset(O.FI, 0, sizeof O.FI);
    for (int i = 0; i < O.ne; i++) for (int j = 0; j < O.ne; j++) O.EI[i][j] = (O.ea[i] == O.ea[j]) + (O.ea[i] == O.eb[j]) + (O.eb[i] == O.ea[j]) + (O.eb[i] == O.eb[j]);
    for (int i = 0; i < O.nf; i++) for (int j = 0; j < O.nf; j++) O.FI[i][j] = (O.fa[i] == O.fa[j]) + (O.fa[i] == O.fb[j]) + (O.fb[i] == O.fa[j]) + (O.fb[i] == O.fb[j]);
    memset(O.Gfix, 0, sizeof O.Gfix);
    for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) {
        int A = 0;
        if (i < 12 && j < 12 && mu[i] == j) A = 1;
        if (i >= 12 && j >= 12 && nu[i - 12] == j - 12) A = 1;
        O.Gfix[i][j] = (i == j) ? 5 : md(1 - 2 * A - PV24[i][j]);
    }
    memset(O.EPLO, 0, 64); memset(O.EPHI, 0, 64); memset(O.FPLO, 0, 64); memset(O.FPHI, 0, 64);
    for (int S = 0; S < 12; S++) { O.ERM[S] = 0; O.FCM[S] = 0; }
    for (int e = 0; e < O.ne; e++) for (int p : {O.ea[e], O.eb[e]}) { if (p < 8) O.EPLO[e] |= 1 << p; else O.EPHI[e] |= 1 << (p - 8); O.ERM[p] |= 1ULL << e; }
    for (int f = 0; f < O.nf; f++) for (int p : {O.fa[f], O.fb[f]}) { if (p < 8) O.FPLO[f] |= 1 << p; else O.FPHI[f] |= 1 << (p - 8); O.FCM[p] |= 1ULL << f; }
    memset(O.TEI, 0, sizeof O.TEI); memset(O.TFI, 0, sizeof O.TFI);
    for (int i = 0; i < O.ne; i++) for (int j = 0; j < O.ne; j++) O.TEI[i][j] = (O.EI[i][j] == 1 ? 0x10 : 0) | (i == j ? 0x40 : 0);
    for (int i = 0; i < O.nf; i++) for (int j = 0; j < O.nf; j++) O.TFI[i][j] = (O.FI[i][j] == 1 ? 0x10 : 0) | (i == j ? 0x40 : 0);
}
// ---------------------------------------------------------------- per-config state (r02)
struct Cfg {
    int phi[12], phinv[12];
    int Nx[12][12], Ny[12][12], Kt[12][12];
    alignas(64) u8 H[26][64];
    int det;
    alignas(64) u8 U[NL][64];
    int cHc[NL];
    alignas(64) u8 Txx[64][64], Txy[64][64], Tyx[64][64], Tyy[64][64];
    alignas(64) u8 dXX[64], dYY[64];
    u64 optm[NL][64];
    int nopt[NL];
};
static bool sign_valid(const Orb& O, Cfg& C) {
    const int* mu = O.mu; const int* nu = O.nu; const int* phi = C.phi; const int* phinv = C.phinv;
    for (int y = 0; y < 12; y++) for (int S = 0; S < 12; S++) {
        int nx, ny;
        if (S == y) nx = ny = 1 - (phi[S] == S);
        else { nx = 2 - (S == (y ^ 1)) - (mu[S] == y) - (phi[S] == y); ny = 2 - (S == (y ^ 1)) - (nu[S] == y) - (phinv[S] == y); }
        C.Nx[y][S] = nx; C.Ny[y][S] = ny;
        if (nx < 0 || ny < 0) return false;
    }
    for (int S = 0; S < 12; S++) for (int T = 0; T < 12; T++) {
        int kt = (phi[S] == T) ? 1 - (S == T) : 2 - (S == T) - (phi[mu[S]] == T) - (phi[S] == nu[T]);
        C.Kt[S][T] = kt; if (kt < 0) return false;
    }
    return true;
}
static bool invertG(const Orb& O, Cfg& C) {
    alignas(64) u8 M[22][64];
    static const int J0[22] = {1,2,3,4,5,6,7,8,9,10,11,13,14,15,16,17,18,19,20,21,22,23};
    int cross[24]; for (int i = 0; i < 24; i++) cross[i] = -1;
    for (int P = 0; P < 12; P++) { cross[P] = 12 + C.phi[P]; cross[12 + C.phi[P]] = P; }
    for (int i = 0; i < 22; i++) {
        int vi = J0[i]; memset(M[i], 0, 64);
        for (int j = 0; j < 22; j++) { int vj = J0[j]; int g = O.Gfix[vi][vj]; if (cross[vi] == vj) g = md(g - 2 + 0); M[i][j] = g; }
        M[i][22 + i] = 1;
    }
    int det = 1;
    for (int c = 0; c < 22; c++) {
        int pv = -1; for (int r = c; r < 22; r++) if (M[r][c]) { pv = r; break; }
        if (pv < 0) return false;
        if (pv != c) { alignas(64) u8 t[64]; memcpy(t, M[c], 64); memcpy(M[c], M[pv], 64); memcpy(M[pv], t, 64); det = md(-det); }
        int pivv = M[c][c]; det = det * pivv % 7;
        V rc = _mm512_load_si512(M[c]);
        rc = _mm512_shuffle_epi8(TAB_MUL[inv7[pivv]], rc); _mm512_store_si512(M[c], rc);
        for (int r = 0; r < 22; r++) if (r != c) {
            int f = M[r][c]; if (!f) continue;
            V rr = _mm512_load_si512(M[r]);
            V t = _mm512_shuffle_epi8(TAB_MUL[(7 - f) % 7], rc);
            _mm512_store_si512(M[r], addmod(rr, t));
        }
    }
    C.det = det;
    memset(C.H, 0, sizeof C.H);
    for (int i = 0; i < 22; i++) for (int j = 0; j < 22; j++) C.H[J0[i]][J0[j]] = M[i][22 + j];
    return true;
}
static void build_T(const Cfg& C, int rowSide, int colSide, const V& rb1, const V& rb2, int nrows, const int* ra, const int* rb, u8 (*T)[64]) {
    for (int r = 0; r < nrows; r++) {
        V a = _mm512_loadu_si512(&C.H[12 * rowSide + ra[r]][12 * colSide]);
        V b = _mm512_loadu_si512(&C.H[12 * rowSide + rb[r]][12 * colSide]);
        V R = addmod(a, b);
        V t = addmod(_mm512_permutexvar_epi8(rb1, R), _mm512_permutexvar_epi8(rb2, R));
        _mm512_store_si512(T[r], t);
    }
}
static void build_tables(const Orb& O, Cfg& C) {
    for (int l = 0; l < NL; l++) {
        V acc = _mm512_setzero_si512();
        for (int j = 0; j < 24; j++) {
            if (j == 0 || j == 12) continue; int cj = CL[l][j]; if (!cj) continue;
            V h = _mm512_load_si512(C.H[j]);
            acc = _mm512_add_epi8(acc, _mm512_shuffle_epi8(TAB_MUL[cj], h));
        }
        acc = red132(acc); _mm512_store_si512(C.U[l], acc);
        int s = 0; for (int w = 0; w < 24; w++) s += CL[l][w] * C.U[l][w]; C.cHc[l] = s % 7;
    }
    build_T(C, 0, 0, O.vE1, O.vE2, O.ne, O.ea, O.eb, C.Txx);
    build_T(C, 0, 1, O.vF1, O.vF2, O.ne, O.ea, O.eb, C.Txy);
    build_T(C, 1, 0, O.vE1, O.vE2, O.nf, O.fa, O.fb, C.Tyx);
    build_T(C, 1, 1, O.vF1, O.vF2, O.nf, O.fa, O.fb, C.Tyy);
    memset(C.dXX, 0, 64); memset(C.dYY, 0, 64);
    for (int e = 0; e < O.ne; e++) { int a = O.ea[e], b = O.eb[e]; C.dXX[e] = (C.H[a][a] + C.H[b][b] + 2 * C.H[a][b]) % 7; }
    for (int f = 0; f < O.nf; f++) { int a = O.fa[f], b = O.fb[f]; C.dYY[f] = (C.H[12 + a][12 + a] + C.H[12 + b][12 + b] + 2 * C.H[12 + a][12 + b]) % 7; }
}
static int XNORM = 0;    // TEST ONLY: bitmask of extra accepted norm residues (validation of the search on feasible stars)
static long gen_options(const Orb& O, Cfg& C, int& relfail) {
    u64 KM[64];
    int kz[12];
    for (int S = 0; S < 12; S++) { int m = 0; for (int T = 0; T < 12; T++) if (C.Kt[S][T]) m |= 1 << T; kz[S] = m; }
    for (int e = 0; e < O.ne; e++) KM[e] = O.PMF[kz[O.ea[e]] & kz[O.eb[e]]];
    int nxz[12], nyz[12];
    for (int y = 0; y < 12; y++) { int a = 0, b = 0; for (int S = 0; S < 12; S++) { if (C.Nx[y][S]) a |= 1 << S; if (C.Ny[y][S]) b |= 1 << S; } nxz[y] = a; nyz[y] = b; }
    long tot = 0; relfail = 0;
    alignas(64) u8 tmp[64];
    for (int l = 0; l < NL; l++) {
        int Pp = LA[l], Q = LB[l];
        int sx = 0, sy = 0; for (int w = 0; w < 12; w++) { sx += CL[l][w]; sy += CL[l][12 + w]; }
        memset(C.optm[l], 0, sizeof C.optm[l]); C.nopt[l] = 0;
        if (sx % 7 != 4 || sy % 7 != 4) { relfail++; continue; }
        u64 eAll = O.PME[nxz[Pp] & nxz[Q]], fAll = O.PMF[nyz[Pp] & nyz[Q]];
        alignas(64) u8 ux[64], uy[64]; memcpy(ux, C.U[l], 12); memset(ux + 12, 0, 52); memcpy(uy, C.U[l] + 12, 12); memset(uy + 12, 0, 52);
        V vux = _mm512_load_si512(ux), vuy = _mm512_load_si512(uy);
        V eps = addmod(_mm512_permutexvar_epi8(O.vE1, vux), _mm512_permutexvar_epi8(O.vE2, vux));
        V phi = addmod(_mm512_permutexvar_epi8(O.vF1, vuy), _mm512_permutexvar_epi8(O.vF2, vuy));
        V fx = _mm512_shuffle_epi8(TAB_MUL[4], addmod(_mm512_load_si512(C.dXX), _mm512_shuffle_epi8(TAB_NEG, eps)));
        V fy = _mm512_shuffle_epi8(TAB_MUL[4], addmod(_mm512_load_si512(C.dYY), _mm512_shuffle_epi8(TAB_NEG, phi)));
        _mm512_store_si512(tmp, fx);
        int cHc = C.cHc[l];
        long cnt = 0;
        for (u64 em = eAll; em; em &= em - 1) {
            int e = __builtin_ctzll(em);
            int k = md(5 - cHc - tmp[e]);
            V s = _mm512_add_epi8(_mm512_load_si512(C.Txy[e]), fy);
            u64 m = _mm512_cmpeq_epi8_mask(s, _mm512_set1_epi8(k)) | _mm512_cmpeq_epi8_mask(s, _mm512_set1_epi8(k + 7));
            if (XNORM > 0) for (int nr = 0; nr < 7; nr++) if (XNORM >> nr & 1) { int k2 = md(nr - cHc - tmp[e]); m |= _mm512_cmpeq_epi8_mask(s, _mm512_set1_epi8(k2)) | _mm512_cmpeq_epi8_mask(s, _mm512_set1_epi8(k2 + 7)); }
            m &= fAll & KM[e];
            C.optm[l][e] = m; cnt += __builtin_popcountll(m);
        }
        C.nopt[l] = cnt; tot += cnt;
    }
    return tot;
}
// ---------------------------------------------------------------- OCN filter (optional, stronger than r02)
// For outer u with label {a,b} and option (e,f), the number of OUTER common neighbours with every h in N[L]\L is
//   h = point R      : (R in lab ? 1 : 2) - [R' in lab] - [R in e] - [R in f]
//   h = (x;S)        : (S in e ? 1 : 2)   - [S in lab]  - [mu S in e]  - [phi S in f]
//   h = (x';T)       : (T in f ? 1 : 2)   - [T in lab]  - [nu T in f]  - [phi^-1 T in e]
// and must be >= 0. For fixed (label, e) this is "f avoids a set FP of points"; returns the allowed f-pairs.
static u64 ocn_allowed(const Orb& O, const Cfg& C, int l, int e) {
    int a = LA[l], b = LB[l]; int lab = (1 << a) | (1 << b); int em = (1 << O.ea[e]) | (1 << O.eb[e]);
    int FP = 0;
    for (int R = 0; R < 12; R++) {
        int base = ((lab >> R & 1) ? 1 : 2) - (lab >> (R ^ 1) & 1) - (em >> R & 1);
        if (base == 0) FP |= 1 << R;
    }
    for (int S = 0; S < 12; S++) {
        int base = ((em >> S & 1) ? 1 : 2) - (lab >> S & 1) - (em >> O.mu[S] & 1);
        if (base == 0) FP |= 1 << C.phi[S];
    }
    for (int T = 0; T < 12; T++) {
        int c = (lab >> T & 1) + (em >> C.phinv[T] & 1);
        if (c >= 2) FP |= (1 << T) | (1 << O.nu[T]);
    }
    return O.PMF[(~FP) & 0xFFF];
}
// ================================================================ SEARCH ENGINE
// Constraint problem (identical to r02 star_search): variables = labels of the chosen set; domain of a label = its
// options (deg mode: minus options with P in e and P in f); for two labels, options are compatible iff
// e != e', f != f', and the value b_o^T H b_o' is the non-adjacent value (c <= 2) or the adjacent value (c <= 1);
// deg mode adds: every label gets exactly one neighbour in the star (adjacent label or (x;P)/(x';P)), capacities
// N_x(P,.), N_x'(P,.), K(.,.).  Optional sound extras (flags): 8 = OCN option filter, 16 = OCN2 adjacency filter.
//
// Implementation. An option is three bytes (E, F, KP = label | state<<4; state 0..9 = partner label, 14 = no partner
// and d0 = 1, 15 = no partner and d0 = 0). All unassigned labels of a node live in one array (segments in label order).
// For a chosen option o of label l the product value with o' = (e',f') of label l' is K(o,l') + a_o(e') + b_o(f'),
// so one test of 64 options is: sum = TA[e'] + TB[f'] (two byte permutes; TA/TB also carry [e' meets e], [e' = e or
// row dead], [f' meets f], [f' = f or column dead]), then non: ((sum & FN) | s7) == kn, adj: ((sum & FA) | s7+2) == kn
// (kn per label by a permute; ka = kn + 5 for every label pair).
static long STAT[10][16];
static int SELFTEST = 0; static long ST_children, ST_childbad, ST_probes, ST_probebad;   // self-test of the fast paths
#ifdef PHASES
static double PHA[12]; static long PHN[12]; static u64 PHT;
#define PH0() (PHT = __rdtsc())
#define PH(k) do { u64 _t = __rdtsc(); PHA[k] += _t - PHT; PHN[k]++; PHT = _t; } while (0)
#else
#define PH0() ((void)0)
#define PH(k) ((void)0)
#endif
static const int MAXT = ((10 * 3600 + 256 + 63) / 64) * 64;   // multiple of 64: option arrays start on cache lines
static const int NCHM = ((MAXT / 64 + 2 + 7) / 8) * 8;   // multiple of 8: per-depth u64 pools stay 64-byte aligned
// fused filter+compact sweep over the chunks of a depth-1 node (all pointers restrict: no reloads after stores)
template <bool OCNF, bool MANY>
static inline int fused_sweep(const u8* __restrict sE, const u8* __restrict sF, const u8* __restrict sKP,
                              u8* __restrict tE, u8* __restrict tF, u8* __restrict tKP,
                              const u64* __restrict VALIDp, const u64* __restrict S15p, const u64* __restrict kpart,
                              u64* __restrict Mp, u64* __restrict Wp,
                              const u64* __restrict es0, const u64* __restrict ft0, const u64* __restrict es1, const u64* __restrict ft1,
                              const u64* __restrict es2, const u64* __restrict ft2, const u64* __restrict es3, const u64* __restrict ft3,
                              const int nch, const V TA, const V TB, const V KN, const u64 amask,
                              const V ocnR, const V ocnC, const V ocnL, const V vbl) {
    const V v7 = _mm512_set1_epi8(7), v15 = _mm512_set1_epi8(15), v2 = _mm512_set1_epi8(2);
    const V FN = _mm512_set1_epi8((char)0xE0), FA = _mm512_set1_epi8((char)0xF0), x0f = _mm512_set1_epi8(0x0F);
    int w = 0;
    for (int c = 0; c < nch; c++) {
        Wp[c] = w;
        const u64 valid = VALIDp[c];
        const int b0 = c << 6;
        const V ev = _mm512_maskz_loadu_epi8(valid, sE + b0), fv = _mm512_maskz_loadu_epi8(valid, sF + b0);
        V kv = _mm512_maskz_loadu_epi8(valid, sKP + b0);
        const V sum = _mm512_add_epi8(_mm512_permutexvar_epi8(ev, TA), _mm512_permutexvar_epi8(fv, TB));
        V s7 = _mm512_and_si512(sum, v15); s7 = _mm512_min_epu8(s7, _mm512_sub_epi8(s7, v7));
        V s7p = _mm512_add_epi8(s7, v2); s7p = _mm512_min_epu8(s7p, _mm512_sub_epi8(s7p, v7));
        const V knv = _mm512_permutexvar_epi8(kv, KN);
        const V un = _mm512_ternarylogic_epi32(sum, FN, s7, 0xEA);
        const V ua = _mm512_ternarylogic_epi32(sum, FA, s7p, 0xEA);
        u64 kill = 0;   // K(S,T) events (only with kc=1; MANY <=> at least one event)
        if (MANY) kill = (es0[c] & ft0[c]) | (es1[c] & ft1[c]) | (es2[c] & ft2[c]) | (es3[c] & ft3[c]);
        const u64 vN = valid & ~(kpart[c * 10] | kill);
        const u64 vA = valid & S15p[c] & amask & ~kill;
        const __mmask64 mN = _mm512_mask_cmpeq_epi8_mask(vN, un, knv);
        __mmask64 mA = _mm512_mask_cmpeq_epi8_mask(vA, ua, knv);
        if (OCNF) mA &= ~(_mm512_bitshuffle_epi64_mask(ocnR, ev) | _mm512_bitshuffle_epi64_mask(ocnC, fv) | _mm512_bitshuffle_epi64_mask(ocnL, kv));
        const __mmask64 m = mN | mA;
        Mp[c] = m;
        kv = _mm512_mask_blend_epi8(mA, kv, _mm512_or_si512(_mm512_and_si512(kv, x0f), vbl));
        _mm512_storeu_si512(tE + w, _mm512_maskz_compress_epi8(m, ev));
        _mm512_storeu_si512(tF + w, _mm512_maskz_compress_epi8(m, fv));
        _mm512_storeu_si512(tKP + w, _mm512_maskz_compress_epi8(m, kv));
        w += __builtin_popcountll(m);
    }
    Wp[nch] = w; Mp[nch] = 0;
    return w;
}
// masks-only sweep over a depth-1 node: survivors M[c] and adjacency survivors MA[c] of one option
template <bool OCNF>
static inline void mask_sweep(const u8* __restrict sE, const u8* __restrict sF, const u8* __restrict sKP,
                              const u64* __restrict VALIDp, const u64* __restrict S15p, const u64* __restrict kpart,
                              u64* __restrict Mo, u64* __restrict MAo, const int nch, const V TA, const V TB, const V KN, const u64 amask,
                              const V ocnR, const V ocnC, const V ocnL) {
    const V v7 = _mm512_set1_epi8(7), v15 = _mm512_set1_epi8(15), v2 = _mm512_set1_epi8(2);
    const V FN = _mm512_set1_epi8((char)0xE0), FA = _mm512_set1_epi8((char)0xF0);
    for (int c = 0; c < nch; c++) {
        const u64 valid = VALIDp[c];
        const int b0 = c << 6;
        const V ev = _mm512_maskz_loadu_epi8(valid, sE + b0), fv = _mm512_maskz_loadu_epi8(valid, sF + b0), kv = _mm512_maskz_loadu_epi8(valid, sKP + b0);
        const V sum = _mm512_add_epi8(_mm512_permutexvar_epi8(ev, TA), _mm512_permutexvar_epi8(fv, TB));
        V s7 = _mm512_and_si512(sum, v15); s7 = _mm512_min_epu8(s7, _mm512_sub_epi8(s7, v7));
        V s7p = _mm512_add_epi8(s7, v2); s7p = _mm512_min_epu8(s7p, _mm512_sub_epi8(s7p, v7));
        const V knv = _mm512_permutexvar_epi8(kv, KN);
        const V un = _mm512_ternarylogic_epi32(sum, FN, s7, 0xEA);
        const V ua = _mm512_ternarylogic_epi32(sum, FA, s7p, 0xEA);
        const __mmask64 mN = _mm512_mask_cmpeq_epi8_mask(valid & ~kpart[c * 10], un, knv);
        __mmask64 mA = _mm512_mask_cmpeq_epi8_mask(valid & S15p[c] & amask, ua, knv);
        if (OCNF) mA &= ~(_mm512_bitshuffle_epi64_mask(ocnR, ev) | _mm512_bitshuffle_epi64_mask(ocnC, fv) | _mm512_bitshuffle_epi64_mask(ocnL, kv));
        Mo[c] = mN | mA; MAo[c] = mA;
    }
}
struct Engine {
    const Orb* O; const Cfg* C;
    bool deg; int flags; int dchk; bool relax; bool fuse; bool pairmode = false; long nodelimit; long nodes; bool limit; int P, nl;
    long nrelax, nrelaxfail;
    int lab[10], qpt[10]; u32 QMASK;
    alignas(64) u8 A5[10][64], B5[10][64];
    alignas(16) u8 UE5T[64][16], UF5T[64][16];
    alignas(16) u8 BN[10][16], FNt[10][16], FAt[10][16];
    u8 capE[12], capF[12], kc[144];
    u16 ZB0[10][64], ZB1[10][64], ZS0[10][64], ZS1[10][64], ZC1[10][64], ZC2[10][64];
    u16 FPT[64], FPHI[64], FNU[64], EPT[64];
    int asgE[10], asgF[10];
    struct Lvl {
        int nt, nch; int seg[10], n[10];
        u8 *E, *F, *KP;
        int asg, open;
        int nslot, slotlab[10];
        int bpos[11];
        u64* SEG; u64* VALID; u64* S15; u64* SP; u64* M; u64* MA; u64* W;
    };
    Lvl L[12]; vector<u8> pool; vector<u64> pool64;
    u8 *E2b, *F2b, *KP2b;    // spare level-2 arrays (second child of a pair)
    void alloc() {
        if (!pool.empty()) return;
        pool.assign((size_t)13 * 3 * MAXT + 256, 0);
        u8* base = (u8*)(((uintptr_t)pool.data() + 63) & ~(uintptr_t)63);
        const int PER = NCHM * (16 + 1 + 1 + 10 + 1 + 1 + 1);
        pool64.assign((size_t)12 * PER + 16, 0);
        u64* b64 = (u64*)(((uintptr_t)pool64.data() + 63) & ~(uintptr_t)63);
        for (int d = 0; d < 12; d++) {
            L[d].E = base + (size_t)(d * 3 + 0) * MAXT; L[d].F = base + (size_t)(d * 3 + 1) * MAXT; L[d].KP = base + (size_t)(d * 3 + 2) * MAXT;
            u64* q = b64 + (size_t)d * PER;
            L[d].SEG = q; q += (size_t)NCHM * 16; L[d].VALID = q; q += NCHM; L[d].S15 = q; q += NCHM; L[d].SP = q; q += (size_t)NCHM * 10; L[d].M = q; q += NCHM; L[d].MA = q; q += NCHM; L[d].W = q;
        }
        E2b = base + (size_t)36 * MAXT; F2b = base + (size_t)37 * MAXT; KP2b = base + (size_t)38 * MAXT;
        pM2.assign(2 * NCHM + 8, 0); pW2.assign(2 * NCHM + 8, 0);
        ESm.assign(13 * NCHM, 0); FTm.assign(13 * NCHM, 0); zrow.assign(10 * NCHM + 16, 0);   // row 12 stays zero
        cachePool.assign((size_t)MAXT * 144 + 128, 0);
        u8* cb = (u8*)(((uintptr_t)cachePool.data() + 63) & ~(uintptr_t)63);
        TAC = cb; TBC = cb + (size_t)MAXT * 64; KNC = cb + (size_t)MAXT * 128;
    }
    vector<u64> zrow;   // all-zero partner masks (option without partner)
    bool refok = false; int refnt = 0, refn[10], refseg[10]; vector<u8> refE = vector<u8>(MAXT), refF = vector<u8>(MAXT), refK = vector<u8>(MAXT);
    vector<u8> cachePool; u8* TAC = nullptr; u8* TBC = nullptr; u8* KNC = nullptr;
    u16 ROWB[10][64]; u64 ROWM[10][64];   // root index of option (k,e,f) = ROWB[k][e] + popcount(ROWM[k][e] & bits below f)
    bool usecache = true;
    inline int ridx(int k, int e, int f) const { return ROWB[k][e] + __builtin_popcountll(ROWM[k][e] & _bzhi_u64(~0ULL, f)); }
    inline void cached_tables(int k, int e, int f, V& TA, V& TB, V& KN) const {
        if (!usecache) { make_tables(k, e, f, TA, TB, KN); return; }
        const int i = ridx(k, e, f);
        TA = _mm512_load_si512(TAC + (size_t)i * 64); TB = _mm512_load_si512(TBC + (size_t)i * 64);
        KN = _mm512_broadcast_i32x4(_mm_load_si128((const __m128i*)(KNC + (size_t)i * 16)));
    }
    inline void prefetch_tables(int k, int e, int f) const {
        if (!usecache) return;
        const int i = ridx(k, e, f);
        _mm_prefetch((const char*)(TAC + (size_t)i * 64), _MM_HINT_T0); _mm_prefetch((const char*)(TBC + (size_t)i * 64), _MM_HINT_T0); _mm_prefetch((const char*)(KNC + (size_t)i * 16), _MM_HINT_T0);
    }
    void build_cache(const Lvl& s0) {
        for (int k = 0; k < nl; k++) for (int e = 0; e < 64; e++) { ROWB[k][e] = 0; ROWM[k][e] = 0; }
        for (int i = 0; i < s0.nt; i++) {
            const int k = s0.KP[i] & 15, e = s0.E[i], f = s0.F[i];
            if (!ROWM[k][e]) ROWB[k][e] = (u16)i;
            ROWM[k][e] |= 1ULL << f;
            V TA, TB, KN; make_tables(k, e, f, TA, TB, KN);
            _mm512_store_si512(TAC + (size_t)i * 64, TA); _mm512_store_si512(TBC + (size_t)i * 64, TB);
            _mm_store_si128((__m128i*)(KNC + (size_t)i * 16), _mm512_castsi512_si128(KN));
        }
    }
    vector<u64> pM2, pW2;   // per-chunk survivor masks / output positions of the second child of a pair
    vector<u64> ESm, FTm;   // depth-1 node: ESm[S*NCHM + c] = lanes of chunk c with S in e'; FTm likewise for f'; S = 12: zero row
    u64 RMT[2][64], CMT[2][64];   // rows / cols meeting a point set: T[0][Z & 63] | T[1][Z >> 6]
    int bc1[11]; u64 bm1[11];     // depth-1 node: chunk index and bit mask of each slot boundary
    static inline u64 rmask(int lo, int hi) { return _bzhi_u64(~0ULL, hi) & ~_bzhi_u64(~0ULL, lo); }   // bits [lo,hi)
    static inline void set_seg(u64* SEG, int j, int s0, int e0) {
        int c0 = s0 >> 6, c1 = (e0 - 1) >> 6;
        if (c0 == c1) { SEG[c0 * 16 + j] = rmask(s0 & 63, ((e0 - 1) & 63) + 1); return; }
        SEG[c0 * 16 + j] = rmask(s0 & 63, 64);
        for (int c = c0 + 1; c < c1; c++) SEG[c * 16 + j] = ~0ULL;
        SEG[c1 * 16 + j] = rmask(0, ((e0 - 1) & 63) + 1);
    }
    // value tables of option (e,f) of label k (k = index in lab[])
    inline void make_tables(int k, int e, int f, V& TA, V& TB, V& KN) const {
        const V v7 = _mm512_set1_epi8(7);
        V tA = _mm512_add_epi8(_mm512_load_si512(C->Txx[e]), _mm512_load_si512(C->Tyx[f]));
        tA = _mm512_min_epu8(tA, _mm512_sub_epi8(tA, v7));
        TA = _mm512_or_si512(addmod(_mm512_shuffle_epi8(TAB_MUL[4], tA), _mm512_load_si512(A5[k])), _mm512_load_si512(O->TEI[e]));
        V tB = _mm512_add_epi8(_mm512_load_si512(C->Txy[e]), _mm512_load_si512(C->Tyy[f]));
        tB = _mm512_min_epu8(tB, _mm512_sub_epi8(tB, v7));
        TB = _mm512_or_si512(addmod(_mm512_shuffle_epi8(TAB_MUL[4], tB), _mm512_load_si512(B5[k])), _mm512_load_si512(O->TFI[f]));
        const __m128i k14 = _mm_set1_epi8(14);
        __m128i u = _mm_add_epi8(_mm_load_si128((const __m128i*)UE5T[e]), _mm_load_si128((const __m128i*)UF5T[f]));
        __m128i kn = _mm_sub_epi8(_mm_add_epi8(_mm_load_si128((const __m128i*)BN[k]), k14), u);
        kn = _mm_min_epu8(kn, _mm_sub_epi8(kn, k14)); kn = _mm_min_epu8(kn, _mm_sub_epi8(kn, _mm_set1_epi8(7)));
        KN = _mm512_broadcast_i32x4(kn);
    }
    // OCN2: saturated vertices (outer-common-neighbour count 0) of option (e,f) of label k
    inline void ocn2_sets(int k, int e, int f, u32& zr, u32& zx, u32& zy) const {
        u32 fp = FPT[f], fph = FPHI[f], fnu = FNU[f];
        zr = ((ZB1[k][e] & fp) | (ZB0[k][e] & ~fp)) & 0xFFF;
        zx = ((ZS1[k][e] & fph) | (ZS0[k][e] & ~fph)) & 0xFFF;
        zy = ((fp & ZC1[k][e]) | (~fp & ((ZC2[k][e] & ~fnu) | (ZC1[k][e] & fnu)))) & 0xFFF;
    }
    inline bool ocn2_rev_bad(int k, int e, int f, int p) const {   // option (k,e,f) adjacent to assigned label p
        u32 zr, zx, zy; ocn2_sets(k, e, f, zr, zx, zy);
        return (zr >> qpt[p] & 1) || (zx & EPT[asgE[p]]) || (zy & FPT[asgF[p]]);
    }
    inline u64 rows_meeting(u32 pts) const { return RMT[0][pts & 63] | RMT[1][(pts >> 6) & 63]; }
    inline u64 cols_meeting(u32 pts) const { return CMT[0][pts & 63] | CMT[1][(pts >> 6) & 63]; }
    bool usekc = false;  // K(S,T) capacities: redundant inside a star (every pair of star labels shares P, so an option using
                         // an exhausted (S,T) meets an assigned option in an X_x and an X_x' point: c = 3 > 2, already
                         // excluded). Exact mode with kc=0 reproduces r02's node counts. Switch: kc=1.
    inline void apply_caps(int ea, int eb, int fa, int fb, u64& RK, u64& CK, int& nev, int* evS, int* evT) {
        int z;
        z = (--capE[ea] == 0); RK |= O->ERM[ea] & (0 - (u64)z);
        z = (--capE[eb] == 0); RK |= O->ERM[eb] & (0 - (u64)z);
        z = (--capF[fa] == 0); CK |= O->FCM[fa] & (0 - (u64)z);
        z = (--capF[fb] == 0); CK |= O->FCM[fb] & (0 - (u64)z);
        if (!usekc) return;
        z = (--kc[ea * 12 + fa] == 0); evS[nev] = ea; evT[nev] = fa; nev += z;
        z = (--kc[ea * 12 + fb] == 0); evS[nev] = ea; evT[nev] = fb; nev += z;
        z = (--kc[eb * 12 + fa] == 0); evS[nev] = eb; evT[nev] = fa; nev += z;
        z = (--kc[eb * 12 + fb] == 0); evS[nev] = eb; evT[nev] = fb; nev += z;
    }
    inline void undo(int e, int f) {
        const int ea = O->ea[e], eb = O->eb[e], fa = O->fa[f], fb = O->fb[f];
        capE[ea]++; capE[eb]++; capF[fa]++; capF[fb]++;
        if (!usekc) return;
        kc[ea * 12 + fa]++; kc[ea * 12 + fb]++; kc[eb * 12 + fa]++; kc[eb * 12 + fb]++;
    }
    // ---------------------------------------------------------------- exact child (generic)
    template <bool DEG, bool WIDE, bool PROBE>
    bool child(int d, int bl, int e, int f, int kp) {
        Lvl& s = L[d]; Lvl& t = L[d + 1];
        const int ea = O->ea[e], eb = O->eb[e], fa = O->fa[f], fb = O->fb[f];
        const int st = kp >> 4;
        int nev = 0, evS[4], evT[4];
        u64 RK = 0, CK = 0, amask = ~0ULL;
        if (DEG) { apply_caps(ea, eb, fa, fb, RK, CK, nev, evS, evT); amask = (st == 15) ? ~0ULL : 0ULL; }
        const bool ocn2 = DEG && (flags & 16);
        u32 zr = 0, zx = 0, zy = 0;
        if (ocn2) {
            ocn2_sets(bl, e, f, zr, zx, zy);
            if (st < 10 && ((zr >> qpt[st] & 1) || (zx & EPT[asgE[st]]) || (zy & FPT[asgF[st]]))) { STAT[3][d < 15 ? d : 15]++; return false; }
        }
        const V v7 = _mm512_set1_epi8(7), v15 = _mm512_set1_epi8(15), v2 = _mm512_set1_epi8(2);
        V TA, TB, KN; cached_tables(bl, e, f, TA, TB, KN);
        if (DEG) { const V x40 = _mm512_set1_epi8(0x40); TA = _mm512_mask_mov_epi8(TA, RK, _mm512_or_si512(TA, x40)); TB = _mm512_mask_mov_epi8(TB, CK, _mm512_or_si512(TB, x40)); }
        V FN = _mm512_set1_epi8((char)0xE0), FA = _mm512_set1_epi8((char)0xF0);
        if (!DEG) { FN = _mm512_broadcast_i32x4(_mm_load_si128((const __m128i*)FNt[bl])); FA = _mm512_broadcast_i32x4(_mm_load_si128((const __m128i*)FAt[bl])); }
        V evR[4], evC[4];
        for (int j = 0; j < nev; j++) { evR[j] = _mm512_set1_epi64((long long)O->ERM[evS[j]]); evC[j] = _mm512_set1_epi64((long long)O->FCM[evT[j]]); }
        V ocnR = _mm512_setzero_si512(), ocnC = ocnR, ocnL = ocnR;
        const bool ocnf = ocn2 && amask;
        if (ocnf) { ocnR = _mm512_set1_epi64((long long)rows_meeting(zx)); ocnC = _mm512_set1_epi64((long long)cols_meeting(zy)); u64 lz = _pext_u32(zr, QMASK); ocnL = _mm512_set1_epi64((long long)(lz | lz << 16 | lz << 32 | lz << 48)); }
        const u64* kpart = (DEG && st < 10) ? s.SP + st : nullptr;
        u64 nonempty = 0;
        const int nch = s.nch;
        u64* M = s.M; u64* MA = s.MA;
        for (int c = 0; c < nch; c++) {
            u64 valid = s.VALID[c];
            if (!valid) { M[c] = 0; MA[c] = 0; continue; }
            const int b0 = c << 6;
            V ev = _mm512_maskz_loadu_epi8(valid, s.E + b0), fv = _mm512_maskz_loadu_epi8(valid, s.F + b0), kv = _mm512_maskz_loadu_epi8(valid, s.KP + b0);
            V sum = _mm512_add_epi8(_mm512_permutexvar_epi8(ev, TA), _mm512_permutexvar_epi8(fv, TB));
            V s7 = _mm512_and_si512(sum, v15); s7 = _mm512_min_epu8(s7, _mm512_sub_epi8(s7, v7));
            V s7p = _mm512_add_epi8(s7, v2); s7p = _mm512_min_epu8(s7p, _mm512_sub_epi8(s7p, v7));
            V knv = _mm512_permutexvar_epi8(kv, KN);
            V fnv = FN, fav = FA;
            if (!DEG) { fnv = _mm512_permutexvar_epi8(kv, FN); fav = _mm512_permutexvar_epi8(kv, FA); }
            V un = _mm512_ternarylogic_epi32(sum, fnv, s7, 0xEA);
            V ua = _mm512_ternarylogic_epi32(sum, fav, s7p, 0xEA);
            u64 vN = valid, vA = valid;
            if (DEG) { if (kpart) vN &= ~kpart[c * 10]; vA &= s.S15[c] & amask; }
            __mmask64 mN = _mm512_mask_cmpeq_epi8_mask(vN, un, knv);
            __mmask64 mA = _mm512_mask_cmpeq_epi8_mask(vA, ua, knv);
            if (DEG) for (int j = 0; j < nev; j++) { __mmask64 kill = _mm512_bitshuffle_epi64_mask(evR[j], ev) & _mm512_bitshuffle_epi64_mask(evC[j], fv); mN &= ~kill; mA &= ~kill; }
            if (ocnf && mA) mA &= ~(_mm512_bitshuffle_epi64_mask(ocnR, ev) | _mm512_bitshuffle_epi64_mask(ocnC, fv) | _mm512_bitshuffle_epi64_mask(ocnL, kv));
            u64 m = mN | mA; M[c] = m; MA[c] = mA;
            V bm = _mm512_set1_epi64((long long)m);
            nonempty |= _mm512_test_epi64_mask(bm, _mm512_load_si512(s.SEG + c * 16));
            if (WIDE) nonempty |= (u64)_mm512_test_epi64_mask(bm, _mm512_load_si512(s.SEG + c * 16 + 8)) << 8;
        }
        const u64 allslots = (1ULL << s.nslot) - 1;
        if (nonempty != allslots) { STAT[0][d < 15 ? d : 15]++; return false; }
        if (PROBE) return true;
        if (DEG) { asgE[bl] = e; asgF[bl] = f; }
        V cntLo = _mm512_setzero_si512(), cntHi = cntLo;
        const V vbl = _mm512_set1_epi8((char)(bl << 4)), x0f = _mm512_set1_epi8(0x0F);
        int w = 0;
        for (int c = 0; c < nch; c++) {
            u64 m = M[c]; if (!m) continue;
            const int b0 = c << 6;
            V bm = _mm512_set1_epi64((long long)m);
            cntLo = _mm512_add_epi64(cntLo, _mm512_popcnt_epi64(_mm512_and_si512(bm, _mm512_load_si512(s.SEG + c * 16))));
            if (WIDE) cntHi = _mm512_add_epi64(cntHi, _mm512_popcnt_epi64(_mm512_and_si512(bm, _mm512_load_si512(s.SEG + c * 16 + 8))));
            V ev = _mm512_loadu_si512(s.E + b0), fv = _mm512_loadu_si512(s.F + b0), kv = _mm512_loadu_si512(s.KP + b0);
            if (DEG) kv = _mm512_mask_blend_epi8(MA[c], kv, _mm512_or_si512(_mm512_and_si512(kv, x0f), vbl));
            _mm512_storeu_si512(t.E + w, _mm512_maskz_compress_epi8(m, ev));
            _mm512_storeu_si512(t.F + w, _mm512_maskz_compress_epi8(m, fv));
            _mm512_storeu_si512(t.KP + w, _mm512_maskz_compress_epi8(m, kv));
            w += __builtin_popcountll(m);
        }
        alignas(64) u64 cnt[16]; _mm512_store_si512(cnt, cntLo); _mm512_store_si512(cnt + 8, cntHi);
        t.asg = s.asg | (1 << bl);
        t.open = s.open; if (DEG) { if (st < 10) t.open &= ~(1 << st); if (st == 15) t.open |= 1 << bl; }
        for (int k = 0; k < nl; k++) t.n[k] = 0;
        for (int j = 0; j < s.nslot; j++) t.n[s.slotlab[j]] = (int)cnt[j];
        int tot = 0; for (int k = 0; k < nl; k++) { t.seg[k] = tot; tot += t.n[k]; }
        t.nt = w; t.nch = (w + 63) >> 6;
        if (!DEG) return true;
        int un = nl - __builtin_popcount(t.asg), z = __builtin_popcount(t.open);
        if (un == 0) return z == 0;
        if (d >= dchk) return deg_checks(t, w, un, z, d);
        return true;
    }
    // r02 degree / coverage checks on a complete level
    bool deg_checks(Lvl& t, int w, int un, int z, int d) {
        if (z > un) { STAT[2][d < 15 ? d : 15]++; return false; }
        const V eplo = _mm512_load_si512(O->EPLO), ephi = _mm512_load_si512(O->EPHI), fplo = _mm512_load_si512(O->FPLO), fphi = _mm512_load_si512(O->FPHI);
        const V vxf0 = _mm512_set1_epi8((char)0xF0);
        V elo = _mm512_setzero_si512(), ehi = elo, flo = elo, fhi = elo; u32 orAdj = 0;
        for (int i = 0; i < w; i += 64) {
            __mmask64 valid = (w - i >= 64) ? ~0ULL : ((1ULL << (w - i)) - 1);
            V ev = _mm512_maskz_loadu_epi8(valid, t.E + i), fv = _mm512_maskz_loadu_epi8(valid, t.F + i), kv = _mm512_maskz_loadu_epi8(valid, t.KP + i);
            elo = _mm512_or_si512(elo, _mm512_maskz_permutexvar_epi8(valid, ev, eplo));
            ehi = _mm512_or_si512(ehi, _mm512_maskz_permutexvar_epi8(valid, ev, ephi));
            flo = _mm512_or_si512(flo, _mm512_maskz_permutexvar_epi8(valid, fv, fplo));
            fhi = _mm512_or_si512(fhi, _mm512_maskz_permutexvar_epi8(valid, fv, fphi));
            V stv = _mm512_and_si512(kv, vxf0);
            for (u32 q = t.open & ~orAdj; q; q &= q - 1) { int p = __builtin_ctz(q); if (_mm512_mask_cmpeq_epi8_mask(valid, stv, _mm512_set1_epi8((char)(p << 4)))) orAdj |= 1u << p; }
        }
        if ((orAdj & t.open) != (u32)t.open) { STAT[2][d < 15 ? d : 15]++; return false; }
        u32 mE = (u32)hor_or8(elo) | (u32)hor_or8(ehi) << 8, mF = (u32)hor_or8(flo) | (u32)hor_or8(fhi) << 8;
        for (int S = 0; S < 12; S++) if ((capE[S] > 0 && !(mE >> S & 1)) || (capF[S] > 0 && !(mF >> S & 1))) { STAT[1][d < 15 ? d : 15]++; return false; }
        return true;
    }
    void prep_node(Lvl& s, int bl) {
        const int nt = s.nt, nch = s.nch, sb = s.seg[bl], se = sb + s.n[bl];
        int ns = 0; for (int k = 0; k < nl; k++) if (!(s.asg >> k & 1) && k != bl) s.slotlab[ns++] = k;
        s.nslot = ns;
        const V z = _mm512_setzero_si512(); const V vxf0 = _mm512_set1_epi8((char)0xF0);
        for (int c = 0; c < nch; c++) {
            int b0 = c << 6; u64 v = (nt - b0 >= 64) ? ~0ULL : _bzhi_u64(~0ULL, nt - b0);
            if (se > b0 && sb < b0 + 64) v &= ~rmask(max(sb - b0, 0), min(se - b0, 64));
            s.VALID[c] = v;
            _mm512_store_si512(s.SEG + c * 16, z); if (ns > 8) _mm512_store_si512(s.SEG + c * 16 + 8, z);
            if (deg) {
                V kv = _mm512_maskz_loadu_epi8(v, s.KP + b0);
                s.S15[c] = _mm512_mask_cmpge_epu8_mask(v, kv, vxf0);
                V stv = _mm512_and_si512(kv, vxf0);
                for (u32 q = s.open; q; q &= q - 1) { int p = __builtin_ctz(q); s.SP[c * 10 + p] = _mm512_mask_cmpeq_epi8_mask(v, stv, _mm512_set1_epi8((char)(p << 4))); }
            }
        }
        for (int j = 0; j < ns; j++) { int k = s.slotlab[j]; if (s.n[k]) set_seg(s.SEG, j, s.seg[k], s.seg[k] + s.n[k]); }
    }
    // relaxed probe (all rules except the probe option's own capacity events): returns true if no wipe-out found
    inline bool relaxed_alive(const u64* VALIDp, const u64* S15p, const u64* SEGp, u64 need, int k, int e, int f, int kp, const V* EV, const V* FV, const V* KV, int nch) const {
        const V v7 = _mm512_set1_epi8(7), v15 = _mm512_set1_epi8(15), v2 = _mm512_set1_epi8(2);
        const V FN = _mm512_set1_epi8((char)0xE0), FA = _mm512_set1_epi8((char)0xF0), vxf0 = _mm512_set1_epi8((char)0xF0);
        const int st = kp >> 4;
        if ((flags & 16) && st < 10 && ocn2_rev_bad(k, e, f, st)) return false;
        V TA, TB, KN; cached_tables(k, e, f, TA, TB, KN);
        const u64 amask = (st == 15) ? ~0ULL : 0ULL;
        const V vst = _mm512_set1_epi8((char)(st << 4));
        u64 nonempty = 0;
        for (int c = 0; c < nch; c++) {
            const u64 valid = VALIDp[c];
            V sum = _mm512_add_epi8(_mm512_permutexvar_epi8(EV[c], TA), _mm512_permutexvar_epi8(FV[c], TB));
            V s7 = _mm512_and_si512(sum, v15); s7 = _mm512_min_epu8(s7, _mm512_sub_epi8(s7, v7));
            V s7p = _mm512_add_epi8(s7, v2); s7p = _mm512_min_epu8(s7p, _mm512_sub_epi8(s7p, v7));
            V knv = _mm512_permutexvar_epi8(KV[c], KN);
            V un = _mm512_ternarylogic_epi32(sum, FN, s7, 0xEA);
            V ua = _mm512_ternarylogic_epi32(sum, FA, s7p, 0xEA);
            u64 vN = valid;
            if (st < 10) vN &= ~_mm512_mask_cmpeq_epi8_mask(valid, _mm512_and_si512(KV[c], vxf0), vst);
            const u64 vA = valid & S15p[c] & amask;
            u64 m = _mm512_mask_cmpeq_epi8_mask(vN, un, knv) | _mm512_mask_cmpeq_epi8_mask(vA, ua, knv);
            nonempty |= _mm512_test_epi64_mask(_mm512_set1_epi64((long long)m), _mm512_load_si512(SEGp + c * 16));
        }
        return (nonempty & need) == need;
    }
    // two relaxed probes at once (independent chains); bit 0 / bit 1 of the result = alive
    inline int relaxed_alive2(const u64* VALIDp, const u64* S15p, const u64* SEGp, u64 need, int k, int e0, int f0, int kp0, int e1, int f1, int kp1, const V* EV, const V* FV, const V* KV, int nch) const {
        const V v7 = _mm512_set1_epi8(7), v15 = _mm512_set1_epi8(15), v2 = _mm512_set1_epi8(2);
        const V FN = _mm512_set1_epi8((char)0xE0), FA = _mm512_set1_epi8((char)0xF0), vxf0 = _mm512_set1_epi8((char)0xF0);
        const int st0 = kp0 >> 4, st1 = kp1 >> 4;
        bool bad0 = false, bad1 = false;
        if (flags & 16) {
            if (st0 < 10) bad0 = ocn2_rev_bad(k, e0, f0, st0);
            if (st1 < 10) bad1 = ocn2_rev_bad(k, e1, f1, st1);
        }
        V TA0, TB0, KN0, TA1, TB1, KN1; cached_tables(k, e0, f0, TA0, TB0, KN0); cached_tables(k, e1, f1, TA1, TB1, KN1);
        const u64 am0 = (st0 == 15) ? ~0ULL : 0ULL, am1 = (st1 == 15) ? ~0ULL : 0ULL;
        const V vs0 = _mm512_set1_epi8((char)((st0 < 10 ? st0 : 10) << 4)), vs1 = _mm512_set1_epi8((char)((st1 < 10 ? st1 : 10) << 4));
        u64 ne0 = 0, ne1 = 0;
        for (int c = 0; c < nch; c++) {
            const u64 valid = VALIDp[c];
            const V stv = _mm512_and_si512(KV[c], vxf0);
            V sum0 = _mm512_add_epi8(_mm512_permutexvar_epi8(EV[c], TA0), _mm512_permutexvar_epi8(FV[c], TB0));
            V sum1 = _mm512_add_epi8(_mm512_permutexvar_epi8(EV[c], TA1), _mm512_permutexvar_epi8(FV[c], TB1));
            V a0 = _mm512_and_si512(sum0, v15); a0 = _mm512_min_epu8(a0, _mm512_sub_epi8(a0, v7));
            V a1 = _mm512_and_si512(sum1, v15); a1 = _mm512_min_epu8(a1, _mm512_sub_epi8(a1, v7));
            V p0 = _mm512_add_epi8(a0, v2); p0 = _mm512_min_epu8(p0, _mm512_sub_epi8(p0, v7));
            V p1 = _mm512_add_epi8(a1, v2); p1 = _mm512_min_epu8(p1, _mm512_sub_epi8(p1, v7));
            const V kn0 = _mm512_permutexvar_epi8(KV[c], KN0), kn1 = _mm512_permutexvar_epi8(KV[c], KN1);
            const V un0 = _mm512_ternarylogic_epi32(sum0, FN, a0, 0xEA), ua0 = _mm512_ternarylogic_epi32(sum0, FA, p0, 0xEA);
            const V un1 = _mm512_ternarylogic_epi32(sum1, FN, a1, 0xEA), ua1 = _mm512_ternarylogic_epi32(sum1, FA, p1, 0xEA);
            const u64 vN0 = valid & ~_mm512_cmpeq_epi8_mask(stv, vs0), vN1 = valid & ~_mm512_cmpeq_epi8_mask(stv, vs1);
            const u64 vA0 = valid & S15p[c] & am0, vA1 = valid & S15p[c] & am1;
            const u64 m0 = _mm512_mask_cmpeq_epi8_mask(vN0, un0, kn0) | _mm512_mask_cmpeq_epi8_mask(vA0, ua0, kn0);
            const u64 m1 = _mm512_mask_cmpeq_epi8_mask(vN1, un1, kn1) | _mm512_mask_cmpeq_epi8_mask(vA1, ua1, kn1);
            const V sg = _mm512_load_si512(SEGp + c * 16);
            ne0 |= _mm512_test_epi64_mask(_mm512_set1_epi64((long long)m0), sg);
            ne1 |= _mm512_test_epi64_mask(_mm512_set1_epi64((long long)m1), sg);
        }
        return (((ne0 & need) == need) && !bad0 ? 1 : 0) | (((ne1 & need) == need) && !bad1 ? 2 : 0);
    }
    // ---------------------------------------------------------------- fused child of a depth-1 node (deg mode)
    // filter + compact in one sweep; per-slot counts from the output positions at the slot boundaries; then the
    // next label S2 (exact minimum), depth-2 masks by vector shifts, relaxed probes of every option of S2, and the
    // exact search only below probes the relaxed test cannot refute. Returns 0 refuted, 1 feasible, 2 limit.
    void make_level2_generic(Lvl& t, const Lvl& s, const int* out) {
        for (int k = 0; k < nl; k++) { t.n[k] = 0; t.seg[k] = 0; }
        int last = 0;
        for (int j = 0; j < s.nslot; j++) { int k = s.slotlab[j]; t.seg[k] = out[j]; t.n[k] = out[j + 1] - out[j]; last = out[j + 1]; }
        // labels without a slot get an empty segment at a consistent position
        int pos = 0; for (int k = 0; k < nl; k++) { if (t.n[k]) pos = t.seg[k] + t.n[k]; else t.seg[k] = pos; }
        (void)last;
    }
    int fused1(int bl, int e, int f, int kp) {
        PH0();
        Lvl& s = L[1]; Lvl& t = L[2];
        const int ea = O->ea[e], eb = O->eb[e], fa = O->fa[f], fb = O->fb[f];
        const int st = kp >> 4;
        // pure setup: zero events from the current capacities (no state change)
        const u64 RK = (O->ERM[ea] & (0 - (u64)(capE[ea] == 1))) | (O->ERM[eb] & (0 - (u64)(capE[eb] == 1)));
        const u64 CK = (O->FCM[fa] & (0 - (u64)(capF[fa] == 1))) | (O->FCM[fb] & (0 - (u64)(capF[fb] == 1)));
        int evS[4] = {12, 12, 12, 12}, evT[4] = {12, 12, 12, 12}, nev = 0;
        if (usekc) {
            evS[nev] = ea; evT[nev] = fa; nev += (kc[ea * 12 + fa] == 1);
            evS[nev] = ea; evT[nev] = fb; nev += (kc[ea * 12 + fb] == 1);
            evS[nev] = eb; evT[nev] = fa; nev += (kc[eb * 12 + fa] == 1);
            evS[nev] = eb; evT[nev] = fb; nev += (kc[eb * 12 + fb] == 1);
            for (int j = nev; j < 4; j++) { evS[j] = 12; evT[j] = 12; }
        }
        const u64 amask = (st == 15) ? ~0ULL : 0ULL;
        const bool ocn2 = (flags & 16);
        u32 zr = 0, zx = 0, zy = 0;
        if (ocn2) {
            ocn2_sets(bl, e, f, zr, zx, zy);
            if (st < 10 && ((zr >> qpt[st] & 1) || (zx & EPT[asgE[st]]) || (zy & FPT[asgF[st]]))) { STAT[3][1]++; return 0; }
        }
        const V v7 = _mm512_set1_epi8(7), v15 = _mm512_set1_epi8(15), v2 = _mm512_set1_epi8(2);
        const V FN = _mm512_set1_epi8((char)0xE0), FA = _mm512_set1_epi8((char)0xF0);
        V TA, TB, KN; cached_tables(bl, e, f, TA, TB, KN);
        { const V x40 = _mm512_set1_epi8(0x40); TA = _mm512_mask_mov_epi8(TA, RK, _mm512_or_si512(TA, x40)); TB = _mm512_mask_mov_epi8(TB, CK, _mm512_or_si512(TB, x40)); }
        const bool ocnf = ocn2 && amask;
        u64 rx = 0, cy = 0, lz = 0;
        if (ocnf) { rx = rows_meeting(zx); cy = cols_meeting(zy); lz = _pext_u32(zr, QMASK); }
        const V ocnR = _mm512_set1_epi64((long long)rx), ocnC = _mm512_set1_epi64((long long)cy), ocnL = _mm512_set1_epi64((long long)(lz | lz << 16 | lz << 32 | lz << 48));
        const u64* kpart = (st < 10) ? s.SP + st : zrow.data();    // row of zeros when no partner
        const u64 *es0 = &ESm[evS[0] * NCHM], *ft0 = &FTm[evT[0] * NCHM], *es1 = &ESm[evS[1] * NCHM], *ft1 = &FTm[evT[1] * NCHM];
        const u64 *es2 = &ESm[evS[2] * NCHM], *ft2 = &FTm[evT[2] * NCHM], *es3 = &ESm[evS[3] * NCHM], *ft3 = &FTm[evT[3] * NCHM];
        const bool many = nev > 0;
        const V vbl = _mm512_set1_epi8((char)(bl << 4));
        const int nch = s.nch;
        u64* M = s.M; u64* Wp = s.W;
        PH(0);
        int w;
        if (ocnf) w = many ? fused_sweep<true, true>(s.E, s.F, s.KP, t.E, t.F, t.KP, s.VALID, s.S15, kpart, M, Wp, es0, ft0, es1, ft1, es2, ft2, es3, ft3, nch, TA, TB, KN, amask, ocnR, ocnC, ocnL, vbl)
                           : fused_sweep<true, false>(s.E, s.F, s.KP, t.E, t.F, t.KP, s.VALID, s.S15, kpart, M, Wp, es0, ft0, es1, ft1, es2, ft2, es3, ft3, nch, TA, TB, KN, amask, ocnR, ocnC, ocnL, vbl);
        else      w = many ? fused_sweep<false, true>(s.E, s.F, s.KP, t.E, t.F, t.KP, s.VALID, s.S15, kpart, M, Wp, es0, ft0, es1, ft1, es2, ft2, es3, ft3, nch, TA, TB, KN, amask, ocnR, ocnC, ocnL, vbl)
                           : fused_sweep<false, false>(s.E, s.F, s.KP, t.E, t.F, t.KP, s.VALID, s.S15, kpart, M, Wp, es0, ft0, es1, ft1, es2, ft2, es3, ft3, nch, TA, TB, KN, amask, ocnR, ocnC, ocnL, vbl);
        PH(1);
        // slot boundaries -> output positions (branch-free), counts, wipe-out test, S2 (lowest slot among minima)
        const int ns = s.nslot;
        alignas(64) u64 out[16];
        for (int j = 0; j <= ns; j++) out[j] = Wp[bc1[j]] + __builtin_popcountll(M[bc1[j]] & bm1[j]);
        for (int j = ns + 1; j < 16; j++) out[j] = (u64)w;
        const V cur = _mm512_load_si512(out), nxt = _mm512_loadu_si512(out + 1);
        const V cntv = _mm512_sub_epi64(nxt, cur);
        const __mmask8 live = (__mmask8)((1u << ns) - 1);
        if (_mm512_mask_testn_epi64_mask(live, cntv, cntv)) { if (SELFTEST) { ST_children++; if (refok) ST_childbad++; } STAT[0][1]++; PH(2); return 0; }
        if (SELFTEST) {
            ST_children++;
            bool same = refok && refnt == w;
            if (same) for (int j = 0; j < ns && same; j++) { int k = s.slotlab[j]; same = (refn[k] == (int)(out[j + 1] - out[j])) && (refseg[k] == (int)out[j]); }
            if (same) same = !memcmp(refE.data(), t.E, w) && !memcmp(refF.data(), t.F, w) && !memcmp(refK.data(), t.KP, w);
            if (!same) ST_childbad++;
        }
        const u64 mn = _mm512_mask_reduce_min_epu64(live, cntv);
        const int j2 = __builtin_ctz((unsigned)_mm512_mask_cmpeq_epu64_mask(live, cntv, _mm512_set1_epi64((long long)mn)));
        const int n2 = (int)mn;
        asgE[bl] = e; asgF[bl] = f;
        t.asg = s.asg | (1 << bl);
        t.open = s.open; if (st < 10) t.open &= ~(1 << st); if (st == 15) t.open |= 1 << bl;
        const int nt2 = w, nch2 = (w + 63) >> 6;
        const int b2 = s.slotlab[j2];
        t.nt = nt2; t.nch = nch2;
        int iout[17]; for (int j = 0; j <= ns; j++) iout[j] = (int)out[j];
        if (relax && nch2 <= 2) {
            nodes++; STAT[7][2]++;
            if (nodes > nodelimit) { limit = true; return 2; }
            alignas(64) u64 SEG2[32]; u64 VALID2[2], S152[2]; V EV[2], FV[2], KV[2];
            const V ones = _mm512_set1_epi64(-1LL), vxf0 = _mm512_set1_epi8((char)0xF0);
            const int sb = iout[j2], se = iout[j2 + 1];
            for (int c = 0; c < nch2; c++) {
                const V off = _mm512_set1_epi64(64LL * c), z0 = _mm512_setzero_si512(), s64 = _mm512_set1_epi64(64);
                V lo = _mm512_min_epi64(_mm512_max_epi64(_mm512_sub_epi64(cur, off), z0), s64);
                V hi = _mm512_min_epi64(_mm512_max_epi64(_mm512_sub_epi64(nxt, off), z0), s64);
                V sg = _mm512_andnot_si512(_mm512_sllv_epi64(ones, hi), _mm512_sllv_epi64(ones, lo));
                sg = _mm512_maskz_mov_epi64((__mmask8)(live & ~(1u << j2)), sg);
                _mm512_store_si512(SEG2 + c * 16, sg);
                const int b0 = c << 6;
                const int vlo = max(sb - b0, 0), vhi = max(min(se - b0, 64), vlo);
                const u64 v = _bzhi_u64(~0ULL, min(max(nt2 - b0, 0), 64)) & ~rmask(min(vlo, 64), vhi);
                VALID2[c] = v;
                EV[c] = _mm512_maskz_loadu_epi8(v, t.E + b0); FV[c] = _mm512_maskz_loadu_epi8(v, t.F + b0); KV[c] = _mm512_maskz_loadu_epi8(v, t.KP + b0);
                S152[c] = _mm512_mask_cmpge_epu8_mask(v, KV[c], vxf0);
            }
            const u64 need = (u64)(live & ~(1u << j2));
            bool gen2 = false, applied = false;
            int res = 0;
            for (int jj = sb; jj < se && jj < sb + 4; jj++) prefetch_tables(b2, t.E[jj], t.F[jj]);
            PH(3);
            for (int jj = sb; jj < se; jj++) {
                const int e2 = t.E[jj], f2 = t.F[jj], kp2 = t.KP[jj];
                nrelax++;
                if (SELFTEST) {   // every relaxed refutation must also be an exact refutation
                    const bool ral = relaxed_alive(VALID2, S152, SEG2, need, b2, e2, f2, kp2, EV, FV, KV, nch2);
                    if (!applied) { u64 RK2 = 0, CK2 = 0; int nv = 0, eS[4], eT[4]; apply_caps(ea, eb, fa, fb, RK2, CK2, nv, eS, eT); applied = true; }
                    if (!gen2) { make_level2_generic(t, s, iout); prep_node(t, b2); gen2 = true; }
                    const bool eal = child<true, false, true>(2, b2, e2, f2, kp2); undo(e2, f2);
                    ST_probes++; if (!ral && eal) ST_probebad++;
                    if (!ral) continue;
                } else if (jj + 1 < se) {   // two probes at once; the second one is consumed here if refuted
                    const int e3 = t.E[jj + 1], f3 = t.F[jj + 1], kp3 = t.KP[jj + 1];
                    const int al = relaxed_alive2(VALID2, S152, SEG2, need, b2, e2, f2, kp2, e3, f3, kp3, EV, FV, KV, nch2);
                    if (!(al & 1)) { if (!(al & 2)) { nrelax++; jj++; } continue; }
                } else if (!relaxed_alive(VALID2, S152, SEG2, need, b2, e2, f2, kp2, EV, FV, KV, nch2)) continue;
                nrelaxfail++;
                PH(4);
                if (!applied) { u64 RK2 = 0, CK2 = 0; int nv = 0, eS[4], eT[4]; apply_caps(ea, eb, fa, fb, RK2, CK2, nv, eS, eT); applied = true; }
                if (!gen2) { make_level2_generic(t, s, iout); prep_node(t, b2); gen2 = true; }
                bool ok = (t.nslot > 8) ? child<true, true, false>(2, b2, e2, f2, kp2) : child<true, false, false>(2, b2, e2, f2, kp2);
                if (ok) { bool r = rec(3); if (r) { undo(e2, f2); res = 1; break; } }
                undo(e2, f2);
                PH(5);
                if (limit) { res = 2; break; }
            }
            if (applied) undo(e, f);
            PH(4);
            return res;
        }
        { u64 RK2 = 0, CK2 = 0; int nv = 0, eS[4], eT[4]; apply_caps(ea, eb, fa, fb, RK2, CK2, nv, eS, eT); }
        make_level2_generic(t, s, iout);
        bool r = rec(2);
        undo(e, f);
        return r ? 1 : (limit ? 2 : 0);
    }
    // ---------------------------------------------------------------- pair of fused depth-1 children
    struct CS {   // pure setup of one child (no capacity state is modified)
        V TA, TB, KN, ocnR, ocnC, ocnL; V evR[4], evC[4];
        u64 amask; const u64* kpart; int nev, st, e, f, kp; bool ocnf, dead;
    };
    inline void setup_child(CS& c, int bl, int e, int f, int kp, const Lvl& s) {
        const int ea = O->ea[e], eb = O->eb[e], fa = O->fa[f], fb = O->fb[f];
        c.e = e; c.f = f; c.kp = kp; c.st = kp >> 4; c.dead = false;
        u64 RK = (O->ERM[ea] & (0 - (u64)(capE[ea] == 1))) | (O->ERM[eb] & (0 - (u64)(capE[eb] == 1)));
        u64 CK = (O->FCM[fa] & (0 - (u64)(capF[fa] == 1))) | (O->FCM[fb] & (0 - (u64)(capF[fb] == 1)));
        int nev = 0, evS[4], evT[4];
        evS[nev] = ea; evT[nev] = fa; nev += (kc[ea * 12 + fa] == 1);
        evS[nev] = ea; evT[nev] = fb; nev += (kc[ea * 12 + fb] == 1);
        evS[nev] = eb; evT[nev] = fa; nev += (kc[eb * 12 + fa] == 1);
        evS[nev] = eb; evT[nev] = fb; nev += (kc[eb * 12 + fb] == 1);
        c.nev = nev;
        c.amask = (c.st == 15) ? ~0ULL : 0ULL;
        const bool ocn2 = (flags & 16);
        u32 zr = 0, zx = 0, zy = 0;
        if (ocn2) {
            ocn2_sets(bl, e, f, zr, zx, zy);
            if (c.st < 10 && ((zr >> qpt[c.st] & 1) || (zx & EPT[asgE[c.st]]) || (zy & FPT[asgF[c.st]]))) { c.dead = true; STAT[3][1]++; return; }
        }
        make_tables(bl, e, f, c.TA, c.TB, c.KN);
        const V x40 = _mm512_set1_epi8(0x40);
        c.TA = _mm512_mask_mov_epi8(c.TA, RK, _mm512_or_si512(c.TA, x40)); c.TB = _mm512_mask_mov_epi8(c.TB, CK, _mm512_or_si512(c.TB, x40));
        for (int j = 0; j < nev; j++) { c.evR[j] = _mm512_set1_epi64((long long)O->ERM[evS[j]]); c.evC[j] = _mm512_set1_epi64((long long)O->FCM[evT[j]]); }
        c.ocnf = ocn2 && c.amask;
        if (c.ocnf) { c.ocnR = _mm512_set1_epi64((long long)rows_meeting(zx)); c.ocnC = _mm512_set1_epi64((long long)cols_meeting(zy)); u64 lz = _pext_u32(zr, QMASK); c.ocnL = _mm512_set1_epi64((long long)(lz | lz << 16 | lz << 32 | lz << 48)); }
        c.kpart = (c.st < 10) ? s.SP + c.st : nullptr;
    }
    // mask of survivors of chunk c for child setup cs (shared loads ev, fv, kv); returns m, writes mA
    inline u64 chunk_mask(const CS& cs, const Lvl& s, int c, u64 valid, const V& ev, const V& fv, const V& kv, u64& mAo) const {
        const V v7 = _mm512_set1_epi8(7), v15 = _mm512_set1_epi8(15), v2 = _mm512_set1_epi8(2);
        const V FN = _mm512_set1_epi8((char)0xE0), FA = _mm512_set1_epi8((char)0xF0);
        V sum = _mm512_add_epi8(_mm512_permutexvar_epi8(ev, cs.TA), _mm512_permutexvar_epi8(fv, cs.TB));
        V s7 = _mm512_and_si512(sum, v15); s7 = _mm512_min_epu8(s7, _mm512_sub_epi8(s7, v7));
        V s7p = _mm512_add_epi8(s7, v2); s7p = _mm512_min_epu8(s7p, _mm512_sub_epi8(s7p, v7));
        V knv = _mm512_permutexvar_epi8(kv, cs.KN);
        V un = _mm512_ternarylogic_epi32(sum, FN, s7, 0xEA);
        V ua = _mm512_ternarylogic_epi32(sum, FA, s7p, 0xEA);
        u64 vN = valid; const u64 vA = valid & s.S15[c] & cs.amask;
        if (cs.kpart) vN &= ~cs.kpart[c * 10];
        __mmask64 mN = _mm512_mask_cmpeq_epi8_mask(vN, un, knv);
        __mmask64 mA = _mm512_mask_cmpeq_epi8_mask(vA, ua, knv);
        for (int j = 0; j < cs.nev; j++) { __mmask64 kill = _mm512_bitshuffle_epi64_mask(cs.evR[j], ev) & _mm512_bitshuffle_epi64_mask(cs.evC[j], fv); mN &= ~kill; mA &= ~kill; }
        if (cs.ocnf && mA) mA &= ~(_mm512_bitshuffle_epi64_mask(cs.ocnR, ev) | _mm512_bitshuffle_epi64_mask(cs.ocnC, fv) | _mm512_bitshuffle_epi64_mask(cs.ocnL, kv));
        mAo = mA;
        return mN | mA;
    }
    // after the sweep: post-processing + probes + exact path of one child whose depth-2 array is in (E2,F2,KP2)
    int finish_child(int bl, const CS& cs, const u64* M, const u64* Wp, int w, u8* E2, u8* F2, u8* KP2) {
        Lvl& s = L[1]; Lvl& t = L[2];
        const int nch = s.nch, ns = s.nslot;
        alignas(64) u64 out[16];
        for (int j = 0; j <= ns; j++) { const int bp = s.bpos[j], c = bp >> 6; out[j] = (c >= nch) ? (u64)w : Wp[c] + __builtin_popcountll(M[c] & _bzhi_u64(~0ULL, bp & 63)); }
        for (int j = ns + 1; j < 16; j++) out[j] = w;
        int j2 = 0, n2 = 1 << 30; bool wiped = false;
        for (int j = 0; j < ns; j++) { const int nj = (int)(out[j + 1] - out[j]); wiped |= (nj == 0); if (nj < n2) { n2 = nj; j2 = j; } }
        if (wiped) { STAT[0][1]++; return 0; }
        t.E = E2; t.F = F2; t.KP = KP2;
        const int e = cs.e, f = cs.f, st = cs.st;
        asgE[bl] = e; asgF[bl] = f;
        t.asg = s.asg | (1 << bl);
        t.open = s.open; if (st < 10) t.open &= ~(1 << st); if (st == 15) t.open |= 1 << bl;
        const int nt2 = w, nch2 = (w + 63) >> 6;
        const int b2 = s.slotlab[j2];
        t.nt = nt2; t.nch = nch2;
        int iout[17]; for (int j = 0; j <= ns; j++) iout[j] = (int)out[j];
        if (relax && nch2 <= 2) {
            nodes++; STAT[7][2]++;
            if (nodes > nodelimit) { limit = true; return 2; }
            alignas(64) u64 SEG2[32]; u64 VALID2[2], S152[2]; V EV[2], FV[2], KV[2];
            const V START = _mm512_load_si512(out), END = _mm512_loadu_si512(out + 1), ones = _mm512_set1_epi64(-1LL);
            const V vxf0 = _mm512_set1_epi8((char)0xF0);
            for (int c = 0; c < nch2; c++) {
                const V off = _mm512_set1_epi64(64LL * c), z0 = _mm512_setzero_si512(), s64 = _mm512_set1_epi64(64);
                V lo = _mm512_min_epi64(_mm512_max_epi64(_mm512_sub_epi64(START, off), z0), s64);
                V hi = _mm512_min_epi64(_mm512_max_epi64(_mm512_sub_epi64(END, off), z0), s64);
                V sg = _mm512_andnot_si512(_mm512_sllv_epi64(ones, hi), _mm512_sllv_epi64(ones, lo));
                sg = _mm512_maskz_mov_epi64((__mmask8)(((1u << ns) - 1) & ~(1u << j2)), sg);
                _mm512_store_si512(SEG2 + c * 16, sg);
                const int b0 = c << 6;
                u64 v = (nt2 - b0 >= 64) ? ~0ULL : _bzhi_u64(~0ULL, nt2 - b0);
                const int sb = iout[j2], se = iout[j2 + 1];
                if (se > b0 && sb < b0 + 64) v &= ~rmask(max(sb - b0, 0), min(se - b0, 64));
                VALID2[c] = v;
                EV[c] = _mm512_maskz_loadu_epi8(v, E2 + b0); FV[c] = _mm512_maskz_loadu_epi8(v, F2 + b0); KV[c] = _mm512_maskz_loadu_epi8(v, KP2 + b0);
                S152[c] = _mm512_mask_cmpge_epu8_mask(v, KV[c], vxf0);
            }
            const u64 need = ((1ULL << ns) - 1) & ~(1ULL << j2);
            bool gen2 = false, applied = false;
            int res = 0;
            for (int jj = iout[j2]; jj < iout[j2 + 1]; jj++) {
                const int e2 = E2[jj], f2 = F2[jj], kp2 = KP2[jj];
                nrelax++;
                if (!relaxed_alive(VALID2, S152, SEG2, need, b2, e2, f2, kp2, EV, FV, KV, nch2)) continue;
                nrelaxfail++;
                if (!applied) { u64 RK = 0, CK = 0; int nev = 0, evS[4], evT[4]; apply_caps(O->ea[e], O->eb[e], O->fa[f], O->fb[f], RK, CK, nev, evS, evT); applied = true; }
                if (!gen2) { make_level2_generic(t, s, iout); prep_node(t, b2); gen2 = true; }
                bool ok = (t.nslot > 8) ? child<true, true, false>(2, b2, e2, f2, kp2) : child<true, false, false>(2, b2, e2, f2, kp2);
                if (ok) { bool r = rec(3); if (r) { undo(e2, f2); res = 1; break; } }
                undo(e2, f2);
                if (limit) { res = 2; break; }
            }
            if (applied) undo(e, f);
            return res;
        }
        { u64 RK = 0, CK = 0; int nev = 0, evS[4], evT[4]; apply_caps(O->ea[e], O->eb[e], O->fa[f], O->fb[f], RK, CK, nev, evS, evT); }
        make_level2_generic(t, s, iout);
        bool r = rec(2);
        undo(e, f);
        return r ? 1 : (limit ? 2 : 0);
    }
    int fused_pair(int bl, int i0, int i1) {
        Lvl& s = L[1];
        u8 *E1 = L[2].E, *F1 = L[2].F, *K1 = L[2].KP;   // first child's buffers (L[2]'s own)
        static thread_local u8* own[3] = {nullptr, nullptr, nullptr};
        if (!own[0]) { own[0] = E1; own[1] = F1; own[2] = K1; }
        E1 = own[0]; F1 = own[1]; K1 = own[2];
        CS A, B;
        setup_child(A, bl, s.E[i0], s.F[i0], s.KP[i0], s);
        setup_child(B, bl, s.E[i1], s.F[i1], s.KP[i1], s);
        const V vbl = _mm512_set1_epi8((char)(bl << 4)), x0f = _mm512_set1_epi8(0x0F);
        const int nch = s.nch;
        u64* MAv = s.M; u64* WA = s.W; u64* MBv = pM2.data(); u64* WB = pW2.data();
        int wA = 0, wB = 0;
        const bool la = !A.dead, lb = !B.dead;
        for (int c = 0; c < nch; c++) {
            WA[c] = wA; WB[c] = wB;
            const u64 valid = s.VALID[c];
            if (!valid) { MAv[c] = 0; MBv[c] = 0; continue; }
            const int b0 = c << 6;
            const V ev = _mm512_maskz_loadu_epi8(valid, s.E + b0), fv = _mm512_maskz_loadu_epi8(valid, s.F + b0), kv = _mm512_maskz_loadu_epi8(valid, s.KP + b0);
            const V kvb = _mm512_or_si512(_mm512_and_si512(kv, x0f), vbl);
            u64 aA = 0, aB = 0;
            const u64 mA_ = la ? chunk_mask(A, s, c, valid, ev, fv, kv, aA) : 0;
            const u64 mB_ = lb ? chunk_mask(B, s, c, valid, ev, fv, kv, aB) : 0;
            MAv[c] = mA_; MBv[c] = mB_;
            const V kA = _mm512_mask_blend_epi8(aA, kv, kvb), kB = _mm512_mask_blend_epi8(aB, kv, kvb);
            _mm512_storeu_si512(E1 + wA, _mm512_maskz_compress_epi8(mA_, ev));
            _mm512_storeu_si512(F1 + wA, _mm512_maskz_compress_epi8(mA_, fv));
            _mm512_storeu_si512(K1 + wA, _mm512_maskz_compress_epi8(mA_, kA));
            _mm512_storeu_si512(E2b + wB, _mm512_maskz_compress_epi8(mB_, ev));
            _mm512_storeu_si512(F2b + wB, _mm512_maskz_compress_epi8(mB_, fv));
            _mm512_storeu_si512(KP2b + wB, _mm512_maskz_compress_epi8(mB_, kB));
            wA += __builtin_popcountll(mA_); wB += __builtin_popcountll(mB_);
        }
        WA[nch] = wA; WB[nch] = wB;
        int r = 0;
        if (la) r = finish_child(bl, A, MAv, WA, wA, E1, F1, K1);
        if (r) { L[2].E = E1; L[2].F = F1; L[2].KP = K1; return r; }
        if (lb) r = finish_child(bl, B, MBv, WB, wB, E2b, F2b, KP2b);
        L[2].E = E1; L[2].F = F1; L[2].KP = K1;
        return r;
    }
    // ---------------------------------------------------------------- pair-test depth-1 routine
    // For a depth-1 node: each child s1 gets its survivor masks M1, MA1 over the node's array (no compaction); the next
    // label S2 is the exact minimum; every option q of S2 surviving s1 is tested on the node's array with cached masks
    // R(q), RA(q) of q at depth 1 (q's own capacity zero events included, they stay zero events below):
    //    q not adjacent to s1 : survivors = M1 & R(q) & ~(MA1 & RA(q))       (no option adjacent to both)
    //    q adjacent to s1     : survivors = M1 & ~MA1 & R(q) & ~RA(q)        (s1 and q close each other)
    // This is the relaxed probe at the depth-2 node (sound: a superset of the exact survivors). Children with an
    // unrefuted probe are redone exactly (compacted depth-2 node, standard search).
    static const int PTMAX = 512, PTCH = 8;
    vector<u64> ptR = vector<u64>((size_t)PTMAX * PTCH), ptRA = vector<u64>((size_t)PTMAX * PTCH); vector<u8> ptDone = vector<u8>(PTMAX);
    bool usept = false;   // pair-test variant (correct, but slower than the fused path here): pt=1
    // masks of option (e,f,kp) of label k as a depth-1 child, written to Mo/MAo; returns false if the OCN2 reverse check fails
    inline bool depth1_masks(int k, int e, int f, int kp, u64* Mo, u64* MAo) {
        const Lvl& s = L[1];
        const int ea = O->ea[e], eb = O->eb[e], fa = O->fa[f], fb = O->fb[f];
        const int st = kp >> 4;
        const u64 RK = (O->ERM[ea] & (0 - (u64)(capE[ea] == 1))) | (O->ERM[eb] & (0 - (u64)(capE[eb] == 1)));
        const u64 CK = (O->FCM[fa] & (0 - (u64)(capF[fa] == 1))) | (O->FCM[fb] & (0 - (u64)(capF[fb] == 1)));
        const u64 amask = (st == 15) ? ~0ULL : 0ULL;
        const bool ocn2 = (flags & 16);
        u32 zr = 0, zx = 0, zy = 0;
        if (ocn2) {
            ocn2_sets(k, e, f, zr, zx, zy);
            if (st < 10 && ((zr >> qpt[st] & 1) || (zx & EPT[asgE[st]]) || (zy & FPT[asgF[st]]))) return false;
        }
        V TA, TB, KN; cached_tables(k, e, f, TA, TB, KN);
        { const V x40 = _mm512_set1_epi8(0x40); TA = _mm512_mask_mov_epi8(TA, RK, _mm512_or_si512(TA, x40)); TB = _mm512_mask_mov_epi8(TB, CK, _mm512_or_si512(TB, x40)); }
        const bool ocnf = ocn2 && amask;
        u64 rx = 0, cy = 0, lz = 0;
        if (ocnf) { rx = rows_meeting(zx); cy = cols_meeting(zy); lz = _pext_u32(zr, QMASK); }
        const V ocnR = _mm512_set1_epi64((long long)rx), ocnC = _mm512_set1_epi64((long long)cy), ocnL = _mm512_set1_epi64((long long)(lz | lz << 16 | lz << 32 | lz << 48));
        const u64* kpart = (st < 10) ? s.SP + st : zrow.data();
        if (ocnf) mask_sweep<true>(s.E, s.F, s.KP, s.VALID, s.S15, kpart, Mo, MAo, s.nch, TA, TB, KN, amask, ocnR, ocnC, ocnL);
        else mask_sweep<false>(s.E, s.F, s.KP, s.VALID, s.S15, kpart, Mo, MAo, s.nch, TA, TB, KN, amask, ocnR, ocnC, ocnL);
        return true;
    }
    bool rec1_pt(int bl) {   // called from rec(1) after prep_node(L[1], bl)
        Lvl& s = L[1];
        const int nch = s.nch, ns = s.nslot, sb = s.seg[bl], bn = s.n[bl];
        memset(ptDone.data(), 0, s.nt);
        int bcs[11]; u64 bms[11];
        for (int j = 0; j <= ns; j++) { int bp = (j < ns) ? s.seg[s.slotlab[j]] : s.seg[s.slotlab[ns - 1]] + s.n[s.slotlab[ns - 1]]; bcs[j] = bp >> 6; bms[j] = _bzhi_u64(~0ULL, bp & 63); }
        alignas(64) u64 M1[PTCH + 1], MA1[PTCH + 1], W1[PTCH + 1];
        for (int ii = 0; ii < bn; ii++) {
            const int e = s.E[sb + ii], f = s.F[sb + ii], kp = s.KP[sb + ii];
            if (ii + 1 < bn) prefetch_tables(bl, s.E[sb + ii + 1], s.F[sb + ii + 1]);
            if (!depth1_masks(bl, e, f, kp, M1, MA1)) { STAT[3][1]++; continue; }
            M1[nch] = 0;
            int w = 0; for (int c = 0; c < nch; c++) { W1[c] = w; w += __builtin_popcountll(M1[c]); } W1[nch] = w;
            alignas(64) u64 out[16];
            for (int j = 0; j <= ns; j++) out[j] = W1[bcs[j]] + __builtin_popcountll(M1[bcs[j]] & bms[j]);
            for (int j = ns + 1; j < 16; j++) out[j] = (u64)w;
            const V cntv = _mm512_sub_epi64(_mm512_loadu_si512(out + 1), _mm512_load_si512(out));
            const __mmask8 live = (__mmask8)((1u << ns) - 1);
            if (_mm512_mask_testn_epi64_mask(live, cntv, cntv)) { STAT[0][1]++; continue; }   // wipe-out at depth 2
            const u64 mn = _mm512_mask_reduce_min_epu64(live, cntv);
            const int j2 = __builtin_ctz((unsigned)_mm512_mask_cmpeq_epu64_mask(live, cntv, _mm512_set1_epi64((long long)mn)));
            const int b2 = s.slotlab[j2];
            nodes++; STAT[7][2]++;
            if (nodes > nodelimit) { limit = true; return false; }
            const u64 need = (u64)(live & ~(1u << j2));
            asgE[bl] = e; asgF[bl] = f;   // s1 is the partner candidate for the OCN2 reverse check of probes adjacent to it
            const int s2b = s.seg[b2], s2e = s2b + s.n[b2];
            bool refuted = true;
            for (int c = s2b >> 6; c <= (s2e - 1) >> 6 && refuted; c++) {
                u64 pm = M1[c] & Engine::rmask(max(s2b - (c << 6), 0), min(s2e - (c << 6), 64));
                for (; pm && refuted; pm &= pm - 1) {
                    const int q = (c << 6) + __builtin_ctzll(pm);
                    nrelax++;
                    const int eq = s.E[q], fq = s.F[q], kq = s.KP[q];
                    if (!ptDone[q]) { ptDone[q] = depth1_masks(b2, eq, fq, kq, &ptR[(size_t)q * PTCH], &ptRA[(size_t)q * PTCH]) ? 1 : 2; }
                    if (ptDone[q] == 2) continue;          // q itself fails the OCN2 reverse check against its depth-1 partner
                    const bool adj1 = (MA1[c] >> (q & 63)) & 1;
                    if (adj1 && (flags & 16) && ocn2_rev_bad(b2, eq, fq, bl)) continue;   // q adjacent to s1 violates OCN2
                    const u64* R = &ptR[(size_t)q * PTCH]; const u64* RA = &ptRA[(size_t)q * PTCH];
                    u64 nonempty = 0;
                    for (int cc = 0; cc < nch; cc++) {
                        const u64 x = adj1 ? (M1[cc] & ~MA1[cc] & R[cc] & ~RA[cc]) : (M1[cc] & R[cc] & ~(MA1[cc] & RA[cc]));
                        nonempty |= _mm512_test_epi64_mask(_mm512_set1_epi64((long long)x), _mm512_load_si512(s.SEG + cc * 16));
                    }
                    if ((nonempty & need) == need) refuted = false;
                    if (SELFTEST && (nonempty & need) != need) {   // exact check of this refutation (slow; self-test only)
                        bool ok1 = child<true, false, false>(1, bl, e, f, kp);   // applies s1's capacities
                        bool exactAlive = false;
                        if (ok1) {
                            Lvl& t = L[2]; prep_node(t, b2);
                            // locate q in the compacted depth-2 array: same (e,f) in b2's segment
                            for (int jj = t.seg[b2]; jj < t.seg[b2] + t.n[b2]; jj++) if (t.E[jj] == eq && t.F[jj] == fq) { exactAlive = child<true, false, true>(2, b2, eq, fq, t.KP[jj]); undo(eq, fq); break; }
                        }
                        undo(e, f);
                        ST_probes++; if (exactAlive) ST_probebad++;
                    }
                }
            }
            if (refuted) continue;
            nrelaxfail++;
            // exact redo of this child (child() applies s1's capacities; one undo)
            const bool ok = child<true, false, false>(1, bl, e, f, kp);
            bool r = false;
            if (ok) r = rec(2);
            undo(e, f);
            if (r) return true;
            if (limit) return false;
        }
        return false;
    }
    bool rec(int d) {
        if (++nodes > nodelimit) { limit = true; return false; }
        STAT[7][d < 15 ? d : 15]++;
        Lvl& s = L[d];
        if (d == nl) return !deg || s.open == 0;
        int bl = -1, bn = 1 << 30;
        for (int l = 0; l < nl; l++) if (!(s.asg >> l & 1) && s.n[l] < bn) { bn = s.n[l]; bl = l; }
        prep_node(s, bl);
        const bool wide = s.nslot > 8;
        const int sb = s.seg[bl];
        if (deg && fuse && usept && d == 1 && !wide && nl == 10 && s.nt <= PTMAX && s.nch <= PTCH) return rec1_pt(bl);
        if (deg && fuse && d == 1 && !wide && nl == 10) {
            for (int j = 0; j < s.nslot; j++) s.bpos[j] = s.seg[s.slotlab[j]];
            { int k = s.slotlab[s.nslot - 1]; s.bpos[s.nslot] = s.seg[k] + s.n[k]; }
            PH0();
            for (int j = 0; j <= s.nslot; j++) { bc1[j] = s.bpos[j] >> 6; bm1[j] = _bzhi_u64(~0ULL, s.bpos[j] & 63); }
            if (usekc) for (int c = 0; c < s.nch; c++) {
                const u64 v = s.VALID[c];
                const V ev = _mm512_maskz_loadu_epi8(v, s.E + (c << 6)), fv = _mm512_maskz_loadu_epi8(v, s.F + (c << 6));
                for (int x = 0; x < 12; x++) { ESm[x * NCHM + c] = v & _mm512_bitshuffle_epi64_mask(_mm512_set1_epi64((long long)O->ERM[x]), ev); FTm[x * NCHM + c] = v & _mm512_bitshuffle_epi64_mask(_mm512_set1_epi64((long long)O->FCM[x]), fv); }
                ESm[12 * NCHM + c] = 0; FTm[12 * NCHM + c] = 0;
            }
            PH(7);
            int ii = 0;
            if (pairmode) for (; ii + 1 < bn; ii += 2) {
                int r = fused_pair(bl, sb + ii, sb + ii + 1);
                if (r == 1) return true;
                if (r == 2 || limit) return false;
            }
            for (; ii < bn; ii++) {
                if (ii + 1 < bn) prefetch_tables(bl, s.E[sb + ii + 1], s.F[sb + ii + 1]);
                if (SELFTEST) {   // reference: generic exact child (no degree checks at this depth in fast mode)
                    refok = child<true, false, false>(1, bl, s.E[sb + ii], s.F[sb + ii], s.KP[sb + ii]);
                    undo(s.E[sb + ii], s.F[sb + ii]);
                    if (refok) { Lvl& t = L[2]; refnt = t.nt; memcpy(refE.data(), t.E, t.nt); memcpy(refF.data(), t.F, t.nt); memcpy(refK.data(), t.KP, t.nt); for (int k = 0; k < nl; k++) { refn[k] = t.n[k]; refseg[k] = t.seg[k]; } }
                }
                int r = fused1(bl, s.E[sb + ii], s.F[sb + ii], s.KP[sb + ii]);
                if (r == 1) return true;
                if (r == 2 || limit) return false;
            }
            return false;
        }
        if (d == 0) PH0();
        const bool rlx = deg && relax && d >= 2 && !wide && s.nch <= 4;
        V EV[4], FV[4], KV[4];
        u64 need = (1ULL << s.nslot) - 1;
        if (rlx) for (int c = 0; c < s.nch; c++) { u64 v = s.VALID[c]; EV[c] = _mm512_maskz_loadu_epi8(v, s.E + (c << 6)); FV[c] = _mm512_maskz_loadu_epi8(v, s.F + (c << 6)); KV[c] = _mm512_maskz_loadu_epi8(v, s.KP + (c << 6)); }
        for (int ii = 0; ii < bn; ii++) {
            const int e = s.E[sb + ii], f = s.F[sb + ii], kp = s.KP[sb + ii];
            if (rlx) {
                nrelax++;
                const bool ral = relaxed_alive(s.VALID, s.S15, s.SEG, need, bl, e, f, kp, EV, FV, KV, s.nch);
                if (SELFTEST) { const bool eal = child<true, false, true>(d, bl, e, f, kp); undo(e, f); ST_probes++; if (!ral && eal) ST_probebad++; }
                if (!ral) continue;
                nrelaxfail++;
            }
            bool ok = deg ? (wide ? child<true, true, false>(d, bl, e, f, kp) : child<true, false, false>(d, bl, e, f, kp))
                          : (wide ? child<false, true, false>(d, bl, e, f, kp) : child<false, false, false>(d, bl, e, f, kp));
            if (d == 0) PH(6);
            if (ok) {
                bool r = rec(d + 1);
                if (r) { if (deg) undo(e, f); return true; }
            }
            if (deg) undo(e, f);
            if (limit) return false;
            if (d == 0) PH0();
        }
        return false;
    }
};
static Engine ENG;
static long RELAXSTAT[2];
// returns 0 infeasible, 1 feasible, 2 limit (nodes = -1: too many options), 3 bad input (duplicate labels)
static int engine_search(const Orb& O, const Cfg& C, const vector<int>& labs, int P, bool deg, int flags, int dchk, bool relax, bool fuse, long nodelimit, long& nodes) {
    Engine& S = ENG; S.alloc();
    S.O = &O; S.C = &C; S.deg = deg; S.flags = deg ? flags : (flags & 8); S.dchk = dchk; S.relax = relax; S.fuse = fuse; S.nodelimit = nodelimit; S.nodes = 0; S.limit = false; S.P = P; S.nl = labs.size();
    S.nrelax = S.nrelaxfail = 0;
    const int nl = S.nl; const int fl = S.flags;
    if (nl < 1 || nl > 10) { nodes = -1; return 3; }   // the engine (like r02's Star) holds at most 10 labels
    for (int k = 0; k < nl; k++) S.lab[k] = labs[k];
    for (int a = 0; a < nl; a++) for (int b = a + 1; b < nl; b++) if (labs[a] == labs[b]) { nodes = -1; return 3; }
    Engine::Lvl& s0 = S.L[0];
    int tot = 0;
    for (int k = 0; k < nl; k++) {
        int l = S.lab[k];
        s0.seg[k] = tot; int n = 0;
        for (int e = 0; e < O.ne; e++) { u64 m = C.optm[l][e]; if (fl & 8) m &= ocn_allowed(O, C, l, e); while (m) { int f = __builtin_ctzll(m); m &= m - 1;
            int d0 = (O.ea[e] == P || O.eb[e] == P) + (O.fa[f] == P || O.fb[f] == P);
            if (deg && d0 == 2) continue;
            if (n >= 3600) { nodes = -1; return 2; }
            s0.E[tot + n] = e; s0.F[tot + n] = f; s0.KP[tot + n] = k | ((deg && d0) ? 0xE0 : 0xF0); n++; } }
        s0.n[k] = n; tot += n;
        if (n == 0) { nodes = 0; return 0; }
        for (int i = 0; i < 64; i++) {
            int ex = i < O.ne ? (C.U[l][O.ea[i]] + C.U[l][O.eb[i]]) : 0;
            int fx = i < O.nf ? (C.U[l][12 + O.fa[i]] + C.U[l][12 + O.fb[i]]) : 0;
            S.A5[k][i] = (5 * ex) % 7; S.B5[k][i] = (5 * fx) % 7;
            S.UE5T[i][k] = S.A5[k][i]; S.UF5T[i][k] = S.B5[k][i];
        }
    }
    s0.nt = tot; s0.nch = (tot + 63) >> 6;
    for (int i = 0; i < 64; i++) for (int k = nl; k < 16; k++) { S.UE5T[i][k] = 0; S.UF5T[i][k] = 0; }
    s0.asg = 0; s0.open = 0;
    for (int a = 0; a < nl; a++) {
        for (int b = 0; b < 16; b++) { S.BN[a][b] = 0xFF; S.FNt[a][b] = 0xFF; S.FAt[a][b] = 0xFF; }
        for (int b = 0; b < nl; b++) if (a != b) {
            int l = S.lab[a], l2 = S.lab[b];
            int cc = 0; for (int w = 0; w < 24; w++) cc += CL[l][w] * C.U[l2][w];
            int K0 = cc % 7; int p0 = P0L[l][l2]; int sh = SHL[l][l2];
            S.BN[a][b] = md(md(1 - p0) - K0);
            S.FNt[a][b] = sh == 0 ? 0xC0 : 0xE0;
            S.FAt[a][b] = sh == 0 ? 0xE0 : 0xF0;
        }
    }
    if (deg) {
        int sE = 0, sF = 0;
        for (int Sx = 0; Sx < 12; Sx++) { S.capE[Sx] = C.Nx[P][Sx]; S.capF[Sx] = C.Ny[P][Sx]; sE += S.capE[Sx]; sF += S.capF[Sx]; }
        for (int a = 0; a < 12; a++) for (int b = 0; b < 12; b++) S.kc[a * 12 + b] = C.Kt[a][b];
        if (nl == 10 && (sE != 20 || sF != 20)) { nodes = 0; return 0; }
        // root options already avoid the initial zero capacities (option generation), nothing to fold in
    }
    if (fl & 16) {
        if (!(fl & 8)) { fprintf(stderr, "flag 16 (OCN2) requires flag 8 (OCN)\n"); exit(1); }
        S.QMASK = 0xFFF & ~(1u << P) & ~(1u << (P ^ 1));
        for (int k = 0; k < nl; k++) S.qpt[k] = (LA[S.lab[k]] == P) ? LB[S.lab[k]] : LA[S.lab[k]];
        for (int k = 1; k < nl; k++) if (S.qpt[k] <= S.qpt[k - 1]) { fprintf(stderr, "OCN2 needs star labels sorted by second point\n"); exit(1); }
        for (int f = 0; f < 64; f++) { S.FPT[f] = S.FPHI[f] = S.FNU[f] = 0; S.EPT[f] = 0; }
        for (int e = 0; e < O.ne; e++) S.EPT[e] = (1 << O.ea[e]) | (1 << O.eb[e]);
        for (int f = 0; f < O.nf; f++) {
            int fm = (1 << O.fa[f]) | (1 << O.fb[f]); S.FPT[f] = fm;
            for (int x = 0; x < 12; x++) { if (fm >> C.phi[x] & 1) S.FPHI[f] |= 1 << x; if (fm >> O.nu[x] & 1) S.FNU[f] |= 1 << x; }
        }
        for (int k = 0; k < nl; k++) {
            int l = S.lab[k], lb = (1 << LA[l]) | (1 << LB[l]);
            for (int e = 0; e < 64; e++) {
                S.ZB0[k][e] = S.ZB1[k][e] = S.ZS0[k][e] = S.ZS1[k][e] = S.ZC1[k][e] = S.ZC2[k][e] = 0;
                if (e >= O.ne) continue;
                int em = (1 << O.ea[e]) | (1 << O.eb[e]);
                for (int R = 0; R < 12; R++) { int base = ((lb >> R & 1) ? 1 : 2) - (lb >> (R ^ 1) & 1) - (em >> R & 1); if (base == 0) S.ZB0[k][e] |= 1 << R; if (base == 1) S.ZB1[k][e] |= 1 << R; }
                for (int Sx = 0; Sx < 12; Sx++) { int base = ((em >> Sx & 1) ? 1 : 2) - (lb >> Sx & 1) - (em >> O.mu[Sx] & 1); if (base == 0) S.ZS0[k][e] |= 1 << Sx; if (base == 1) S.ZS1[k][e] |= 1 << Sx; }
                for (int T = 0; T < 12; T++) { int c = (lb >> T & 1) + (em >> C.phinv[T] & 1); if (c == 1) S.ZC1[k][e] |= 1 << T; if (c == 2) S.ZC2[k][e] |= 1 << T; }
            }
        }
    }
    if (S.usecache) S.build_cache(s0);
    for (int h = 0; h < 2; h++) for (int z = 0; z < 64; z++) {
        u64 r = 0, c = 0; for (int b = 0; b < 6; b++) if (z >> b & 1) { r |= O.ERM[6 * h + b]; c |= O.FCM[6 * h + b]; }
        S.RMT[h][z] = r; S.CMT[h][z] = c;
    }
    bool r = S.rec(0);
    nodes = S.nodes;
    RELAXSTAT[0] += S.nrelax; RELAXSTAT[1] += S.nrelaxfail;
    return r ? 1 : (S.limit ? 2 : 0);
}
// ---------------------------------------------------------------- driver
static double tnow() { timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static void star_labels(int P, vector<int>& labs) { labs.clear(); for (int l = 0; l < NL; l++) if (LA[l] == P || LB[l] == P) labs.push_back(l); }
static bool read_cfg(const char* line, int& x, int& b, int* mu, int* nu, int* phi) {
    vector<int> v; const char* s = line; char* ep;
    while (*s && *s != '|') { long t = strtol(s, &ep, 10); if (ep == s) { s++; continue; } v.push_back((int)t); s = ep; }
    if (v.size() != 38) return false;
    x = v[0]; b = v[1];
    for (int i = 0; i < 12; i++) { mu[i] = v[2 + i]; nu[i] = v[14 + i]; phi[i] = v[26 + i]; }
    return true;
}
int main(int argc, char** argv) {
    init_geometry(); init_simd();
    if (argc < 3) {
        fprintf(stderr, "usage: fast22p pipe|sub|stars file|- [exact=1] [ocn=0|1|2] [selftest=1] [deg=1] [disc=1] [lim=N] [prof=1] [flush=0]\n"
                        "  production: fast22p pipe file|- ocn=1   (verdicts SIGN RANK DISC EMPTY INFEASIBLE ESCALATE, see header)\n"
                        "  test-only: testsub=k (search only the first k labels of each star, degree constraints off: a relaxation)\n"
                        "  default = fast mode (relaxed probes, fused depth-1 children, r02 degree checks at depth>=2), ocn=0:\n"
                        "           exactly r02's constraint problem\n"
                        "  exact=1: r02 rule set at every node, no relaxed probes (node counts identical to r02)\n"
                        "  ocn=1: + outer-common-neighbour option filter; ocn=2: + adjacency filter (sound, stronger than r02)\n"
                        "  selftest=1: check every fused child and every relaxed refutation against the exact computation\n"
                        "  test-only: xnorm=mask (extra norm residues), kc=1, pt=1, cache=0, pair=1\n");
        return 1;
    }
    string mode = argv[1];
    static Orb O; static Cfg C;
    FILE* f = strcmp(argv[2], "-") == 0 ? stdin : fopen(argv[2], "r"); if (!f) { fprintf(stderr, "no file\n"); return 1; }
    bool deg = true, disc = true, prof = false, exact = false; long nodelimit = 50000000L; int ocn = 0, testsub = 0; bool lineflush = true;
    for (int a = 3; a < argc; a++) {
        string s = argv[a];
        if (s.rfind("deg=", 0) == 0) deg = atoi(s.c_str() + 4);
        else if (s.rfind("disc=", 0) == 0) disc = atoi(s.c_str() + 5);
        else if (s.rfind("lim=", 0) == 0) nodelimit = atol(s.c_str() + 4);
        else if (s.rfind("ocn=", 0) == 0) ocn = atoi(s.c_str() + 4);
        else if (s.rfind("exact=", 0) == 0) exact = atoi(s.c_str() + 6);
        else if (s.rfind("prof=", 0) == 0) prof = atoi(s.c_str() + 5);
        else if (s.rfind("pair=", 0) == 0) ENG.pairmode = atoi(s.c_str() + 5);
        else if (s.rfind("cache=", 0) == 0) ENG.usecache = atoi(s.c_str() + 6);
        else if (s.rfind("xnorm=", 0) == 0) XNORM = atoi(s.c_str() + 6);
        else if (s.rfind("selftest=", 0) == 0) SELFTEST = atoi(s.c_str() + 9);
        else if (s.rfind("kc=", 0) == 0) ENG.usekc = atoi(s.c_str() + 3);
        else if (s.rfind("pt=", 0) == 0) ENG.usept = atoi(s.c_str() + 3);
        else if (s.rfind("testsub=", 0) == 0) testsub = atoi(s.c_str() + 8);
        else if (s.rfind("flush=", 0) == 0) lineflush = atoi(s.c_str() + 6);
    }
    if (lineflush) setvbuf(stdout, nullptr, _IOLBF, 1 << 16);   // one line per configuration, visible at once (pipes)
    long nInf1 = 0, nInfK = 0, nEsc = 0;
    const int flags = ocn >= 2 ? 24 : (ocn == 1 ? 8 : 0);
    const int dchk = exact ? 0 : 2; const bool relax = !exact, fuse = !exact;
    if (mode == "sub") deg = false;
    char line[4096]; int cfg = 0; int lastmu[12] = {-1}, lastnu[12] = {-1};
    long totnodes = 0, nsearch = 0; double ttot = 0;
    while (fgets(line, sizeof line, f)) {
        int x, b, mu[12], nu[12], phi[12];
        if (!read_cfg(line, x, b, mu, nu, phi)) continue;
        cfg++;
        if (memcmp(mu, lastmu, sizeof mu) || memcmp(nu, lastnu, sizeof nu)) { prep_orbit(O, mu, nu); memcpy(lastmu, mu, sizeof mu); memcpy(lastnu, nu, sizeof nu); }
        if (mode == "sub") {   // identical semantics to r02 `verify cfg labels l1,l2,..` (deg off)
            const char* bar = strchr(line, '|'); vector<int> labs;
            if (bar) { const char* s = bar + 1; char* ep; while (*s) { long t = strtol(s, &ep, 10); if (ep == s) { s++; continue; } labs.push_back((int)t); s = ep; } }
            for (int i = 0; i < 12; i++) { C.phi[i] = phi[i]; C.phinv[phi[i]] = i; }
            if (!sign_valid(O, C)) { printf("cfg %d: SIGN\n", cfg); continue; }
            if (!invertG(O, C)) { printf("cfg %d: NOTRANK22\n", cfg); continue; }
            build_tables(O, C); int rf; long tot = gen_options(O, C, rf);
            bool empty = false; for (int l : labs) if (C.nopt[l] == 0) empty = true;
            if (empty) { printf("cfg %d: EMPTY opts=%ld\n", cfg, tot); continue; }
            long nodes; int r = engine_search(O, C, labs, 0, false, flags & 8, 0, false, false, nodelimit, nodes);
            printf("cfg %d: %s opts=%ld nodes=%ld\n", cfg, r == 0 ? "INFEASIBLE" : (r == 1 ? "FEASIBLE" : (r == 2 ? "LIMIT" : "BADINPUT")), tot, nodes);
            continue;
        }
        if (mode == "ocndump") {   // per (label, e): f-pairs allowed by the OCN option filter (for independent checking)
            for (int i = 0; i < 12; i++) { C.phi[i] = phi[i]; C.phinv[phi[i]] = i; }
            printf("CFG %d %d", x, b); for (int i = 0; i < 12; i++) printf(" %d", mu[i]); for (int i = 0; i < 12; i++) printf(" %d", nu[i]); for (int i = 0; i < 12; i++) printf(" %d", phi[i]); printf("\n");
            for (int l = 0; l < NL; l++) for (int e = 0; e < O.ne; e++) printf("%d %d %d %d %llu\n", LA[l], LB[l], O.ea[e], O.eb[e], (unsigned long long)ocn_allowed(O, C, l, e));
            printf("FPAIRS"); for (int f = 0; f < O.nf; f++) printf(" %d,%d", O.fa[f], O.fb[f]); printf("\n");
            continue;
        }
        if (mode == "zdump") {   // OCN2 saturated sets of every option of every star (independent checking)
            for (int i = 0; i < 12; i++) { C.phi[i] = phi[i]; C.phinv[phi[i]] = i; }
            if (!sign_valid(O, C) || !invertG(O, C)) continue;
            build_tables(O, C); int rf; gen_options(O, C, rf);
            printf("CFG %d %d", x, b); for (int i = 0; i < 12; i++) printf(" %d", mu[i]); for (int i = 0; i < 12; i++) printf(" %d", nu[i]); for (int i = 0; i < 12; i++) printf(" %d", phi[i]); printf("\n");
            for (int P = 0; P < 12; P += 5) {
                vector<int> labs; star_labels(P, labs); long nodes;
                ENG.nodelimit = 0;   // only the per-search tables are needed: run with node limit 1
                engine_search(O, C, labs, P, true, 24, 2, true, true, 1, nodes);
                for (int k = 0; k < 10; k++) for (int e = 0; e < O.ne; e++) { u64 m = C.optm[labs[k]][e] & ocn_allowed(O, C, labs[k], e); while (m) { int f = __builtin_ctzll(m); m &= m - 1;
                    u32 zr, zx, zy; ENG.ocn2_sets(k, e, f, zr, zx, zy);
                    printf("%d %d %d %d %d %d %d %u %u %u\n", LA[labs[k]], LB[labs[k]], O.ea[e], O.eb[e], O.fa[f], O.fb[f], P, zr, zx, zy); } }
            }
            continue;
        }
        if (mode == "stars") {
            for (int i = 0; i < 12; i++) { C.phi[i] = phi[i]; C.phinv[phi[i]] = i; }
            if (!sign_valid(O, C) || !invertG(O, C) || (disc && !(C.det == 3 || C.det == 5 || C.det == 6))) continue;
            build_tables(O, C); int rf; gen_options(O, C, rf);
            int bestP = 0; double bestS = 1e300; bool emptyStar = false; double sc[12];
            for (int P = 0; P < 12; P++) { sc[P] = 0; bool emp = false; for (int l = 0; l < NL; l++) if (LA[l] == P || LB[l] == P) { if (C.nopt[l] == 0) emp = true; sc[P] += log2(C.nopt[l] + 1.0); }
                if (emp) { emptyStar = true; break; } if (sc[P] < bestS) { bestS = sc[P]; bestP = P; } }
            if (emptyStar) continue;
            printf("%d %d r02star %d |", x, b, bestP);
            for (int P = 0; P < 12; P++) {
                vector<int> labs; star_labels(P, labs); long nodes; double t0 = tnow();
                int rr = engine_search(O, C, labs, P, true, flags, dchk, relax, fuse, nodelimit, nodes);
                printf(" %d:%s:%ld:%.0f:%.1f", P, rr == 0 ? "I" : (rr == 1 ? "F" : "L"), nodes, (tnow() - t0) * 1e6, sc[P]);
            }
            printf("\n"); fflush(stdout);
            continue;
        }
        memset(STAT, 0, sizeof STAT);
        double t0 = tnow();
        const char* verdict = nullptr; int bestP = -1; long nodes = 0;
        char tried[640]; int tl = 0, ntried = 0; tried[0] = 0;
        for (int i = 0; i < 12; i++) { C.phi[i] = phi[i]; C.phinv[phi[i]] = i; }
        if (!sign_valid(O, C)) verdict = "SIGN";
        else if (!invertG(O, C)) verdict = "RANK";
        else if (disc && !(C.det == 3 || C.det == 5 || C.det == 6)) verdict = "DISC";
        else {
            build_tables(O, C); int rf; gen_options(O, C, rf);
            // r02 star score: sum over the star's labels of log2(options + 1); a star with an empty label proves infeasibility
            double sc[12]; bool emptyStar = false;
            for (int P = 0; P < 12; P++) { sc[P] = 0; bool emp = false; for (int l = 0; l < NL; l++) if (LA[l] == P || LB[l] == P) { if (C.nopt[l] == 0) emp = true; sc[P] += log2(C.nopt[l] + 1.0); }
                if (emp) { emptyStar = true; bestP = P; break; } }
            if (emptyStar) verdict = "EMPTY";
            else {
                int ord[12]; for (int P = 0; P < 12; P++) ord[P] = P;
                stable_sort(ord, ord + 12, [&](int a, int b) { return sc[a] < sc[b]; });   // ord[0] = r02's star (first minimum)
                bestP = ord[0]; nsearch++;
                const bool sdeg = deg && testsub == 0;   // test-only subsets are searched without degree constraints (relaxation)
                for (int k = 0; k < 12 && !verdict; k++) {
                    const int P = ord[k];
                    vector<int> labs; star_labels(P, labs);
                    if (testsub > 0 && testsub < (int)labs.size()) labs.resize(testsub);
                    long nd = 0;
                    const int rr = engine_search(O, C, labs, P, sdeg, flags, dchk, relax, fuse, nodelimit, nd);
                    if (nd > 0) nodes += nd;
                    ntried++;
                    tl += snprintf(tried + tl, sizeof tried - tl, "%s%d:%c:%ld", k ? "," : "", P, rr == 0 ? 'I' : rr == 1 ? 'F' : rr == 2 ? 'L' : 'B', nd);
                    if (rr == 0) { verdict = "INFEASIBLE"; bestP = P; }   // the only way to INFEASIBLE: a refutation
                }
                if (!verdict) { verdict = "ESCALATE"; nEsc++; }
                else if (ntried == 1) nInf1++; else nInfK++;
                totnodes += nodes;
            }
        }
        double us = (tnow() - t0) * 1e6; ttot += us;
        if (prof) {
            printf("%d %d %s star %d nodes %ld depth:", x, b, verdict, bestP, nodes);
            for (int d = 0; d < 12; d++) printf(" %ld", STAT[7][d]);
            printf("\n");
        } else if (verdict[0] == 'E' && verdict[1] == 'S') {
            printf("%d %d ESCALATE star %d nodes %ld us %.1f tried %s cfg %d %d", x, b, bestP, nodes, us, tried, x, b);
            for (int i = 0; i < 12; i++) printf(" %d", mu[i]);
            for (int i = 0; i < 12; i++) printf(" %d", nu[i]);
            for (int i = 0; i < 12; i++) printf(" %d", phi[i]);
            printf("\n");
        } else if (ntried > 1) printf("%d %d %s star %d nodes %ld us %.1f tried %s\n", x, b, verdict, bestP, nodes, us, tried);
        else printf("%d %d %s star %d nodes %ld us %.1f\n", x, b, verdict, bestP, nodes, us);
    }
    fprintf(stderr, "configs %d searched %ld mean nodes/searched %.1f mean us/config %.2f\n", cfg, nsearch, nsearch ? (double)totnodes / nsearch : 0.0, cfg ? ttot / cfg : 0.0);
    if (mode == "pipe") fprintf(stderr, "pipe verdicts after search: INFEASIBLE by r02's star %ld, INFEASIBLE by a later star %ld, ESCALATE %ld\n", nInf1, nInfK, nEsc);
    if (RELAXSTAT[0]) fprintf(stderr, "relaxed probes %.1f per searched config, not refuted %.2f%%\n", (double)RELAXSTAT[0] / max(1L, nsearch), 100.0 * RELAXSTAT[1] / RELAXSTAT[0]);
    if (SELFTEST) fprintf(stderr, "SELFTEST: fused depth-1 children %ld, mismatches vs exact child %ld; relaxed probes %ld, unsound refutations %ld\n", ST_children, ST_childbad, ST_probes, ST_probebad);
#ifdef PHASES
    const char* nm[8] = {"fused: setup", "fused: loop", "fused: post (wiped)", "fused: post+masks", "fused: probes (to end/exact)", "fused: exact subtree", "depth-0 child (+d1 prep)", "depth-1 node event masks"};
    double tt = 0; for (int i = 0; i < 8; i++) tt += PHA[i];
    for (int i = 0; i < 8; i++) fprintf(stderr, "%-30s %9.0f /searched %8.1f cyc each %7.3f Mcyc/searched\n", nm[i], (double)PHN[i] / max(1L, nsearch), PHN[i] ? PHA[i] / PHN[i] : 0, PHA[i] / max(1L, nsearch) / 1e6);
    fprintf(stderr, "timed total %.3f Mcyc/searched; thread-cpu per searched %.3f Mcyc (at 2.3 GHz)\n", tt / max(1L, nsearch) / 1e6, ttot / max(1L, nsearch) * 2300.0 / 1e6);
#endif
    return 0;
}
