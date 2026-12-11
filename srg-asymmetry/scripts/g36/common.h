// common.h -- basic objects shared by enum36.cpp and bf36.cpp (r19-enum36).
// Points 0..NP-1 (NP = 2*NL), partner B(P) = P^1.  Matchings = fixed-point-free involutions (arrays).
// Gamma0 = S_NL wr Z2 = centraliser of B, acting by simultaneous conjugation.
// No orbit tables here (bf36 builds its own, independently of enum36).
#pragma once
#include <bits/stdc++.h>
using namespace std;
typedef uint8_t u8; typedef uint16_t u16; typedef uint32_t u32; typedef uint64_t u64;
typedef array<u8,12> A12;

static int NP = 12, NL = 6;
static const int inv7[7] = {0,1,4,5,2,3,6};
static const int issq7[7] = {0,1,1,0,1,0,0};
static inline int md7(int a){ a %= 7; return a < 0 ? a + 7 : a; }

static inline void conjp(const u8* g, const u8* p, u8* r){ for (int i = 0; i < NP; i++) r[g[i]] = g[p[i]]; } // r = g p g^-1
static inline void invp(const u8* p, u8* r){ for (int i = 0; i < NP; i++) r[p[i]] = (u8)i; }
static inline void compp(const u8* a, const u8* b, u8* r){ for (int i = 0; i < NP; i++) r[i] = a[b[i]]; }   // r = a o b

// ---------------- matchings, in rank order ----------------
static vector<A12> MAT; static int NMAT;
static void genmat_rec(A12& a, unsigned used){
  unsigned full = (1u << NP) - 1; if (used == full){ MAT.push_back(a); return; }
  int i = __builtin_ctz(~used);
  for (int j = i + 1; j < NP; j++) if (!(used >> j & 1)){ a[i] = j; a[j] = i; genmat_rec(a, used | 1u << i | 1u << j); }
}
// rank = lexicographic order of (partner of smallest point, partner of next unmatched point, ...)
static inline int mrank(const u8* m){
  unsigned rem = (1u << NP) - 1; int r = 0;
  for (int k = 0; k < NL - 1; k++){
    int a = __builtin_ctz(rem); rem ^= 1u << a; int b = m[a];
    int pos = __builtin_popcount(rem & ((1u << b) - 1)); rem ^= 1u << b; r = r * (NP - 1 - 2 * k) + pos;
  }
  return r;
}

// ---------------- Gamma0 ----------------
static vector<A12> G0; static vector<int> G0INV; static int NG0;
static int g0index(const u8* g){
  int pi[6], f = 0; for (int j = 0; j < NL; j++){ pi[j] = g[2*j] >> 1; f |= (g[2*j] & 1) << j; }
  int r = 0; for (int j = 0; j < NL; j++){ int c = 0; for (int l = j + 1; l < NL; l++) if (pi[l] < pi[j]) c++; r = r * (NL - j) + c; }
  return r * (1 << NL) + f;
}
static void build_G0(){
  G0.clear(); int pi[6]; for (int j = 0; j < NL; j++) pi[j] = j;
  do { for (int f = 0; f < (1 << NL); f++){ A12 g{}; for (int j = 0; j < NL; j++) for (int s = 0; s < 2; s++) g[2*j+s] = 2*pi[j] + (s ^ ((f >> j) & 1)); G0.push_back(g); } }
  while (next_permutation(pi, pi + NL));
  NG0 = G0.size(); G0INV.resize(NG0);
  for (int i = 0; i < NG0; i++){ if (g0index(G0[i].data()) != i){ fprintf(stderr, "g0index mismatch\n"); exit(1); }
    u8 t[12]; invp(G0[i].data(), t); G0INV[i] = g0index(t); }
}
static int g0compose(int a, int b){ u8 t[12]; compp(G0[a].data(), G0[b].data(), t); return g0index(t); } // a o b

// ---------------- partitions / transport types ----------------
static vector<vector<int>> PARTS; static map<vector<int>, int> PID;
static void genparts(int n, int mx, vector<int>& cur){
  if (n == 0){ PID[cur] = PARTS.size(); PARTS.push_back(cur); return; }
  for (int k = min(n, mx); k >= 1; k--){ cur.push_back(k); genparts(n - k, k, cur); cur.pop_back(); }
}
static int mtype_slow(const u8* m){ // cycle partition (in lines) of B u m, index in PARTS (python code99_mech order)
  int par[6]; for (int j = 0; j < NL; j++) par[j] = j;
  function<int(int)> f = [&](int x){ return par[x] == x ? x : par[x] = f(par[x]); };
  for (int i = 0; i < NP; i++) par[f(i/2)] = f(m[i]/2);
  int sz[6] = {0}; for (int j = 0; j < NL; j++) sz[f(j)]++;
  vector<int> v; for (int j = 0; j < NL; j++) if (sz[j]) v.push_back(sz[j]);
  sort(v.rbegin(), v.rend()); return PID.at(v);
}
static vector<int> MTYPE;
static void build_basic(int np){
  NP = np; NL = np / 2; MAT.clear(); A12 a{}; genmat_rec(a, 0); NMAT = MAT.size();
  for (int i = 0; i < NMAT; i++) if (mrank(MAT[i].data()) != i){ fprintf(stderr, "mrank mismatch\n"); exit(1); }
  build_G0(); PARTS.clear(); PID.clear(); vector<int> cur; genparts(NL, NL, cur);
  MTYPE.resize(NMAT); for (int i = 0; i < NMAT; i++) MTYPE[i] = mtype_slow(MAT[i].data());
}

// ---------------- data file (NP = 12) ----------------
static int P0[24][24];
struct DataFile { int nx; vector<A12> MX; vector<int> xty, xst; vector<vector<A12>> MB; vector<vector<int>> MBT, MBSZ; };
static bool load_datafile(const char* path, DataFile& D){
  FILE* f = fopen(path, "r"); if (!f) return false;
  for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) if (fscanf(f, "%d", &P0[i][j]) != 1) return false;
  if (fscanf(f, "%d", &D.nx) != 1) return false;
  D.MX.resize(D.nx); D.xty.resize(D.nx); D.xst.resize(D.nx); D.MB.resize(D.nx); D.MBT.resize(D.nx); D.MBSZ.resize(D.nx);
  for (int x = 0; x < D.nx; x++){
    int pr[12], nb; for (int j = 0; j < 12; j++) if (fscanf(f, "%d", &pr[j]) != 1) return false;
    if (fscanf(f, "%d %d %d", &D.xty[x], &D.xst[x], &nb) != 3) return false;
    for (int e = 0; e < 6; e++){ D.MX[x][pr[2*e]] = pr[2*e+1]; D.MX[x][pr[2*e+1]] = pr[2*e]; }
    D.MB[x].resize(nb); D.MBT[x].resize(nb); D.MBSZ[x].resize(nb);
    for (int b = 0; b < nb; b++){
      int q[12]; for (int j = 0; j < 12; j++) if (fscanf(f, "%d", &q[j]) != 1) return false;
      if (fscanf(f, "%d %d", &D.MBT[x][b], &D.MBSZ[x][b]) != 2) return false;
      for (int e = 0; e < 6; e++){ D.MB[x][b][q[2*e]] = q[2*e+1]; D.MB[x][b][q[2*e+1]] = q[2*e]; }
    }
  }
  fclose(f); return true;
}

// ---------------- reference routines (from r04-symmetry/samp.cpp) ----------------
static int pvalf(int a, int b){ // labels of 24 vertices: (0,side),(P/2+1,P%2)
  int la[2][2] = {{0, a < 12 ? 0 : 1}, {(a%12)/2+1, (a%12)%2}}, lb[2][2] = {{0, b < 12 ? 0 : 1}, {(b%12)/2+1, (b%12)%2}};
  int s = 4; for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) if (la[i][0] == lb[j][0]) s += 4 + 2*((la[i][1]==0?1:-1)*(lb[j][1]==0?1:-1));
  return md7(s);
}
// Lemma 10.5 signs (samp.cpp signvalid, generic NP)
static bool signvalid_ref(const u8* mu, const u8* nu, const u8* phi){
  u8 pi[12]; invp(phi, pi);
  for (int y = 0; y < NP; y++) for (int S = 0; S < NP; S++){
    int nx, ny; if (S == y){ nx = ny = 1 - (phi[S] == S); }
    else { nx = 2 - (S == (y^1)) - (mu[S] == y) - (phi[S] == y); ny = 2 - (S == (y^1)) - (nu[S] == y) - (pi[S] == y); }
    if (nx < 0 || ny < 0) return false; }
  for (int S = 0; S < NP; S++) for (int T = 0; T < NP; T++){
    int kt = (phi[S] == T) ? 1 - (S == T) : 2 - (S == T) - (phi[mu[S]] == T) - (phi[S] == nu[T]); if (kt < 0) return false; }
  return true;
}
// rank and disc of the 24x24 Gram (samp.cpp rankdisc, with P0 from the data file); disc 1 square, 0 nonsquare, -1 n/a
static void rankdisc_ref(const u8* mu, const u8* nu, const u8* phi, int& r, int& disc){
  int G[24][24]; int A[24][24] = {{0}};
  for (int p = 0; p < 12; p++){ A[p][mu[p]] = 1; A[12+p][12+nu[p]] = 1; A[p][12+phi[p]] = A[12+phi[p]][p] = 1; }
  for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) G[i][j] = (i == j) ? 5 : md7(1 - 2*A[i][j] - P0[i][j]);
  int M[24][24]; memcpy(M, G, sizeof M); int piv[24]; r = 0;
  for (int cc = 0; cc < 24 && r < 24; cc++){ int pv = -1; for (int i = r; i < 24; i++) if (M[i][cc]){ pv = i; break; } if (pv < 0) continue;
    if (pv != r) for (int j = 0; j < 24; j++) swap(M[r][j], M[pv][j]);
    int iv = inv7[M[r][cc]]; for (int j = 0; j < 24; j++) M[r][j] = M[r][j]*iv%7;
    for (int i = 0; i < 24; i++) if (i != r && M[i][cc]){ int f = M[i][cc]; for (int j = 0; j < 24; j++) M[i][j] = md7(M[i][j] - f*M[r][j]); }
    piv[r++] = cc; }
  disc = -1; if (r >= 20){ int D[24][24]; for (int i = 0; i < r; i++) for (int j = 0; j < r; j++) D[i][j] = G[piv[i]][piv[j]];
    int det = 1; for (int cc = 0; cc < r; cc++){ int pv = -1; for (int i = cc; i < r; i++) if (D[i][cc]){ pv = i; break; } if (pv < 0){ det = 0; break; }
      if (pv != cc){ for (int j = 0; j < r; j++) swap(D[cc][j], D[pv][j]); det = md7(-det); } det = det*D[cc][cc]%7; int iv = inv7[D[cc][cc]];
      for (int i = cc + 1; i < r; i++) if (D[i][cc]){ int f = D[i][cc]*iv%7; for (int j = cc; j < r; j++) D[i][j] = md7(D[i][j] - f*D[cc][j]); } }
    disc = det ? issq7[det] : -2; }
}
// samp.cpp rot / swap (generic NP): rot(mu,nu,phi) = (s B s^-1, s phi^-1 nu phi s^-1, s phi^-1 s^-1), s mu s^-1 = B
static void rot_ref(const u8* mu, const u8* nu, const u8* phi, u8* mu2, u8* nu2, u8* phi2){
  u8 sg[12]; int e = 0; for (int a = 0; a < NP; a++) if (mu[a] > a){ sg[a] = 2*e; sg[mu[a]] = 2*e+1; e++; }
  u8 B[12]; for (int i = 0; i < NP; i++) B[i] = i^1; u8 pi[12]; invp(phi, pi); u8 t[12], nx[12]; compp(pi, nu, t); compp(t, phi, nx);
  conjp(sg, B, mu2); conjp(sg, nx, nu2); conjp(sg, pi, phi2);
}
static void swap_ref(const u8* mu, const u8* nu, const u8* phi, u8* mu2, u8* nu2, u8* phi2){
  for (int i = 0; i < NP; i++){ mu2[i] = nu[i]; nu2[i] = mu[i]; } invp(phi, phi2);
}
static u64 mix64(u64 z){ z += 0x9e3779b97f4a7c15ULL; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }
// order-independent leaf checksum term: sum over leaves of mix64(x,b,phi packed in nibbles)
static inline u64 packphi(const u8* phi){ u64 p = 0; for (int i = 0; i < NP; i++) p |= (u64)phi[i] << (4*i); return p; }
static inline u64 leafhash2(int x, int b, u64 packed){ return mix64((((u64)x * 4096 + b) << 48) ^ packed); }
static inline u64 leafhash(int x, int b, const u8* phi){ return leafhash2(x, b, packphi(phi)); }
