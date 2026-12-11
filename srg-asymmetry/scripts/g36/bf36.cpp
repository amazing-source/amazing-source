// bf36.cpp -- brute-force validator for enum36 (r19-enum36).  Independent of enum36's orbit machinery:
//  * pair-orbit ids from a BFS over ALL pairs of matchings under 3 generators of Gamma0 (no ROW/G1 tables);
//  * (x,b) labels: x = type of the first matching's rep MX[x], b = order of first appearance of (MX[x], m), m by rank;
//  * S3 images by samp.cpp's rot/swap (rot_ref/swap_ref), not enum36's cycle-shift elements;
//  * classes found by closure (visited bitmap over every phi), not by canonicity tests.
// Canonical rep of a class (the definition enum36 implements): minimal K(pair-orbit) over the class, then minimal
// key(phi) among class members sitting exactly on that orbit's rep pair; key = (rank phi^-1 nu phi, phi(A_0..)).
// Modes:  bf36 -n NP full                    all configurations (NP = 6, 8): per-orbit counts of owned classes
//         bf36 [-n NP] orbit x b [...]       class closure inside Omega_omega = {(mu_rep, nu_rep, phi)} (any NP)
// Output per orbit: classes owned (all / sign-valid), tag tallies of sign-valid ones (NP=12, samp.cpp rankdisc),
// checksums (sum of leafhash over sign-valid reps; over all reps) -- directly comparable with enum36 [-nosign].
#include "common.h"

static vector<u16> PIDT;          // pair-orbit id of (m1,m2), index m1*NMAT+m2
static int NPO_bf;
static vector<int> LAB_X, LAB_B, LISTED_bf, KEY_bf; static vector<A12> MXb; static vector<vector<int>> REPB; // REPB[x][b] = rep matching index
static vector<int> OFFb;
static A12 GEN[3]; static int NGEN = 3; static long SIGN_NONINV = 0;

static void make_gens(){ // transposition of lines 0,1 ; NL-cycle of lines ; flip of line 0
  for (int i = 0; i < NP; i++){ GEN[0][i] = i; GEN[1][i] = i; GEN[2][i] = i; }
  GEN[0][0] = 2; GEN[0][1] = 3; GEN[0][2] = 0; GEN[0][3] = 1;
  for (int j = 0; j < NL; j++){ GEN[1][2*j] = 2*((j+1)%NL); GEN[1][2*j+1] = 2*((j+1)%NL)+1; }
  GEN[2][0] = 1; GEN[2][1] = 0;
}
static void build_pid(){
  PIDT.assign((size_t)NMAT * NMAT, 0xFFFF); NPO_bf = 0; vector<int> q;
  for (size_t st = 0; st < PIDT.size(); st++) if (PIDT[st] == 0xFFFF){
    int id = NPO_bf++; PIDT[st] = id; q.clear(); q.push_back(st);
    for (size_t h = 0; h < q.size(); h++){ int m1 = q[h] / NMAT, m2 = q[h] % NMAT;
      for (int g = 0; g < NGEN; g++){ u8 a[12], b[12]; conjp(GEN[g].data(), MAT[m1].data(), a); conjp(GEN[g].data(), MAT[m2].data(), b);
        size_t c = (size_t)mrank(a) * NMAT + mrank(b); if (PIDT[c] == 0xFFFF){ PIDT[c] = id; q.push_back(c); } } }
  }
}
static void build_labels(DataFile* D){
  int nx = PARTS.size(); MXb.assign(nx, A12{});
  if (D) MXb = D->MX; else { vector<int> got(nx, 0); for (int m = 0; m < NMAT; m++) if (!got[MTYPE[m]]){ got[MTYPE[m]] = 1; MXb[MTYPE[m]] = MAT[m]; } }
  LAB_X.assign(NPO_bf, -1); LAB_B.assign(NPO_bf, -1); REPB.assign(nx, {});
  for (int x = 0; x < nx; x++){ int r1 = mrank(MXb[x].data());
    for (int m = 0; m < NMAT; m++){ int id = PIDT[(size_t)r1 * NMAT + m]; if (LAB_X[id] < 0){ LAB_X[id] = x; LAB_B[id] = REPB[x].size(); REPB[x].push_back(m); } } }
  for (int id = 0; id < NPO_bf; id++) if (LAB_X[id] < 0){ fprintf(stderr, "unlabelled orbit\n"); exit(1); }
  OFFb.assign(nx + 1, 0); for (int x = 0; x < nx; x++) OFFb[x+1] = OFFb[x] + REPB[x].size();
  LISTED_bf.assign(NPO_bf, 0); KEY_bf.assign(NPO_bf, 0);
  for (int id = 0; id < NPO_bf; id++){ int x = LAB_X[id], b = LAB_B[id]; int gid = OFFb[x] + b; LISTED_bf[id] = MTYPE[REPB[x][b]] >= x; KEY_bf[id] = LISTED_bf[id] ? gid : NPO_bf + gid; }
  if (D) for (int x = 0; x < nx; x++){ if (REPB[x].size() != D->MB[x].size()){ fprintf(stderr, "label count mismatch\n"); exit(1); }
    for (size_t b = 0; b < REPB[x].size(); b++) if (memcmp(MAT[REPB[x][b]].data(), D->MB[x][b].data(), 12)){ fprintf(stderr, "label rep mismatch %d %zu\n", x, b); exit(1); } }
}
static inline int pidof(const u8* m1, const u8* m2){ return PIDT[(size_t)mrank(m1) * NMAT + mrank(m2)]; }
static int FACT[13];
static inline u32 prank(const u8* p){ unsigned rem = (1u << NP) - 1; u32 r = 0;
  for (int i = 0; i < NP; i++){ int c = __builtin_popcount(rem & ((1u << p[i]) - 1)); rem ^= 1u << p[i]; r = r * (NP - i) + c; } return r; }
static void punrank(u32 r, u8* p){ int c[12]; for (int i = NP - 1; i >= 0; i--){ c[i] = r % (NP - i); r /= (NP - i); }
  unsigned rem = (1u << NP) - 1; for (int i = 0; i < NP; i++){ int k = c[i]; unsigned m = rem; while (k--) m &= m - 1; p[i] = __builtin_ctz(m); rem ^= 1u << p[i]; } }
static inline u64 keyb(const u8* phi, const u8* nu){ // key(phi) = (rank(phi^-1 nu phi), phi(A_0), ...)
  u8 pi[12], n1[12]; for (int i = 0; i < NP; i++) pi[phi[i]] = i; for (int i = 0; i < NP; i++) n1[i] = pi[nu[phi[i]]];
  u64 k = mrank(n1); for (int P = 0; P < NP; P++) if (n1[P] > P) k = (k << 4) | phi[P]; return k; }
// the 5 nontrivial S3 images, as words in swap_ref (s) and rot_ref (r): s, r, s r, r s, s r s
static void images5(const u8* mu, const u8* nu, const u8* phi, u8 im[5][3][12]){
  swap_ref(mu, nu, phi, im[0][0], im[0][1], im[0][2]);                     // s
  rot_ref(mu, nu, phi, im[1][0], im[1][1], im[1][2]);                      // r
  swap_ref(im[1][0], im[1][1], im[1][2], im[2][0], im[2][1], im[2][2]);    // s r
  rot_ref(im[0][0], im[0][1], im[0][2], im[3][0], im[3][1], im[3][2]);     // r s
  swap_ref(im[3][0], im[3][1], im[3][2], im[4][0], im[4][1], im[4][2]);    // s r s
}
static u64 TAGSUB = 1;   // -tagsub K: reference rank/disc only for sign-valid reps with leafhash % K == 0 (counts/checksums: all)
static inline u64 taghash(u64 hv, int t){ return mix64(hv ^ (0x9E3779B97F4A7C15ULL * (u64)(t + 1))); }
struct Res { u64 own = 0, own_sv = 0, chk_sv = 0, chk_all = 0, cnt[5] = {0,0,0,0,0}, chk_tag = 0; };
static void tally(Res& R, int x, int b, const u8* mu, const u8* nu, const u8* phi){
  u64 hv = leafhash(x, b, phi);
  R.own++; R.chk_all += hv;
  if (!signvalid_ref(mu, nu, phi)) return;
  R.own_sv++; R.chk_sv += hv;
  if (NP == 12 && hv % TAGSUB == 0){ int r, d; rankdisc_ref(mu, nu, phi, r, d); int t = r == 22 ? (d == 1 ? 1 : 0) : r == 21 ? 2 : r == 20 ? 3 : 4; R.cnt[t]++; R.chk_tag += taghash(hv, t); }
}
static void print_res(int x, int b, const Res& R, double cpu){
  printf("BF %d %d own_all=%llu own_sv=%llu R22=%llu DISC=%llu R21=%llu R20=%llu R19-=%llu chk_sv=%016llx chk_all=%016llx tagsub=%llu chk_tag=%016llx cpu=%.1f\n", x, b,
    (unsigned long long)R.own, (unsigned long long)R.own_sv, (unsigned long long)R.cnt[0], (unsigned long long)R.cnt[1], (unsigned long long)R.cnt[2], (unsigned long long)R.cnt[3],
    (unsigned long long)R.cnt[4], (unsigned long long)R.chk_sv, (unsigned long long)R.chk_all, (unsigned long long)TAGSUB, (unsigned long long)R.chk_tag, cpu); fflush(stdout);
}

// ---------- orbit mode ----------
static void run_orbit(int x, int b){
  clock_t c0 = clock();
  A12 mu = MXb[x], nu = MAT[REPB[x][b]]; int myid = PIDT[(size_t)mrank(mu.data()) * NMAT + REPB[x][b]]; int Kc = KEY_bf[myid];
  if (!LISTED_bf[myid]){ fprintf(stderr, "not listed\n"); exit(1); }
  // transport map: every pair of the orbit -> element g with g (pair) g^-1 = (mu,nu); BFS from (mu,nu)
  unordered_map<u64, A12> TR; { A12 e{}; for (int i = 0; i < NP; i++) e[i] = i; u64 k0 = (u64)mrank(mu.data()) * NMAT + mrank(nu.data()); TR[k0] = e; vector<u64> q = {k0};
    for (size_t h = 0; h < q.size(); h++){ int m1 = q[h] / NMAT, m2 = q[h] % NMAT; A12 t = TR[q[h]];
      for (int g = 0; g < NGEN; g++){ u8 a[12], c[12]; conjp(GEN[g].data(), MAT[m1].data(), a); conjp(GEN[g].data(), MAT[m2].data(), c);
        u64 k = (u64)mrank(a) * NMAT + mrank(c); if (TR.count(k)) continue; u8 gi[12]; invp(GEN[g].data(), gi); A12 t2{}; compp(t.data(), gi, t2.data()); TR[k] = t2; q.push_back(k); } } }
  // Stab(mu,nu) and a generating set
  vector<A12> stab; for (auto& g : G0){ u8 a[12], c[12]; conjp(g.data(), mu.data(), a); conjp(g.data(), nu.data(), c); if (!memcmp(a, mu.data(), NP) && !memcmp(c, nu.data(), NP)) stab.push_back(g); }
  vector<A12> gens; { set<A12> H; A12 e{}; for (int i = 0; i < NP; i++) e[i] = i; H.insert(e);
    for (auto& g : stab) if (!H.count(g)){ gens.push_back(g); vector<A12> q(H.begin(), H.end()); // closure
        for (size_t h = 0; h < q.size(); h++) for (auto& gg : gens){ A12 c{}; compp(gg.data(), q[h].data(), c.data()); if (H.insert(c).second) q.push_back(c); } } }
  u32 NF = FACT[NP]; vector<u64> vis((NF + 63) / 64, 0);
  auto test_set = [&](u32 r){ u64& w = vis[r >> 6]; u64 m = 1ULL << (r & 63); if (w & m) return false; w |= m; return true; };
  Res R; vector<u32> q; q.reserve(1 << 16); long nclasses = 0;
  for (u32 r0 = 0; r0 < NF; r0++){
    if (!test_set(r0)) continue;
    nclasses++; q.clear(); q.push_back(r0); u64 bestkey = ~0ULL; u32 bestr = 0; bool owned = true;
    for (size_t h = 0; h < q.size(); h++){
      u8 phi[12]; punrank(q[h], phi);
      u64 k = keyb(phi, nu.data()); if (k < bestkey){ bestkey = k; bestr = q[h]; }
      for (auto& g : gens){ u8 p2[12]; conjp(g.data(), phi, p2); u32 rr = prank(p2); if (test_set(rr)) q.push_back(rr); }
      u8 im[5][3][12]; images5(mu.data(), nu.data(), phi, im);
      for (int t = 0; t < 5; t++){ int id = pidof(im[t][0], im[t][1]);
        if (h == 0 && KEY_bf[id] < Kc) owned = false;
        if (h == 0 && signvalid_ref(im[t][0], im[t][1], im[t][2]) != signvalid_ref(mu.data(), nu.data(), phi)) SIGN_NONINV++;
        if (id == myid){ const A12& g = TR.at((u64)mrank(im[t][0]) * NMAT + mrank(im[t][1])); u8 a[12], c[12], p2[12];
          conjp(g.data(), im[t][0], a); conjp(g.data(), im[t][1], c); if (memcmp(a, mu.data(), NP) || memcmp(c, nu.data(), NP)){ fprintf(stderr, "transport error\n"); exit(1); }
          conjp(g.data(), im[t][2], p2); u32 rr = prank(p2); if (test_set(rr)) q.push_back(rr); } }
    }
    if (owned){ u8 phi[12]; punrank(bestr, phi); tally(R, x, b, mu.data(), nu.data(), phi); }
  }
  fprintf(stderr, "orbit %d %d: |Stab|=%zu gens=%zu classes meeting Omega_omega=%ld sign_noninvariant=%ld\n", x, b, stab.size(), gens.size(), nclasses, SIGN_NONINV);
  print_res(x, b, R, double(clock() - c0) / CLOCKS_PER_SEC);
}

// ---------- full mode (small NP) ----------
static void run_full(){
  clock_t c0 = clock(); u32 NF = FACT[NP]; u64 TOT = (u64)NMAT * NMAT * NF; vector<u64> vis((TOT + 63) / 64, 0);
  auto test_set = [&](u64 r){ u64& w = vis[r >> 6]; u64 m = 1ULL << (r & 63); if (w & m) return false; w |= m; return true; };
  map<pair<int,int>, Res> RES; long ncl = 0; vector<u64> q;
  for (u64 c0i = 0; c0i < TOT; c0i++){
    if (!test_set(c0i)) continue; ncl++; q.clear(); q.push_back(c0i);
    int bestK = INT_MAX; u64 bestkey = ~0ULL; u64 bestc = 0; int bestid = -1;
    for (size_t h = 0; h < q.size(); h++){
      u64 c = q[h]; int m1 = c / ((u64)NMAT * NF), m2 = (c / NF) % NMAT; u32 pr = c % NF; u8 phi[12]; punrank(pr, phi);
      const u8* mu = MAT[m1].data(); const u8* nu = MAT[m2].data();
      int id = PIDT[(size_t)m1 * NMAT + m2]; int K = KEY_bf[id];
      if (m1 == mrank(MXb[LAB_X[id]].data()) && m2 == REPB[LAB_X[id]][LAB_B[id]]){ u64 k = keyb(phi, nu); if (K < bestK || (K == bestK && k < bestkey)){ bestK = K; bestkey = k; bestc = c; bestid = id; } }
      for (int g = 0; g < NGEN; g++){ u8 a[12], bb[12], p2[12]; conjp(GEN[g].data(), mu, a); conjp(GEN[g].data(), nu, bb); conjp(GEN[g].data(), phi, p2);
        u64 cc = ((u64)mrank(a) * NMAT + mrank(bb)) * NF + prank(p2); if (test_set(cc)) q.push_back(cc); }
      u8 im[2][3][12]; swap_ref(mu, nu, phi, im[0][0], im[0][1], im[0][2]); rot_ref(mu, nu, phi, im[1][0], im[1][1], im[1][2]);
      for (int t = 0; t < 2; t++){ u64 cc = ((u64)mrank(im[t][0]) * NMAT + mrank(im[t][1])) * NF + prank(im[t][2]); if (test_set(cc)) q.push_back(cc); }
    }
    // the minimal K over the class is attained on a rep pair (every Gamma0-orbit meets its rep pair)
    int x = LAB_X[bestid], b = LAB_B[bestid]; u8 phi[12]; punrank(bestc % NF, phi);
    tally(RES[{x, b}], x, b, MXb[x].data(), MAT[REPB[x][b]].data(), phi);
  }
  Res TOTR; for (auto& kv : RES){ print_res(kv.first.first, kv.first.second, kv.second, 0); TOTR.own += kv.second.own; TOTR.own_sv += kv.second.own_sv; TOTR.chk_sv += kv.second.chk_sv; TOTR.chk_all += kv.second.chk_all; }
  printf("BFTOTAL classes=%ld owned_sum=%llu sv=%llu chk_sv=%016llx chk_all=%016llx cpu=%.1f\n", ncl, (unsigned long long)TOTR.own, (unsigned long long)TOTR.own_sv,
         (unsigned long long)TOTR.chk_sv, (unsigned long long)TOTR.chk_all, double(clock() - c0) / CLOCKS_PER_SEC);
}

int main(int argc, char** argv){
  int np = 12; const char* dat = "two_star_dfs_all.dat"; int ai = 1;
  while (ai < argc && argv[ai][0] == '-'){ string a = argv[ai]; if (a == "-n") np = atoi(argv[++ai]); else if (a == "-d") dat = argv[++ai]; else if (a == "-tagsub") TAGSUB = atoll(argv[++ai]); ai++; }
  FACT[0] = 1; for (int i = 1; i <= 12; i++) FACT[i] = FACT[i-1] * i;
  build_basic(np); make_gens();
  DataFile D; bool hasD = false; if (np == 12){ if (!load_datafile(dat, D)){ fprintf(stderr, "no data\n"); return 1; } hasD = true; }
  clock_t c0 = clock(); build_pid(); build_labels(hasD ? &D : nullptr);
  fprintf(stderr, "NP=%d pair-orbits=%d listed=%d (pid table %.1f s)\n", NP, NPO_bf, (int)count(LISTED_bf.begin(), LISTED_bf.end(), 1), double(clock() - c0) / CLOCKS_PER_SEC);
  string mode = ai < argc ? argv[ai++] : "full";
  if (mode == "full") run_full();
  else if (mode == "orbit"){ while (ai + 1 < argc){ int x = atoi(argv[ai]), b = atoi(argv[ai+1]); ai += 2; run_orbit(x, b); } }
  return 0;
}
