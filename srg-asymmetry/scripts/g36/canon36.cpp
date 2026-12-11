// canon36.cpp -- canonical form of arbitrary configurations under Gamma0 x S3 (r19-enum36), directly from the definition
// (6 S3-images via samp.cpp rot/swap, pair-orbit by tables, minimal K, then minimal key over Stab of the rep pair).
// Usage:  canon36 < file      lines "mu(12) nu(12) phi(12)" -> "x b rank tag phi0..phi11" (same format as enum36 -stream)
//         canon36 -test N     self-tests: invariance under random Gamma0 x S3 moves; r04 triples (t1.txt-style input)
#define main enum36_main
#include "enum36.cpp"
#undef main
struct Canon { int x, b; u8 phi[12]; };
static Canon canon_of(const u8* mu, const u8* nu, const u8* phi){
  u8 im[6][3][12]; memcpy(im[0][0], mu, 12); memcpy(im[0][1], nu, 12); memcpy(im[0][2], phi, 12);
  swap_ref(mu, nu, phi, im[1][0], im[1][1], im[1][2]);
  rot_ref(mu, nu, phi, im[2][0], im[2][1], im[2][2]);
  swap_ref(im[2][0], im[2][1], im[2][2], im[3][0], im[3][1], im[3][2]);
  rot_ref(im[1][0], im[1][1], im[1][2], im[4][0], im[4][1], im[4][2]);
  swap_ref(im[4][0], im[4][1], im[4][2], im[5][0], im[5][1], im[5][2]);
  int bestK = INT_MAX; u64 bestkey = ~0ULL; Canon C{};
  for (int t = 0; t < 6; t++){
    int g; int pid = pairid(im[t][0], im[t][1], g); int K = KEYO[pid]; if (K > bestK) continue;
    int x = PO_X[pid], b = PO_B[pid]; const u8* nur = MAT[BREP[x][b]].data();
    u8 f2[12]; conjp(G0[g].data(), im[t][2], f2);
    for (int h : STABX[x]){ u8 t2[12]; conjp(G0[h].data(), nur, t2); if (memcmp(t2, nur, 12)) continue;   // h in Stab(rep pair)
      u8 f3[12]; conjp(G0[h].data(), f2, f3); u64 k = keyof(f3, nur);
      if (K < bestK || k < bestkey){ bestK = K; bestkey = k; C.x = x; C.b = b; memcpy(C.phi, f3, 12); } }
  }
  return C;
}
int main(int argc, char** argv){
  build_basic(12); DataFile D; if (!load_datafile("two_star_dfs_all.dat", D)){ fprintf(stderr, "no data\n"); return 1; } build_orbits(&D);
  if (argc > 2 && string(argv[1]) == "-test"){
    long N = atol(argv[2]); mt19937_64 rng(99); long bad = 0;
    for (long it = 0; it < N; it++){
      u8 mu[12], nu[12], phi[12]; int idx[12]; iota(idx, idx + 12, 0);
      shuffle(idx, idx + 12, rng); for (int e = 0; e < 6; e++){ mu[idx[2*e]] = idx[2*e+1]; mu[idx[2*e+1]] = idx[2*e]; }
      shuffle(idx, idx + 12, rng); for (int e = 0; e < 6; e++){ nu[idx[2*e]] = idx[2*e+1]; nu[idx[2*e+1]] = idx[2*e]; }
      shuffle(idx, idx + 12, rng); for (int i = 0; i < 12; i++) phi[i] = idx[i];
      Canon A = canon_of(mu, nu, phi);
      // random move: g in Gamma0 then a random word of length <= 4 in swap/rot
      const u8* g = G0[rng() % NG0].data(); u8 m2[12], n2[12], p2[12]; conjp(g, mu, m2); conjp(g, nu, n2); conjp(g, phi, p2);
      int w = rng() % 5; for (int k = 0; k < w; k++){ u8 a[12], c[12], d[12]; if (rng() & 1) swap_ref(m2, n2, p2, a, c, d); else rot_ref(m2, n2, p2, a, c, d); memcpy(m2, a, 12); memcpy(n2, c, 12); memcpy(p2, d, 12); }
      Canon B = canon_of(m2, n2, p2);
      if (A.x != B.x || A.b != B.b || memcmp(A.phi, B.phi, 12)) bad++;
    }
    printf("CANON invariance test: %ld random configurations x random Gamma0 x S3 moves, mismatches %ld\n", N, bad); return 0;
  }
  int v[36];
  while (true){ bool ok = true; for (int i = 0; i < 36; i++) if (scanf("%d", &v[i]) != 1){ ok = false; break; } if (!ok) break;
    u8 mu[12], nu[12], phi[12]; for (int i = 0; i < 12; i++){ mu[i] = v[i]; nu[i] = v[12+i]; phi[i] = v[24+i]; }
    Canon C = canon_of(mu, nu, phi); const u8* mr = MX[C.x].data(); const u8* nr = MAT[BREP[C.x][C.b]].data();
    int r, d; rankdisc_ref(mr, nr, C.phi, r, d); int tag = r == 22 ? (d == 1 ? 1 : 0) : r == 21 ? 2 : r == 20 ? 3 : 4;
    printf("%d %d %d %s", C.x, C.b, r, TAGN[tag]); for (int i = 0; i < 12; i++) printf(" %d", C.phi[i]); printf("%s\n", sign_closed(mr, nr, C.phi) ? "" : "  (sign-invalid)");
  }
}
