// Rigidity CSP for a line pair at residual dimension m (CODE99 §10).
// If the pair Gram G has rank r = m, the 24 residuals span W_v^perp (non-degenerate), so every outside
// vertex u (60 of them, one per label {P,Q}) has residual z_u fixed by its Gram row b_u against the pair:
//   b_u(w) = 1 - 2[w ~ u] - w0(u).w0(w),   z_u.z_u' = b_u^T G^+ b_u'.
// Necessary conditions (all exact):
//   (R)  b_u ⊥ ker G                           (Lemma 10.4(c): relations vanish at u)
//   (N)  b_u^T G^+ b_u = 5                     (Theorem 4.2(b): norm of a residual)
//   (G)  z_u.z_u' + w0.w0' ∈ {1, -1}, value -1 iff u ~ u'  (Theorem 4.1)
//   (C)  common neighbours inside N(v) ∪ pair: <= 1 if u ~ u', <= 2 otherwise (lambda = 1, mu = 2)
//   (B)  u -> pi(u), u -> pi'(u) are bijections onto the non-adjacent pairs of the two stars (Lemma 10.5)
//   plus the zero filters N_x, N_x', K > 0 of Proposition 10.6.
// For r = m - 1 the pair spans a non-degenerate hyperplane V; z_u = proj + t e (e ⊥ V, e.e = eps), and the
// norm gives t^2 = (5 - |proj|^2)/eps: options double (t = ±tau). eps is the class making disc(V)*eps = delta.
// Search: backtracking with forward checking over the 60 labels.
// Usage: ./rigid configs.txt m [delta: 1 square, -1 nonsquare, 0 = try both] [nodelimit]
//   configs.txt lines: [tag] mu(12) nu(12) phi(12)   (a leading tag token is skipped if 37 numbers)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <array>
#include <bitset>
using namespace std;
static const int P = 7;
static int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
static int issq[7] = {0, 1, 1, 0, 1, 0, 0};   // squares mod 7: 1, 2, 4
static inline int md(int a) { a %= P; return a < 0 ? a + P : a; }
typedef array<int,2> Pt;   // (line, side)
static int pval(const vector<Pt>& l1, const vector<Pt>& l2) {
    int s = 4;
    for (auto& a : l1) for (auto& b : l2) if (a[0] == b[0]) s += 4 + 2 * ((a[1] == 0 ? 1 : -1) * (b[1] == 0 ? 1 : -1));
    return md(s);
}
static Pt pt(int Pp) { return {Pp / 2 + 1, Pp % 2}; }

int rank_and_pivots(vector<vector<int>> M, int ncol, vector<int>& piv) {
    int rows = M.size(), r = 0; piv.clear();
    for (int c = 0; c < ncol && r < rows; c++) {
        int pv = -1; for (int i = r; i < rows; i++) if (M[i][c]) { pv = i; break; }
        if (pv < 0) continue; swap(M[r], M[pv]);
        int iv = inv7[M[r][c]]; for (int j = 0; j < ncol; j++) M[r][j] = M[r][j] * iv % P;
        for (int i = 0; i < rows; i++) if (i != r && M[i][c]) { int f = M[i][c]; for (int j = 0; j < ncol; j++) M[i][j] = md(M[i][j] - f * M[r][j]); }
        piv.push_back(c); r++;
    }
    return r;
}
vector<vector<int>> nullspace(vector<vector<int>> M, int ncol) {
    vector<int> piv; int rows = M.size(), r = 0;
    for (int c = 0; c < ncol && r < rows; c++) {
        int pv = -1; for (int i = r; i < rows; i++) if (M[i][c]) { pv = i; break; }
        if (pv < 0) continue; swap(M[r], M[pv]);
        int iv = inv7[M[r][c]]; for (int j = 0; j < ncol; j++) M[r][j] = M[r][j] * iv % P;
        for (int i = 0; i < rows; i++) if (i != r && M[i][c]) { int f = M[i][c]; for (int j = 0; j < ncol; j++) M[i][j] = md(M[i][j] - f * M[r][j]); }
        piv.push_back(c); r++;
    }
    vector<vector<int>> out; vector<char> isp(ncol, 0); for (int c : piv) isp[c] = 1;
    for (int fc = 0; fc < ncol; fc++) if (!isp[fc]) {
        vector<int> y(ncol, 0); y[fc] = 1;
        for (int i = 0; i < (int)piv.size(); i++) y[piv[i]] = md(-M[i][fc]);
        out.push_back(y);
    }
    return out;
}
// inverse and determinant mod 7
bool inverse(vector<vector<int>> A, vector<vector<int>>& Inv, int& det) {
    int n = A.size(); Inv.assign(n, vector<int>(n, 0)); for (int i = 0; i < n; i++) Inv[i][i] = 1; det = 1;
    for (int c = 0; c < n; c++) {
        int pv = -1; for (int i = c; i < n; i++) if (A[i][c]) { pv = i; break; }
        if (pv < 0) return false;
        if (pv != c) { swap(A[c], A[pv]); swap(Inv[c], Inv[pv]); det = md(-det); }
        det = det * A[c][c] % P;
        int iv = inv7[A[c][c]];
        for (int j = 0; j < n; j++) { A[c][j] = A[c][j] * iv % P; Inv[c][j] = Inv[c][j] * iv % P; }
        for (int i = 0; i < n; i++) if (i != c && A[i][c]) { int f = A[i][c];
            for (int j = 0; j < n; j++) { A[i][j] = md(A[i][j] - f * A[c][j]); Inv[i][j] = md(Inv[i][j] - f * Inv[c][j]); } }
    }
    return true;
}

struct Opt { int e, f; int tsign; vector<int> bJ, hb; int pa, pb, fa, fb; int tn; };
static const int MAXO = 4096;
typedef bitset<MAXO> BS;

int NL; vector<pair<int,int>> LABELS, PAIRS; vector<vector<Opt>> OPTS;
vector<vector<vector<BS>>> COMPAT;   // COMPAT[l][o][l'] = options of l' compatible with (l,o), filled lazily
vector<vector<char>> ROWDONE; int G_r, G_m, G_eps; long G_cpairs, G_ctot;
static int pval(const vector<array<int,2>>& l1, const vector<array<int,2>>& l2);
static array<int,2> pt(int Pp);
void compute_row(int l, int o);
long nodes, nodelimit; bool limit_hit; vector<char> SUBSET; bool SUBMODE = false;
vector<int> pairidx_e_of, pairidx_f_of;

bool search(vector<BS>& dom, vector<char>& assigned, vector<char>& usedE, vector<char>& usedF, int depth, vector<int>& sol) {
    if (++nodes > nodelimit) { limit_hit = true; return false; }
    if (depth == NL) return true;
    if (SUBMODE) { bool all = true; for (int l = 0; l < NL; l++) if (!assigned[l]) { all = false; break; } if (all) return true; }
    // coverage: every non-adjacent pair must remain available for pi (bijection) — checked via counts
    int best = -1, bsz = 1 << 30;
    for (int l = 0; l < NL; l++) if (!assigned[l]) { int c = dom[l].count(); if (c < bsz) { bsz = c; best = l; } }
    if (bsz == 0) return false;
    // onto-ness of pi and pi': each unused pair index must be coverable by some unassigned label
    {
        vector<char> covE(66, 0), covF(66, 0);
        for (int l = 0; l < NL; l++) if (!assigned[l]) {
            for (int o = dom[l]._Find_first(); o < (int)OPTS[l].size(); o = dom[l]._Find_next(o)) { covE[OPTS[l][o].e] = 1; covF[OPTS[l][o].f] = 1; }
        }
        for (int i = 0; i < 66; i++) {
            if (!SUBMODE && pairidx_e_of[i] && !usedE[i] && !covE[i]) return false;
            if (!SUBMODE && pairidx_f_of[i] && !usedF[i] && !covF[i]) return false;
        }
    }
    int l = best; assigned[l] = 1;
    for (int o = dom[l]._Find_first(); o < (int)OPTS[l].size(); o = dom[l]._Find_next(o)) {
        const Opt& op = OPTS[l][o];
        vector<BS> nd = dom; bool ok = true;
        for (int l2 = 0; l2 < NL && ok; l2++) if (!assigned[l2]) {
            if (!ROWDONE[l][o]) compute_row(l, o);
            nd[l2] &= COMPAT[l][o][l2];
            // all-different on e and f
            for (int o2 = nd[l2]._Find_first(); o2 < (int)OPTS[l2].size(); o2 = nd[l2]._Find_next(o2))
                if (OPTS[l2][o2].e == op.e || OPTS[l2][o2].f == op.f) nd[l2].reset(o2);
            if (nd[l2].none()) ok = false;
        }
        if (ok) {
            usedE[op.e] = usedF[op.f] = 1; sol[l] = o;
            if (search(nd, assigned, usedE, usedF, depth + 1, sol)) return true;
            usedE[op.e] = usedF[op.f] = 0;
            if (limit_hit) break;
        }
    }
    assigned[l] = 0;
    return false;
}

void compute_row(int l, int o) {
    COMPAT[l][o].assign(NL, BS());
    const Opt& A1 = OPTS[l][o];
    vector<array<int,2>> lu = {pt(LABELS[l].first), pt(LABELS[l].second)};
    for (int l2 = 0; l2 < NL; l2++) if (l2 != l) {
        vector<array<int,2>> lu2 = {pt(LABELS[l2].first), pt(LABELS[l2].second)};
        int p0 = pval(lu, lu2);
        int shl = 0; for (int a : {LABELS[l].first, LABELS[l].second}) for (int bq : {LABELS[l2].first, LABELS[l2].second}) shl += (a == bq);
        int vNon = (1 - p0 + 7) % 7, vAdj = (-1 - p0 + 14) % 7;
        for (int o2 = 0; o2 < (int)OPTS[l2].size(); o2++) {
            const Opt& B1 = OPTS[l2][o2];
            int val = 0; for (int i = 0; i < G_r; i++) val += A1.bJ[i] * B1.hb[i];
            if (G_r == G_m - 1) val += A1.tsign * B1.tsign * G_eps;
            val %= 7;
            int c = shl + (A1.pa == B1.pa) + (A1.pa == B1.pb) + (A1.pb == B1.pa) + (A1.pb == B1.pb)
                        + (A1.fa == B1.fa) + (A1.fa == B1.fb) + (A1.fb == B1.fa) + (A1.fb == B1.fb);
            bool ok = (val == vNon && c <= 2) || (val == vAdj && c <= 1);
            G_ctot++; if (ok) { COMPAT[l][o][l2].set(o2); G_cpairs++; }
        }
    }
    ROWDONE[l][o] = 1;
}


struct Cand { int o, wx, wy; };
static int PA_, PB_;
static vector<vector<Cand>> CANDS; static vector<int> SUBL;
static long nsnodes, nslimit; static bool nshit;
typedef vector<vector<vector<vector<signed char>>>> T4;
static bool nsdfs(vector<vector<char>>& alive, vector<char>& assigned, vector<char>& usedE, vector<char>& usedF,
                  int depth, int nsub, const T4& V0, const T4& CC, const vector<vector<int>>& PT0, const vector<vector<int>>& SHL) {
    if (++nsnodes > nslimit) { nshit = true; return false; }
    if (depth == nsub) return true;
    int best = -1, bsz = 1 << 30;
    for (int a = 0; a < nsub; a++) if (!assigned[a]) { int c = 0; for (char x : alive[a]) c += x; if (c < bsz) { bsz = c; best = a; } }
    if (bsz == 0) return false;
    int a = best; assigned[a] = 1;
    int l = SUBL[a];
    for (int ci = 0; ci < (int)CANDS[a].size(); ci++) if (alive[a][ci]) {
        const Cand& cd = CANDS[a][ci]; const Opt& op = OPTS[l][cd.o];
        vector<vector<char>> nd = alive; bool ok = true;
        for (int b = 0; b < nsub && ok; b++) if (!assigned[b]) {
            int l2 = SUBL[b]; int vNon = (1 - PT0[a][b] + 7) % 7, vAdj = (-1 - PT0[a][b] + 14) % 7; int any = 0;
            for (int cj = 0; cj < (int)CANDS[b].size(); cj++) if (nd[b][cj]) {
                const Cand& c2 = CANDS[b][cj]; const Opt& o2 = OPTS[l2][c2.o];
                bool good = true;
                if (o2.e == op.e || o2.f == op.f) good = false;
                else {
                    int val = (V0[a][b][cd.o][c2.o] + PA_ * cd.wx * c2.wx + PB_ * cd.wy * c2.wy) % 7;
                    int c = SHL[a][b] + CC[a][b][cd.o][c2.o];
                    good = (val == vNon && c <= 2) || (val == vAdj && c <= 1);
                }
                if (!good) nd[b][cj] = 0; else any = 1;
            }
            if (!any) ok = false;
        }
        if (ok) {
            usedE[op.e] = usedF[op.f] = 1;
            if (nsdfs(nd, assigned, usedE, usedF, depth + 1, nsub, V0, CC, PT0, SHL)) return true;
            usedE[op.e] = usedF[op.f] = 0;
            if (nshit) break;
        }
    }
    assigned[a] = 0; return false;
}
static int nspace_run(int Pa, int Pb, int r, long& nodes_out) {
    PA_ = Pa; PB_ = Pb;
    int nsub = SUBL.size();
    CANDS.assign(nsub, {});
    for (int a = 0; a < nsub; a++) { int l = SUBL[a];
        for (int o = 0; o < (int)OPTS[l].size(); o++) { int tn = OPTS[l][o].tn;
            for (int x = 0; x < 7; x++) for (int y = 0; y < 7; y++) if ((Pa * x * x + Pb * y * y) % 7 == tn) CANDS[a].push_back({o, x, y}); } }
    T4 V0(nsub, vector<vector<vector<signed char>>>(nsub)); T4 CC = V0; vector<vector<int>> PT0(nsub, vector<int>(nsub, 0)), SHL = PT0;
    for (int a = 0; a < nsub; a++) for (int b = 0; b < nsub; b++) if (a != b) {
        int l = SUBL[a], l2 = SUBL[b];
        vector<array<int,2>> lu = {pt(LABELS[l].first), pt(LABELS[l].second)}, lu2 = {pt(LABELS[l2].first), pt(LABELS[l2].second)};
        PT0[a][b] = pval(lu, lu2);
        int shl = 0; for (int x : {LABELS[l].first, LABELS[l].second}) for (int y : {LABELS[l2].first, LABELS[l2].second}) shl += (x == y); SHL[a][b] = shl;
        V0[a][b].assign(OPTS[l].size(), vector<signed char>(OPTS[l2].size())); CC[a][b] = V0[a][b];
        for (int o = 0; o < (int)OPTS[l].size(); o++) for (int o2 = 0; o2 < (int)OPTS[l2].size(); o2++) {
            const Opt& A1 = OPTS[l][o]; const Opt& B1 = OPTS[l2][o2]; int val = 0;
            for (int i = 0; i < r; i++) val += A1.bJ[i] * B1.hb[i];
            V0[a][b][o][o2] = val % 7;
            CC[a][b][o][o2] = (A1.pa == B1.pa) + (A1.pa == B1.pb) + (A1.pb == B1.pa) + (A1.pb == B1.pb) + (A1.fa == B1.fa) + (A1.fa == B1.fb) + (A1.fb == B1.fa) + (A1.fb == B1.fb);
        } }
    vector<vector<char>> alive(nsub); for (int a = 0; a < nsub; a++) alive[a].assign(CANDS[a].size(), 1);
    vector<char> assigned(nsub, 0), uE(66, 0), uF(66, 0);
    nsnodes = 0; nshit = false;
    bool f = nsdfs(alive, assigned, uE, uF, 0, nsub, V0, CC, PT0, SHL);
    nodes_out = nsnodes; return f ? 1 : (nshit ? 2 : 0);
}

vector<vector<int>> DMX; vector<vector<vector<int>>> DMB;
bool load_data(const char* path) {
    FILE* f = fopen(path, "r"); if (!f) return false; int t;
    for (int i = 0; i < 576; i++) if (fscanf(f, "%d", &t) != 1) return false;
    int nx; if (fscanf(f, "%d", &nx) != 1) return false;
    DMX.resize(nx); DMB.resize(nx);
    for (int x = 0; x < nx; x++) {
        int pr[12], ty, st, nb; for (int j = 0; j < 12; j++) if (fscanf(f, "%d", &pr[j]) != 1) return false;
        if (fscanf(f, "%d %d %d", &ty, &st, &nb) != 3) return false;
        DMX[x].assign(12, 0); for (int e = 0; e < 6; e++) { DMX[x][pr[2*e]] = pr[2*e+1]; DMX[x][pr[2*e+1]] = pr[2*e]; }
        DMB[x].resize(nb);
        for (int b = 0; b < nb; b++) {
            int q[12], t2, sz; for (int j = 0; j < 12; j++) if (fscanf(f, "%d", &q[j]) != 1) return false;
            if (fscanf(f, "%d %d", &t2, &sz) != 2) return false;
            DMB[x][b].assign(12, 0); for (int e = 0; e < 6; e++) { DMB[x][b][q[2*e]] = q[2*e+1]; DMB[x][b][q[2*e+1]] = q[2*e]; }
        }
    }
    fclose(f); return true;
}
int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage\n"); return 1; }
    bool leaves = !strcmp(argv[1], "--leaves");
    if (leaves) { if (!load_data(argv[2])) { fprintf(stderr, "bad data\n"); return 1; } argv += 2; argc -= 2; }
    FILE* f = fopen(argv[1], "r"); int m = atoi(argv[2]); int deltaArg = argc > 3 ? atoi(argv[3]) : 0;
    nodelimit = argc > 4 ? atol(argv[4]) : 50000000L; nslimit = getenv("NSLIMIT") ? atol(getenv("NSLIMIT")) : 200000;
    for (int a = 0; a < 12; a++) for (int b = a + 1; b < 12; b++) { PAIRS.push_back({a, b}); if (a / 2 != b / 2) LABELS.push_back({a, b}); }
    NL = LABELS.size();
    if (getenv("RIGID_SUB")) {
        SUBMODE = true; SUBSET.assign(NL, 0); string spec = getenv("RIGID_SUB");
        // comma-separated list of "line:j" / "star:P"
        size_t pos = 0;
        while (pos < spec.size()) {
            size_t e = spec.find(',', pos); if (e == string::npos) e = spec.size();
            string tok = spec.substr(pos, e - pos); pos = e + 1;
            int val = atoi(tok.substr(tok.find(':') + 1).c_str());
            for (int l = 0; l < NL; l++) {
                int a = LABELS[l].first, b = LABELS[l].second;
                if (tok.rfind("line:", 0) == 0 && (a / 2 == val - 1 || b / 2 == val - 1)) SUBSET[l] = 1;
                if (tok.rfind("star:", 0) == 0 && (a == val || b == val)) SUBSET[l] = 1;
            }
        }
        int cnt = 0; for (char c : SUBSET) cnt += c; fprintf(stderr, "subset mode: %d labels\n", cnt);
    }
    auto pairindex = [&](int a, int b) { if (a > b) swap(a, b); for (int i = 0; i < 66; i++) if (PAIRS[i].first == a && PAIRS[i].second == b) return i; return -1; };
    char line[2048]; int cfg = 0;
    while (fgets(line, sizeof line, f)) {
        vector<int> v; char* s = line; char* endp;
        if (leaves) {
            // "LEAF x b r phi," or "x b r phi verdict"
            char* q = line; if (!strncmp(q, "LEAF", 4)) q += 4;
            int x, b, rr; char ph[256]; if (sscanf(q, "%d %d %d %255s", &x, &b, &rr, ph) != 4) continue;
            for (int i = 0; i < 12; i++) v.push_back(DMX[x][i]);
            for (int i = 0; i < 12; i++) v.push_back(DMB[x][b][i]);
            char* t = ph; for (int i = 0; i < 12; i++) { v.push_back((int)strtol(t, &t, 10)); t++; }
        } else {
            while (*s) { long x = strtol(s, &endp, 10); if (endp == s) { s++; continue; } v.push_back((int)x); s = endp; }
            if (v.size() == 37) v.erase(v.begin());
        }
        if (v.size() != 36) continue;
        cfg++;
        int mu[12], nu[12], phi[12], phinv[12];
        for (int i = 0; i < 12; i++) { mu[i] = v[i]; nu[i] = v[12 + i]; phi[i] = v[24 + i]; }
        for (int i = 0; i < 12; i++) phinv[phi[i]] = i;
        // labels of the 24 pair vertices
        vector<vector<Pt>> LW(24);
        for (int w = 0; w < 24; w++) { int Pp = w % 12; LW[w] = {Pt{0, w < 12 ? 0 : 1}, pt(Pp)}; }
        vector<vector<int>> G(24, vector<int>(24, 0));
        int A[24][24] = {{0}};
        for (int Pp = 0; Pp < 12; Pp++) { A[Pp][mu[Pp]] = 1; A[12 + Pp][12 + nu[Pp]] = 1; A[Pp][12 + phi[Pp]] = A[12 + phi[Pp]][Pp] = 1; }
        for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) G[i][j] = (i == j) ? 5 : md(1 - 2 * A[i][j] - pval(LW[i], LW[j]));
        vector<int> piv; int r = rank_and_pivots(G, 24, piv);
        // targets (Lemma 10.5)
        int Nx[12][12], Ny[12][12], Kt[12][12]; bool neg = false;
        for (int y = 0; y < 12; y++) for (int S = 0; S < 12; S++) {
            if (S == y) { Nx[y][S] = Ny[y][S] = 1 - (phi[S] == S); }
            else { Nx[y][S] = 2 - (S == (y ^ 1)) - (mu[S] == y) - (phi[S] == y); Ny[y][S] = 2 - (S == (y ^ 1)) - (nu[S] == y) - (phinv[S] == y); }
            if (Nx[y][S] < 0 || Ny[y][S] < 0) neg = true;
        }
        for (int S = 0; S < 12; S++) for (int T = 0; T < 12; T++) {
            Kt[S][T] = (phi[S] == T) ? 1 - (S == T) : 2 - (S == T) - (phi[mu[S]] == T) - (phi[S] == nu[T]);
            if (Kt[S][T] < 0) neg = true;
        }
        if (neg) { printf("cfg %d: rank %d SIGN\n", cfg, r); fflush(stdout); continue; }
        if (r != m && r != m - 1) { printf("cfg %d: rank %d not rigid at m=%d (skipped)\n", cfg, r, m); fflush(stdout); continue; }
        vector<vector<int>> Kfull = nullspace(G, 24);  // ker G (includes the two star sums)
        // J = pivot columns; H = G_JJ^{-1}
        vector<vector<int>> GJ(r, vector<int>(r)); for (int i = 0; i < r; i++) for (int j = 0; j < r; j++) GJ[i][j] = G[piv[i]][piv[j]];
        vector<vector<int>> H; int det;
        if (!inverse(GJ, H, det)) { printf("cfg %d: singular G_JJ ?!\n", cfg); continue; }
        int discsq = issq[det];
        int jidx[24]; for (int w = 0; w < 24; w++) jidx[w] = -1; for (int i = 0; i < r; i++) jidx[piv[i]] = i;
        // options
        vector<int> deltas; if (r == m) deltas = {0}; else { if (deltaArg) deltas = {deltaArg}; else deltas = {1, -1}; }
        for (int delta : deltas) {
            int eps = -1; // class of e.e for r = m-1: disc(V)*eps ~ delta
            if (r == m - 1) { // eps square-class: eps ~ delta/disc
                bool want_sq = (delta == 1) == (discsq == 1);
                eps = want_sq ? 1 : 3;  // representative: 1 (square) or 3 (non-square)
            }
            OPTS.assign(NL, {});
            long totopt = 0, rfail = 0, nfail = 0, zf = 0; int emptylab = -1;
            for (int li = 0; li < NL; li++) {
                int Pp = LABELS[li].first, Q = LABELS[li].second;
                vector<Pt> lu = {pt(Pp), pt(Q)};
                int pv[24]; for (int w = 0; w < 24; w++) pv[w] = pval(lu, LW[w]);
                // fast relation test: b.kappa = c0 - 2(kappa_e1 + kappa_e2 + kappa_f1' + kappa_f2')
                int nK = Kfull.size(); int c0[8];
                for (int t = 0; t < nK; t++) { int s0 = 0; for (int w = 0; w < 24; w++) s0 += (1 - pv[w] + 7) * Kfull[t][w]; c0[t] = s0 % 7; }
                // norm pieces: c = (1 - pv)_J, Hc = H c, cHc
                vector<int> cJ(r), Hc(r, 0); int cHc = 0;
                for (int i = 0; i < r; i++) cJ[i] = md(1 - pv[piv[i]]);
                for (int i = 0; i < r; i++) { int s0 = 0; for (int j = 0; j < r; j++) s0 += H[i][j] * cJ[j]; Hc[i] = s0 % 7; cHc += cJ[i] * Hc[i]; }
                cHc %= 7;
                int EL[66], nE = 0, FL[66], nF = 0;
                for (int ei = 0; ei < 66; ei++) { int e1 = PAIRS[ei].first, e2 = PAIRS[ei].second;
                    if (mu[e1] != e2 && Nx[Pp][e1] && Nx[Pp][e2] && Nx[Q][e1] && Nx[Q][e2]) EL[nE++] = ei; }
                for (int fi = 0; fi < 66; fi++) { int f1 = PAIRS[fi].first, f2 = PAIRS[fi].second;
                    if (nu[f1] != f2 && Ny[Pp][f1] && Ny[Pp][f2] && Ny[Q][f1] && Ny[Q][f2]) FL[nF++] = fi; }
                // relation sums per pair: re[t][ei] = kappa_e1 + kappa_e2, rf[t][fi] = kappa'_f1 + kappa'_f2
                int re[8][66], rf[8][66];
                for (int t = 0; t < nK; t++) { for (int a = 0; a < nE; a++) { int ei = EL[a]; re[t][a] = Kfull[t][PAIRS[ei].first] + Kfull[t][PAIRS[ei].second]; }
                    for (int b2 = 0; b2 < nF; b2++) { int fi = FL[b2]; rf[t][b2] = Kfull[t][12 + PAIRS[fi].first] + Kfull[t][12 + PAIRS[fi].second]; } }
                for (int a = 0; a < nE; a++) {
                    int ei = EL[a]; int e1 = PAIRS[ei].first, e2 = PAIRS[ei].second;
                    for (int b2 = 0; b2 < nF; b2++) {
                        int fi = FL[b2]; int f1 = PAIRS[fi].first, f2 = PAIRS[fi].second;
                        if (!Kt[e1][f1] || !Kt[e1][f2] || !Kt[e2][f1] || !Kt[e2][f2]) continue;
                        zf++;
                        bool okR = true;
                        for (int t = 0; t < nK && okR; t++) { int sdot = c0[t] - 2 * (re[t][a] + rf[t][b2]); if (md(sdot)) okR = false; }
                        if (!okR) { rfail++; continue; }
                        // adjacency coordinates inside J
                        int aj[4], na = 0; int wl[4] = {e1, e2, 12 + f1, 12 + f2};
                        for (int q = 0; q < 4; q++) if (jidx[wl[q]] >= 0) aj[na++] = jidx[wl[q]];
                        // b_J = c_J - 2 adj_J ; norm = cHc - 4 c.H.adj + 4 adj.H.adj
                        int cHa = 0, aHa = 0; for (int q = 0; q < na; q++) { cHa += Hc[aj[q]]; for (int q2 = 0; q2 < na; q2++) aHa += H[aj[q]][aj[q2]]; }
                        int nrm = md(cHc - 4 * cHa + 4 * aHa);
                        auto mk = [&](int tsign) {
                            vector<int> bJ = cJ; for (int q = 0; q < na; q++) bJ[aj[q]] = md(bJ[aj[q]] - 2);
                            vector<int> hb(r); for (int i = 0; i < r; i++) { int s0 = Hc[i]; for (int q = 0; q < na; q++) s0 -= 2 * H[i][aj[q]]; hb[i] = md(s0); }
                            OPTS[li].push_back({ei, fi, tsign, bJ, hb, e1, e2, f1, f2, md(5 - nrm)}); };
                        if (r == m) {
                            if (!getenv("NSPACE") && nrm != 5) { nfail++; continue; }
                            mk(0);
                        } else {
                            int rhs = md(5 - nrm); int t2 = rhs * inv7[eps] % 7;
                            if (t2 == 0) mk(0);
                            else if (issq[t2]) { int tau = 0; for (int t = 1; t < 7; t++) if (t * t % 7 == t2) { tau = t; break; } mk(tau); mk(7 - tau); }
                            else { nfail++; continue; }
                        }
                    }
                }
                totopt += OPTS[li].size();
                if (OPTS[li].empty() && emptylab < 0 && (!SUBMODE || SUBSET[li])) emptylab = li;
                if ((int)OPTS[li].size() > MAXO) { printf("cfg %d: too many options (%zu)\n", cfg, OPTS[li].size()); return 1; }
            }
            char dl[32] = ""; if (r == m - 1) snprintf(dl, sizeof dl, " delta=%s", delta == 1 ? "sq" : "nsq");
            if (emptylab >= 0) { printf("cfg %d: rank %d k=%d disc=%s%s EMPTY(label %d) zf=%ld Rfail=%ld Nfail=%ld\n", cfg, r, 22 - r, discsq ? "sq" : "nsq", dl, emptylab, zf, rfail, nfail); fflush(stdout); continue; }
            if (getenv("NSPACE")) {
                SUBL.clear(); for (int l = 0; l < NL; l++) if (!SUBMODE || SUBSET[l]) SUBL.push_back(l);
                if (getenv("NSSUB")) { size_t cap = atol(getenv("NSSUB")); static unsigned long long st = 88172645463325252ULL;
                    for (int l : SUBL) { auto& v = OPTS[l]; for (size_t i = v.size(); i > 1; i--) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; swap(v[i-1], v[st % i]); } if (v.size() > cap) v.resize(cap); } }
                size_t tot = 0; for (int l : SUBL) tot += OPTS[l].size();
                int dsq = discsq; int dforced = getenv("NSDELTA") ? atoi(getenv("NSDELTA")) : 1;
                bool plane_sq = ((dforced == 1) == (dsq == 1));
                long n1 = 0, n2 = 0;
                int pa = 1, pb_forced = plane_sq ? 1 : 3, pb_other = plane_sq ? 3 : 1;
                if (getenv("NSCOUNT")) { printf("cfg %d opts(sub)=%zu per label:", cfg, tot); for (int l : SUBL) printf(" %zu", OPTS[l].size()); printf("\n"); continue; }
                int r1 = nspace_run(pa, pb_forced, r, n1);
                int r2 = nspace_run(pa, pb_other, r, n2);
                printf("cfg %d: rank %d disc=%s opts(sub)=%zu plane_forced=%s forced:%s(%ld) other:%s(%ld)\n", cfg, r, dsq ? "sq" : "nsq", tot, plane_sq ? "ell" : "hyp",
                       r1 == 1 ? "FEAS" : r1 == 0 ? "INF" : "LIM", n1, r2 == 1 ? "FEAS" : r2 == 0 ? "INF" : "LIM", n2); fflush(stdout);
                continue;
            }
            // compat rows are computed lazily
            COMPAT.assign(NL, {}); ROWDONE.assign(NL, {});
            for (int l = 0; l < NL; l++) { COMPAT[l].assign(OPTS[l].size(), vector<BS>()); ROWDONE[l].assign(OPTS[l].size(), 0); }
            G_r = r; G_m = m; G_eps = eps; G_cpairs = 0; G_ctot = 0;
            long compat_pairs = 0, compat_tot = 0;
            if (getenv("RIGID_DUMP")) for (int l = 0; l < NL; l++) for (int o = 0; o < (int)OPTS[l].size(); o++) compute_row(l, o);
            if (getenv("RIGID_DUMP")) {
                FILE* dp = fopen(getenv("RIGID_DUMP"), "w");
                fprintf(dp, "rank %d disc %d\n", r, discsq);
                for (int l = 0; l < NL; l++) { fprintf(dp, "L %d %d %d :", l, LABELS[l].first, LABELS[l].second);
                    for (auto& op : OPTS[l]) fprintf(dp, " %d,%d,%d,%d,%d", op.pa, op.pb, op.fa, op.fb, op.tsign); fprintf(dp, "\n"); }
                for (int l = 0; l < NL; l++) for (int l2 = 0; l2 < NL; l2++) if (l != l2) {
                    long c = 0; for (int o = 0; o < (int)OPTS[l].size(); o++) c += COMPAT[l][o][l2].count();
                    fprintf(dp, "C %d %d %ld\n", l, l2, c); }
                fclose(dp);
            }
            vector<BS> dom(NL); for (int l = 0; l < NL; l++) for (int o = 0; o < (int)OPTS[l].size(); o++) dom[l].set(o);
            pairidx_e_of.assign(66, 0); pairidx_f_of.assign(66, 0);
            for (int i = 0; i < 66; i++) { if (mu[PAIRS[i].first] != PAIRS[i].second) pairidx_e_of[i] = 1; if (nu[PAIRS[i].first] != PAIRS[i].second) pairidx_f_of[i] = 1; }
            vector<char> assigned(NL, 0), usedE(66, 0), usedF(66, 0); vector<int> sol(NL, -1);
            if (SUBMODE) for (int l = 0; l < NL; l++) if (!SUBSET[l]) { assigned[l] = 1; dom[l].reset(); }
            nodes = 0; limit_hit = false;
            bool found = search(dom, assigned, usedE, usedF, 0, sol);
            compat_pairs = G_cpairs; compat_tot = G_ctot;
            printf("cfg %d: rank %d k=%d disc=%s%s opts/label=%.1f compat=%.3f nodes=%ld -> %s\n", cfg, r, 22 - r, discsq ? "sq" : "nsq", dl,
                   (double)totopt / NL, compat_tot ? (double)compat_pairs / compat_tot : 0.0, nodes, found ? "FEASIBLE" : (limit_hit ? "LIMIT" : "INFEASIBLE"));
            fflush(stdout);
        }
    }
}
