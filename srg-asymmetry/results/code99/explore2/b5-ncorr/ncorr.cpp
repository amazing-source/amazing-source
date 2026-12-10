// n-correction CSP (Prop 10.10) for a line pair of rank r at residual dimension m = r + n.
// Each outer label has options (e,f) as in code99_rigidity.cpp; residual z_u = v_u + w_u, v_u in span of the pair
// (fixed by option), w_u in W = V0^perp (dim n, diag form of prescribed class).  Conditions:
//   w_u.w_u = 5 - v_u.v_u ;  w_u.w_u' = (1 - p0 - val) - 2 a  with a = [u ~ u'] (a=1 needs c<=1, a=0 needs c<=2), alldiff on e,f.
// Search: backtracking over (label, option, w), w kept as explicit vectors of GF(7)^n up to isometry (Witt reduction).
// Usage: ./ncorr real FILE m delta(1|-1|0=both) nodelimit mode   mode = star:P | line:J | full | prefix:K | grow
//        ./ncorr synth n NL O seed planted(1/0) nodelimit
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <array>
#include <random>
#include <cmath>
using namespace std;
typedef vector<int> vi;
static const int P7 = 7;
static int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
static int issq[7] = {0, 1, 1, 0, 1, 0, 0};
static inline int md(int a) { a %= 7; return a < 0 ? a + 7 : a; }

// ---------------- small linear algebra mod 7 ----------------
static bool inverse(vector<vi> A, vector<vi>& Inv, int& det) {
    int n = A.size(); Inv.assign(n, vi(n, 0)); for (int i = 0; i < n; i++) Inv[i][i] = 1; det = 1;
    for (int c = 0; c < n; c++) {
        int pv = -1; for (int i = c; i < n; i++) if (A[i][c]) { pv = i; break; }
        if (pv < 0) return false;
        if (pv != c) { swap(A[c], A[pv]); swap(Inv[c], Inv[pv]); det = md(-det); }
        det = det * A[c][c] % 7; int iv = inv7[A[c][c]];
        for (int j = 0; j < n; j++) { A[c][j] = A[c][j] * iv % 7; Inv[c][j] = Inv[c][j] * iv % 7; }
        for (int i = 0; i < n; i++) if (i != c && A[i][c]) { int f = A[i][c];
            for (int j = 0; j < n; j++) { A[i][j] = md(A[i][j] - f * A[c][j]); Inv[i][j] = md(Inv[i][j] - f * Inv[c][j]); } }
    }
    return true;
}
static int rank_piv(vector<vi> M, int ncol, vi& piv) {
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
static vector<vi> nullspace(vector<vi> M, int ncol) {
    int rows = M.size(), r = 0; vi piv;
    for (int c = 0; c < ncol && r < rows; c++) {
        int pv = -1; for (int i = r; i < rows; i++) if (M[i][c]) { pv = i; break; }
        if (pv < 0) continue; swap(M[r], M[pv]);
        int iv = inv7[M[r][c]]; for (int j = 0; j < ncol; j++) M[r][j] = M[r][j] * iv % 7;
        for (int i = 0; i < rows; i++) if (i != r && M[i][c]) { int f = M[i][c]; for (int j = 0; j < ncol; j++) M[i][j] = md(M[i][j] - f * M[r][j]); }
        piv.push_back(c); r++;
    }
    vector<vi> out; vector<char> isp(ncol, 0); for (int c : piv) isp[c] = 1;
    for (int fc = 0; fc < ncol; fc++) if (!isp[fc]) { vi y(ncol, 0); y[fc] = 1; for (int i = 0; i < (int)piv.size(); i++) y[piv[i]] = md(-M[i][fc]); out.push_back(y); }
    return out;
}

// ---------------- the quadratic space W = (GF(7)^n, diag(dd)) ----------------
static int n; static int dd[6];
static inline int dotD(const int* a, const int* b) { int s = 0; for (int i = 0; i < n; i++) s += dd[i] * a[i] * b[i]; return s % 7; }
static void setForm(int nn, int cls) { n = nn; for (int i = 0; i < 6; i++) dd[i] = 1; if (n > 0 && cls == 3) dd[n - 1] = 3; }

// ---------------- problem tables ----------------
static int NG, NT;                 // number of options (global ids), number of target labels
static vector<uint8_t> ST;         // ST[g1*NG+g2] = s | mask<<3 ; mask bit0: a=0 allowed, bit1: a=1 allowed
static vi gLab, gNu;               // label index (0..NT-1) and norm nu per option
static vector<vi> labOpts;         // options per target label
struct Opt { int e, f, pa, pb, fa, fb, nu; vi bJ, hb; };
typedef array<int,2> Pt;
static bool synthMode = true; static vector<const Opt*> gp; static int gR = 0; static int p0c[60][60], shc[60][60];
static inline uint8_t pairSM(int g1, int g2) {
    if (synthMode) return ST[(size_t)g1 * NG + g2];
    int l1 = gLab[g1], l2 = gLab[g2]; if (l1 == l2) return 0;
    const Opt& A1 = *gp[g1]; const Opt& B1 = *gp[g2];
    int val = 0; for (int i = 0; i < gR; i++) val += A1.bJ[i] * B1.hb[i]; val %= 7;
    int sv = md(1 - p0c[l1][l2] - val);
    int c = shc[l1][l2] + (A1.pa == B1.pa) + (A1.pa == B1.pb) + (A1.pb == B1.pa) + (A1.pb == B1.pb) + (A1.fa == B1.fa) + (A1.fa == B1.fb) + (A1.fb == B1.fa) + (A1.fb == B1.fb);
    int mk = 0; if (A1.e != B1.e && A1.f != B1.f) { if (c <= 2) mk |= 1; if (c <= 1) mk |= 2; }
    return sv | (mk << 3);
}
static inline int Sv(int a, int b) { return pairSM(a, b) & 7; }
static inline int Mk(int a, int b) { return pairSM(a, b) >> 3; }

// ---------------- search state ----------------
struct BInfo {
    int s = 0; int w[6][6]; int Rinv[6][6]; bool nondeg = false; vector<vi> Gi; vector<vi> kb; vector<vi> reps[7]; };
static BInfo BI[7];
static int agid[80]; static int aw[80][6]; static int K = 0; static int bidx[6]; static int sB = 0;
static long nodes, nodelimit; static bool limit_hit; static int maxK;
static vector<char> assignedL; static int nAssignedT;

static void computeBInfo(int s) {
    BInfo& B = BI[s]; B.s = s;
    for (int b = 0; b < s; b++) for (int i = 0; i < n; i++) B.w[b][i] = aw[bidx[b]][i];
    // U rows, RREF of [U | I]
    vector<vi> A(s, vi(n + s, 0));
    for (int b = 0; b < s; b++) { for (int i = 0; i < n; i++) A[b][i] = dd[i] * B.w[b][i] % 7; A[b][n + b] = 1; }
    vi piv; int r = 0;
    for (int c = 0; c < n && r < s; c++) {
        int pv = -1; for (int i = r; i < s; i++) if (A[i][c]) { pv = i; break; }
        if (pv < 0) continue; swap(A[r], A[pv]);
        int iv = inv7[A[r][c]]; for (int j = 0; j < n + s; j++) A[r][j] = A[r][j] * iv % 7;
        for (int i = 0; i < s; i++) if (i != r && A[i][c]) { int f = A[i][c]; for (int j = 0; j < n + s; j++) A[i][j] = md(A[i][j] - f * A[r][j]); }
        piv.push_back(c); r++;
    }
    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) B.Rinv[i][j] = 0;
    for (int c = 0; c < s; c++) for (int i = 0; i < r; i++) B.Rinv[piv[i]][c] = A[i][n + c];
    B.kb.clear(); vector<char> isp(n, 0); for (int c : piv) isp[c] = 1;
    for (int fc = 0; fc < n; fc++) if (!isp[fc]) { vi y(n, 0); y[fc] = 1; for (int i = 0; i < r; i++) y[piv[i]] = md(-A[i][fc]); B.kb.push_back(y); }
    for (int c = 0; c < 7; c++) B.reps[c].clear();
    B.nondeg = false;
    if (s == 0) { B.nondeg = true; B.Gi.clear(); }
    else {
        vector<vi> Gm(s, vi(s)); for (int a = 0; a < s; a++) for (int b = 0; b < s; b++) Gm[a][b] = dotD(B.w[a], B.w[b]);
        int det; B.nondeg = inverse(Gm, B.Gi, det);
    }
    static bool nowitt = getenv("NOWITT") != nullptr; if (nowitt) B.nondeg = false;
    if (B.nondeg && s < n) {
        // orthogonal basis of kernel (nondegenerate)
        vector<vi> L = B.kb, O; vi norms;
        auto q = [&](const vi& x) { return dotD(x.data(), x.data()); };
        auto bl = [&](const vi& x, const vi& y) { return dotD(x.data(), y.data()); };
        while (!L.empty()) {
            vi cnd; int ci = -1, cj = -1;
            for (int i = 0; i < (int)L.size(); i++) if (q(L[i])) { cnd = L[i]; ci = i; break; }
            if (ci < 0) { for (int i = 0; i < (int)L.size() && ci < 0; i++) for (int j = i + 1; j < (int)L.size(); j++) if (bl(L[i], L[j])) {
                cnd.assign(n, 0); for (int t = 0; t < n; t++) cnd[t] = (L[i][t] + L[j][t]) % 7; ci = i; cj = j; break; } }
            if (ci < 0) { fprintf(stderr, "orth failure (degenerate kernel?)\n"); exit(2); }
            int qc = q(cnd), iq = inv7[qc]; O.push_back(cnd); norms.push_back(qc);
            vector<vi> L2;
            for (int k = 0; k < (int)L.size(); k++) {
                if (cj < 0 && k == ci) continue; if (cj >= 0 && k == cj) continue;
                vi y = L[k]; int f = bl(cnd, y) * iq % 7; for (int t = 0; t < n; t++) y[t] = md(y[t] - f * cnd[t]); L2.push_back(y); }
            L = L2;
        }
        int d = O.size();
        auto build = [&](vector<array<int,2>> idxs, vi xs) { vi t(n, 0); for (size_t z = 0; z < idxs.size(); z++) for (int tt = 0; tt < n; tt++) t[tt] = (t[tt] + xs[z] * O[idxs[z][0]][tt]) % 7; return t; };
        (void)build;
        for (int c = 1; c < 7; c++) {
            bool found = false;
            for (int i = 0; i < d && !found; i++) for (int x = 1; x < 7 && !found; x++) if (norms[i] * x * x % 7 == c) { vi t(n, 0); for (int tt = 0; tt < n; tt++) t[tt] = x * O[i][tt] % 7; B.reps[c].push_back(t); found = true; }
            for (int i = 0; i < d && !found; i++) for (int j = i + 1; j < d && !found; j++) for (int x = 1; x < 7 && !found; x++) for (int y = 1; y < 7 && !found; y++)
                if ((norms[i] * x * x + norms[j] * y * y) % 7 == c) { vi t(n, 0); for (int tt = 0; tt < n; tt++) t[tt] = (x * O[i][tt] + y * O[j][tt]) % 7; B.reps[c].push_back(t); found = true; }
        }
        B.reps[0].push_back(vi(n, 0)); bool found = false;
        for (int i = 0; i < d && !found; i++) for (int j = i + 1; j < d && !found; j++) for (int x = 1; x < 7 && !found; x++) for (int y = 1; y < 7 && !found; y++)
            if ((norms[i] * x * x + norms[j] * y * y) % 7 == 0) { vi t(n, 0); for (int tt = 0; tt < n; tt++) t[tt] = (x * O[i][tt] + y * O[j][tt]) % 7; B.reps[0].push_back(t); found = true; }
        for (int i = 0; i < d && !found; i++) for (int j = i + 1; j < d && !found; j++) for (int k2 = j + 1; k2 < d && !found; k2++)
            for (int x = 1; x < 7 && !found; x++) for (int y = 1; y < 7 && !found; y++) for (int z = 1; z < 7 && !found; z++)
                if ((norms[i] * x * x + norms[j] * y * y + norms[k2] * z * z) % 7 == 0) { vi t(n, 0); for (int tt = 0; tt < n; tt++) t[tt] = (x * O[i][tt] + y * O[j][tt] + z * O[k2][tt]) % 7; B.reps[0].push_back(t); found = true; }
    }
}

struct Cand { int gid; int w[6]; };
static vi gDep;

// enumerate all feasible w for option gid given the current state; append to out
static void extend(int g, vector<Cand>& out) {
    int nu = gNu[g];
    int m[80], svv[80]; for (int j = 0; j < K; j++) { int x = pairSM(g, agid[j]); m[j] = x >> 3; svv[j] = x & 7; if (!m[j]) return; }
    const BInfo& B = BI[sB];
    int allowed[6][2], na[6];
    for (int b = 0; b < sB; b++) { int j = bidx[b]; na[b] = 0; if (m[j] & 1) allowed[b][na[b]++] = 0; if (m[j] & 2) allowed[b][na[b]++] = 1; }
    const vi& depIdx = gDep;
    int ab[6]; 
    // iterate over combos via odometer
    int idx[6] = {0, 0, 0, 0, 0, 0};
    for (int b = 0; b < sB; b++) if (na[b] == 0) return;
    while (true) {
        int p[6];
        for (int b = 0; b < sB; b++) { ab[b] = allowed[b][idx[b]]; p[b] = md(svv[bidx[b]] - 2 * ab[b]); }
        // candidate vectors
        int ws[1][6]; (void)ws;
        auto test = [&](const int* w) {
            if (dotD(w, w) != nu) return;
            for (int j : depIdx) { int pj = dotD(w, aw[j]); int sj = svv[j];
                bool ok = false;
                if ((m[j] & 1) && pj == sj) ok = true;
                if ((m[j] & 2) && pj == md(sj - 2)) ok = true;
                if (!ok) return; }
            Cand c; c.gid = g; for (int i = 0; i < 6; i++) c.w[i] = i < n ? w[i] : 0; out.push_back(c);
        };
        if (sB == n) {
            int w[6]; for (int i = 0; i < n; i++) { int s2 = 0; for (int b = 0; b < sB; b++) s2 += B.Rinv[i][b] * p[b]; w[i] = s2 % 7; }
            test(w);
        } else if (B.nondeg) {
            // lambda = Gi p ; w0 = sum lambda_b w_b ; c' = nu - p.lambda
            int lam[6]; int pl = 0;
            for (int a = 0; a < sB; a++) { int s2 = 0; for (int b = 0; b < sB; b++) s2 += B.Gi[a][b] * p[b]; lam[a] = s2 % 7; pl += lam[a] * p[a]; }
            pl %= 7; int cp = md(nu - pl);
            int w0[6] = {0, 0, 0, 0, 0, 0}; for (int b = 0; b < sB; b++) for (int i = 0; i < n; i++) w0[i] += lam[b] * B.w[b][i];
            for (const vi& t : B.reps[cp]) { int w[6]; for (int i = 0; i < n; i++) w[i] = (w0[i] + t[i]) % 7; test(w); }
        } else {
            int w0[6]; for (int i = 0; i < n; i++) { int s2 = 0; for (int b = 0; b < sB; b++) s2 += B.Rinv[i][b] * p[b]; w0[i] = s2 % 7; }
            int d = B.kb.size(); long tot = 1; for (int i = 0; i < d; i++) tot *= 7;
            for (long code = 0; code < tot; code++) { int w[6]; for (int i = 0; i < n; i++) w[i] = w0[i]; long cc = code;
                for (int k2 = 0; k2 < d; k2++) { int co = cc % 7; cc /= 7; for (int i = 0; i < n; i++) w[i] += co * B.kb[k2][i]; }
                for (int i = 0; i < n; i++) w[i] %= 7; test(w); }
        }
        int b = 0; while (b < sB) { if (++idx[b] < na[b]) break; idx[b] = 0; b++; } if (b == sB) break;
    }
}

static void setDep() { gDep.clear(); vector<char> isb(K, 0); for (int b = 0; b < sB; b++) isb[bidx[b]] = 1; for (int j = 0; j < K; j++) if (!isb[j]) gDep.push_back(j); }
static bool inSpan(const int* w) { const BInfo& B = BI[sB]; for (auto& k : B.kb) if (dotD(w, k.data())) return false; return true; }

static bool verifyAll() {
    for (int i = 0; i < K; i++) { if (dotD(aw[i], aw[i]) != gNu[agid[i]]) return false;
        for (int j = i + 1; j < K; j++) { int p = dotD(aw[i], aw[j]); int s = Sv(agid[i], agid[j]); int mk = Mk(agid[i], agid[j]);
            bool ok = ((mk & 1) && p == s) || ((mk & 2) && p == md(s - 2)); if (!ok) return false; } }
    return true;
}

static bool dfs(vector<vi>& alive) {
    if (++nodes > nodelimit) { limit_hit = true; return false; }
    if (K > maxK) maxK = K;
    if (nAssignedT == 0) return true;
    int bestL = -1; size_t bestC = 1 << 30; vector<Cand> bestCands; vector<vi> nal(NT);
    setDep();
    for (int l = 0; l < NT; l++) if (!assignedL[l]) {
        size_t cnt = 0;
        if (sB == n) {
            vector<Cand> cands; 
            for (int g : alive[l]) { size_t before = cands.size(); extend(g, cands); if (cands.size() > before) nal[l].push_back(g); }
            cnt = cands.size();
            if (cnt < bestC) { bestC = cnt; bestL = l; bestCands.swap(cands); }
        } else { nal[l] = alive[l]; cnt = alive[l].size(); if (cnt < bestC) { bestC = cnt; bestL = l; } }
        if (cnt == 0) return false;
    }
    if (sB < n) { bestCands.clear(); for (int g : alive[bestL]) extend(g, bestCands); }
    assignedL[bestL] = 1; nAssignedT--;
    for (auto& c : bestCands) {
        agid[K] = c.gid; for (int i = 0; i < 6; i++) aw[K][i] = c.w[i];
        bool indep = (sB < n) && !inSpan(c.w);
        vector<vi> child(NT);
        bool ok = true;
        for (int l = 0; l < NT && ok; l++) if (!assignedL[l]) { for (int g : nal[l]) if (Mk(g, c.gid)) child[l].push_back(g); if (child[l].empty()) ok = false; }
        if (ok) {
            if (indep) { bidx[sB] = K; sB++; computeBInfo(sB); }
            K++;
            bool r = dfs(child);
            if (r) return true;
            K--; if (indep) sB--;
            if (limit_hit) break;
        }
    }
    assignedL[bestL] = 0; nAssignedT++;
    return false;
}


static mt19937_64 krng(12345);
// Knuth estimator dive: returns whether it reached a full solution; Nd[d] += estimated #nodes at depth d
static bool knuthDive(vector<char>& active, vector<double>& Nd, double& solw) {
    assignedL.assign(NT, 1); nAssignedT = 0; for (int l = 0; l < NT; l++) if (active[l]) { assignedL[l] = 0; nAssignedT++; }
    K = 0; sB = 0; computeBInfo(0);
    vector<vi> alive = labOpts; double w = 1; Nd[0] += 1;
    while (true) {
        if (nAssignedT == 0) { solw += w; return true; }
        int bestL = -1; size_t bestC = 1 << 30; vector<Cand> bestCands; vector<vi> nal(NT);
        setDep();
        for (int l = 0; l < NT; l++) if (!assignedL[l]) {
            size_t cnt = 0;
            if (sB == n) { vector<Cand> cands; for (int g : alive[l]) { size_t before = cands.size(); extend(g, cands); if (cands.size() > before) nal[l].push_back(g); }
                cnt = cands.size(); if (cnt < bestC) { bestC = cnt; bestL = l; bestCands.swap(cands); } }
            else { nal[l] = alive[l]; cnt = alive[l].size(); if (cnt < bestC) { bestC = cnt; bestL = l; } }
            if (cnt == 0) return false;
        }
        if (sB < n) { bestCands.clear(); for (int g : alive[bestL]) extend(g, bestCands); }
        if (bestCands.empty()) return false;
        w *= bestCands.size(); Nd[K + 1] += w;
        // random candidate whose children are all non-empty (else dead dive counts as death after weight recorded)
        Cand& c = bestCands[krng() % bestCands.size()];
        assignedL[bestL] = 1; nAssignedT--;
        agid[K] = c.gid; for (int i = 0; i < 6; i++) aw[K][i] = c.w[i];
        bool indep = (sB < n) && !inSpan(c.w);
        vector<vi> child(NT);
        for (int l = 0; l < NT; l++) if (!assignedL[l]) { for (int g : nal[l]) if (Mk(g, c.gid)) child[l].push_back(g); if (child[l].empty()) return false; }
        if (indep) { bidx[sB] = K; sB++; computeBInfo(sB); }
        K++; alive.swap(child);
    }
}

static const char* runSearch(vector<char> active, long& nodesOut, int& maxKOut, bool& verified) {
    // active[l] = label is a target
    assignedL.assign(NT, 1); nAssignedT = 0; for (int l = 0; l < NT; l++) if (active[l]) { assignedL[l] = 0; nAssignedT++; }
    K = 0; sB = 0; computeBInfo(0); nodes = 0; limit_hit = false; maxK = 0;
    vector<vi> alive = labOpts; bool f = dfs(alive); nodesOut = nodes; maxKOut = maxK; verified = f ? verifyAll() : true;
    return f ? "FEASIBLE" : (limit_hit ? "LIMIT" : "INFEASIBLE");
}

// ---------------- real instances ----------------
static int pval(const vector<Pt>& l1, const vector<Pt>& l2) {
    int s = 4; for (auto& a : l1) for (auto& b : l2) if (a[0] == b[0]) s += 4 + 2 * ((a[1] == 0 ? 1 : -1) * (b[1] == 0 ? 1 : -1)); return md(s); }
static Pt pt(int Pp) { return {Pp / 2 + 1, Pp % 2}; }

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    string mode0 = argv[1];
    if (mode0 == "synth") {
        int nn = atoi(argv[2]), NL = atoi(argv[3]), O = atoi(argv[4]); long seed = atol(argv[5]); int planted = atoi(argv[6]); nodelimit = atol(argv[7]);
        int cls = argc > 8 ? atoi(argv[8]) : 1; int degenp = argc > 9 ? atoi(argv[9]) : 0;
        mt19937_64 rng(seed); setForm(nn, cls);
        NT = NL; NG = NL * O; ST.assign((size_t)NG * NG, 0); gLab.assign(NG, 0); gNu.assign(NG, 0); labOpts.assign(NT, {});
        for (int l = 0; l < NL; l++) for (int o = 0; o < O; o++) { int g = l * O + o; gLab[g] = l; labOpts[l].push_back(g); gNu[g] = rng() % 7; }
        vector<array<int,6>> pw(NL); vi po(NL);
        for (int l = 0; l < NL; l++) {
            po[l] = rng() % O; array<int,6> w{}; 
            // degenerate: sometimes zero or isotropic or multiple of earlier vector
            int kind = (int)(rng() % 100) < degenp ? (int)(rng() % 3) : 3;
            if (kind == 0) { /* zero */ }
            else if (kind == 1 && l > 0) { int src = rng() % l; int c = 1 + rng() % 6; for (int i = 0; i < n; i++) w[i] = c * pw[src][i] % 7; }
            else if (kind == 2) { for (int tries = 0; tries < 200; tries++) { for (int i = 0; i < n; i++) w[i] = rng() % 7; if (dotD(w.data(), w.data()) == 0) break; } }
            else for (int i = 0; i < n; i++) w[i] = rng() % 7;
            pw[l] = w; gNu[l * O + po[l]] = dotD(w.data(), w.data()); }
        for (int g1 = 0; g1 < NG; g1++) for (int g2 = g1 + 1; g2 < NG; g2++) {
            int l1 = gLab[g1], l2 = gLab[g2]; int s, mk = 3; if (l1 == l2) { mk = 0; s = 0; }
            else if (planted && g1 % O == po[l1] && g2 % O == po[l2]) { int p = dotD(pw[l1].data(), pw[l2].data()); int a = rng() & 1; s = md(p + 2 * a); }
            else s = rng() % 7;
            ST[(size_t)g1 * NG + g2] = ST[(size_t)g2 * NG + g1] = s | (mk << 3); }
        synthMode = true; vector<char> act(NT, 1); long nd; int mk; bool ver; const char* res = runSearch(act, nd, mk, ver);
        printf("synth n=%d NL=%d O=%d seed=%ld planted=%d: %s nodes=%ld maxK=%d verified=%d\n", nn, NL, O, seed, planted, res, nd, mk, (int)ver);
        return 0;
    }
    // ---- real ----
    FILE* f = fopen(argv[2], "r"); int m = atoi(argv[3]); int deltaArg = atoi(argv[4]); nodelimit = atol(argv[5]); string mode = argv[6];
    vector<pair<int,int>> LABELS, PAIRS;
    for (int a = 0; a < 12; a++) for (int b = a + 1; b < 12; b++) { PAIRS.push_back({a, b}); if (a / 2 != b / 2) LABELS.push_back({a, b}); }
    int NL = LABELS.size();
    char line[2048]; int cfg = 0;
    int maxcfg = getenv("NCFG") ? atoi(getenv("NCFG")) : 1 << 30;
    while (fgets(line, sizeof line, f) && cfg < maxcfg) {
        vi v; char* s = line; char* endp;
        while (*s) { long x = strtol(s, &endp, 10); if (endp == s) { s++; continue; } v.push_back((int)x); s = endp; }
        if (v.size() == 37) v.erase(v.begin());
        if (v.size() != 36) continue;
        cfg++;
        int mu[12], nu_[12], phi[12], phinv[12];
        for (int i = 0; i < 12; i++) { mu[i] = v[i]; nu_[i] = v[12 + i]; phi[i] = v[24 + i]; }
        for (int i = 0; i < 12; i++) phinv[phi[i]] = i;
        vector<vector<Pt>> LW(24);
        for (int w = 0; w < 24; w++) { int Pp = w % 12; LW[w] = {Pt{0, w < 12 ? 0 : 1}, pt(Pp)}; }
        vector<vi> G(24, vi(24, 0)); int A[24][24] = {{0}};
        for (int Pp = 0; Pp < 12; Pp++) { A[Pp][mu[Pp]] = 1; A[12 + Pp][12 + nu_[Pp]] = 1; A[Pp][12 + phi[Pp]] = A[12 + phi[Pp]][Pp] = 1; }
        for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) G[i][j] = (i == j) ? 5 : md(1 - 2 * A[i][j] - pval(LW[i], LW[j]));
        vi piv; int r = rank_piv(G, 24, piv);
        int nn = m - r; if (nn < 0) { printf("cfg %d: rank %d > m\n", cfg, r); continue; }
        int Nx[12][12], Ny[12][12], Kt[12][12]; bool neg = false;
        for (int y = 0; y < 12; y++) for (int S = 0; S < 12; S++) {
            if (S == y) { Nx[y][S] = Ny[y][S] = 1 - (phi[S] == S); }
            else { Nx[y][S] = 2 - (S == (y ^ 1)) - (mu[S] == y) - (phi[S] == y); Ny[y][S] = 2 - (S == (y ^ 1)) - (nu_[S] == y) - (phinv[S] == y); }
            if (Nx[y][S] < 0 || Ny[y][S] < 0) neg = true; }
        for (int S = 0; S < 12; S++) for (int T = 0; T < 12; T++) {
            Kt[S][T] = (phi[S] == T) ? 1 - (S == T) : 2 - (S == T) - (phi[mu[S]] == T) - (phi[S] == nu_[T]); if (Kt[S][T] < 0) neg = true; }
        if (neg) { printf("cfg %d: SIGN\n", cfg); continue; }
        vector<vi> Kfull = nullspace(G, 24);
        vector<vi> GJ(r, vi(r)); for (int i = 0; i < r; i++) for (int j = 0; j < r; j++) GJ[i][j] = G[piv[i]][piv[j]];
        vector<vi> H; int det; if (!inverse(GJ, H, det)) { printf("cfg %d: singular\n", cfg); continue; }
        int discsq = issq[det];
        int jidx[24]; for (int w = 0; w < 24; w++) jidx[w] = -1; for (int i = 0; i < r; i++) jidx[piv[i]] = i;
        // options for all labels
        vector<vector<Opt>> OPTS(NL); long totopt = 0;
        for (int li = 0; li < NL; li++) {
            int Pp = LABELS[li].first, Q = LABELS[li].second; vector<Pt> lu = {pt(Pp), pt(Q)};
            int pv[24]; for (int w = 0; w < 24; w++) pv[w] = pval(lu, LW[w]);
            int nK = Kfull.size(); vi c0(nK);
            for (int t = 0; t < nK; t++) { int s0 = 0; for (int w = 0; w < 24; w++) s0 += (1 - pv[w] + 7) * Kfull[t][w]; c0[t] = s0 % 7; }
            vi cJ(r), Hc(r, 0); int cHc = 0; for (int i = 0; i < r; i++) cJ[i] = md(1 - pv[piv[i]]);
            for (int i = 0; i < r; i++) { int s0 = 0; for (int j = 0; j < r; j++) s0 += H[i][j] * cJ[j]; Hc[i] = s0 % 7; cHc += cJ[i] * Hc[i]; }
            cHc %= 7;
            vi EL, FL;
            for (int ei = 0; ei < 66; ei++) { int e1 = PAIRS[ei].first, e2 = PAIRS[ei].second; if (mu[e1] != e2 && Nx[Pp][e1] && Nx[Pp][e2] && Nx[Q][e1] && Nx[Q][e2]) EL.push_back(ei); }
            for (int fi = 0; fi < 66; fi++) { int f1 = PAIRS[fi].first, f2 = PAIRS[fi].second; if (nu_[f1] != f2 && Ny[Pp][f1] && Ny[Pp][f2] && Ny[Q][f1] && Ny[Q][f2]) FL.push_back(fi); }
            for (int ei : EL) for (int fi : FL) {
                int e1 = PAIRS[ei].first, e2 = PAIRS[ei].second, f1 = PAIRS[fi].first, f2 = PAIRS[fi].second;
                if (!Kt[e1][f1] || !Kt[e1][f2] || !Kt[e2][f1] || !Kt[e2][f2]) continue;
                bool okR = true; for (int t = 0; t < nK && okR; t++) { int sd = c0[t] - 2 * (Kfull[t][e1] + Kfull[t][e2] + Kfull[t][12 + f1] + Kfull[t][12 + f2]); if (md(sd)) okR = false; }
                if (!okR) continue;
                int aj[4], na = 0; int wl[4] = {e1, e2, 12 + f1, 12 + f2}; for (int q = 0; q < 4; q++) if (jidx[wl[q]] >= 0) aj[na++] = jidx[wl[q]];
                int cHa = 0, aHa = 0; for (int q = 0; q < na; q++) { cHa += Hc[aj[q]]; for (int q2 = 0; q2 < na; q2++) aHa += H[aj[q]][aj[q2]]; }
                int nrm = md(cHc - 4 * cHa + 4 * aHa);
                Opt o; o.e = ei; o.f = fi; o.pa = e1; o.pb = e2; o.fa = f1; o.fb = f2; o.nu = md(5 - nrm);
                o.bJ = cJ; for (int q = 0; q < na; q++) o.bJ[aj[q]] = md(o.bJ[aj[q]] - 2);
                o.hb.assign(r, 0); for (int i = 0; i < r; i++) { int s0 = Hc[i]; for (int q = 0; q < na; q++) s0 -= 2 * H[i][aj[q]]; o.hb[i] = md(s0); }
                OPTS[li].push_back(o);
            }
            totopt += OPTS[li].size();
        }
        // target subset(s)
        vector<vector<char>> subsets; vector<string> names;
        auto addsub = [&](string nm, vector<char> a) { subsets.push_back(a); names.push_back(nm); };
        if (mode.rfind("star:", 0) == 0) { int P = atoi(mode.c_str() + 5); vector<char> a(NL, 0); for (int l = 0; l < NL; l++) if (LABELS[l].first == P || LABELS[l].second == P) a[l] = 1; addsub(mode, a); }
        else if (mode.rfind("line:", 0) == 0) { int J = atoi(mode.c_str() + 5); vector<char> a(NL, 0); for (int l = 0; l < NL; l++) if (LABELS[l].first / 2 == J || LABELS[l].second / 2 == J) a[l] = 1; addsub(mode, a); }
        else if (mode == "full" || mode == "stats") addsub(mode, vector<char>(NL, 1));
        else if (mode.rfind("prefix:", 0) == 0) { int Kp = atoi(mode.c_str() + 7); vector<char> a(NL, 0); for (int l = 0; l < Kp; l++) a[l] = 1; addsub(mode, a); }
        else if (mode.rfind("est:", 0) == 0) { string rest = mode.substr(4); size_t c1 = rest.find(':'); string sp = rest.substr(c1 + 1); vector<char> a(NL, 0);
            if (sp.rfind("star:", 0) == 0) { int P = atoi(sp.c_str() + 5); for (int l = 0; l < NL; l++) if (LABELS[l].first == P || LABELS[l].second == P) a[l] = 1; }
            else if (sp.rfind("line:", 0) == 0) { int J = atoi(sp.c_str() + 5); for (int l = 0; l < NL; l++) if (LABELS[l].first / 2 == J || LABELS[l].second / 2 == J) a[l] = 1; }
            else if (sp.rfind("prefix:", 0) == 0) { int Kp = atoi(sp.c_str() + 7); for (int l = 0; l < Kp; l++) a[l] = 1; }
            else for (int l = 0; l < NL; l++) a[l] = 1;
            addsub(mode, a); }
        else if (mode == "grow") { for (int Kp = 10; Kp <= NL; Kp++) { vector<char> a(NL, 0); for (int l = 0; l < Kp; l++) a[l] = 1; addsub("prefix:" + to_string(Kp), a); } }
        vector<int> deltas; if (deltaArg) deltas = {deltaArg}; else deltas = {1, -1};
        for (int delta : deltas) {
            // class of W: disc(W) = delta * disc(V0) (square classes; delta=+1 iff g = 2 mod 4)
            bool wsq = (delta == 1) == (discsq == 1); int cls = wsq ? 1 : 3;
            if (nn == 0 && !wsq) { printf("cfg %d: r=%d n=0 delta=%d disc(V0)=%s: DISC MISMATCH (infeasible)\n", cfg, r, delta, discsq ? "sq" : "nsq"); }
            setForm(nn, cls);
            for (size_t si = 0; si < subsets.size(); si++) {
                // build global tables for target labels
                const vector<char>& act = subsets[si];
                gLab.clear(); gNu.clear(); NT = NL; labOpts.assign(NL, {}); vector<const Opt*> gpl;
                for (int l = 0; l < NL; l++) if (act[l]) for (auto& o : OPTS[l]) { labOpts[l].push_back(gLab.size()); gLab.push_back(l); gNu.push_back(o.nu); gpl.push_back(&o); }
                NG = gLab.size();
                bool emptylab = false; int el = -1; for (int l = 0; l < NL; l++) if (act[l] && labOpts[l].empty()) { emptylab = true; el = l; break; }
                if (emptylab) { printf("cfg %d: r=%d n=%d delta=%d %s: EMPTY label %d -> INFEASIBLE nodes=0\n", cfg, r, nn, delta, names[si].c_str(), el); continue; }
                                synthMode = false; ::gp = gpl; gR = r;
                static bool init = false; if (!init) { for (int a = 0; a < 60; a++) for (int b = 0; b < 60; b++) {
                    vector<Pt> la = {pt(LABELS[a].first), pt(LABELS[a].second)}, lb = {pt(LABELS[b].first), pt(LABELS[b].second)};
                    p0c[a][b] = pval(la, lb); int sh = 0; for (int x : {LABELS[a].first, LABELS[a].second}) for (int y : {LABELS[b].first, LABELS[b].second}) sh += (x == y); shc[a][b] = sh; } init = true; }
                long nd; int mxk; bool ver; const char* res;
                if (mode == "stats") {
                    mt19937_64 rg(7); double cnt[4] = {0,0,0,0}; long S = 400000; double pop = 0; int hist[7] = {0};
                    for (long t = 0; t < S; t++) { int g1 = rg() % NG, g2 = rg() % NG; if (gLab[g1] == gLab[g2]) { t--; continue; } int mk = pairSM(g1, g2) >> 3; cnt[mk]++; }
                    for (int g = 0; g < NG; g++) hist[gNu[g]]++;
                    printf("cfg %d: r=%d n=%d disc(V0)=%s O=%.1f  P(mask0)=%.4f P(a0 only)=%.4f P(a1 only)=%.4f P(both)=%.4f  alpha=%.4f  nu-hist:", cfg, r, nn, discsq ? "sq" : "nsq", (double)NG / NL, cnt[0]/S, cnt[1]/S, cnt[2]/S, cnt[3]/S, (cnt[1] + cnt[2] + 2 * cnt[3]) / S);
                    for (int i = 0; i < 7; i++) printf(" %.3f", (double)hist[i] / NG); printf("\n"); fflush(stdout); continue; }
                if (mode.rfind("est:", 0) == 0) {
                    int dives = atoi(mode.c_str() + 4); vector<double> Nd(NL + 2, 0); double solw = 0; int full = 0; setForm(nn, cls);
                    for (int dv = 0; dv < dives; dv++) full += knuthDive(subsets[si] == act ? subsets[si] : subsets[si], Nd, solw);
                    int tcount = 0; for (int l = 0; l < NL; l++) tcount += act[l];
                    double tot = 0; int peakd = 0; double peak = 0; int lastd = 0; for (int d = 0; d <= tcount; d++) { Nd[d] /= dives; tot += Nd[d]; if (Nd[d] > peak) { peak = Nd[d]; peakd = d; } if (Nd[d] > 0) lastd = d; }
                    printf("cfg %d: r=%d n=%d delta=%d disc(V0)=%s %s targets=%d opts/label=%.1f dives=%d complete=%d: log10(tree)=%.1f peak@%d log10=%.1f deepest=%d est#sol=%.3g\n", cfg, r, nn, delta, discsq ? "sq" : "nsq", names[si].c_str(), tcount, (double)NG / max(1, tcount), dives, full, log10(max(tot, 1.0)), peakd, log10(max(peak, 1.0)), lastd, solw / dives);
                    fflush(stdout); continue; }
                if (nn == 0 && !wsq) { res = "INFEASIBLE"; nd = 0; mxk = 0; ver = true; }
                else res = runSearch(act, nd, mxk, ver);
                int tcount = 0; for (int l = 0; l < NL; l++) tcount += act[l];
                printf("cfg %d: r=%d n=%d delta=%d disc(V0)=%s %s targets=%d opts/label=%.1f nodes=%ld maxdepth=%d verified=%d -> %s\n", cfg, r, nn, delta, discsq ? "sq" : "nsq", names[si].c_str(), tcount, (double)NG / max(1, tcount), nd, mxk, (int)ver, res);
                fflush(stdout);
                if (mode == "grow" && strcmp(res, "FEASIBLE")) break;
            }
        }
    }
}
