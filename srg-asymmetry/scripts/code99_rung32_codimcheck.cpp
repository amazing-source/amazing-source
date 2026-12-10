// C++ port of filter18.verdict for the g = 32 rung (m = 18): SIGN, EMPTY/SURVIVE (codim 0), and for rank <= 16 the
// test "is there a subspace U of K* of dimension <= c containing, for every label, one option functional"
// (c = 0, 1, 2), exactly as subspace_ok in filter18.py: labels with a zero functional impose nothing; a label with no
// option at all makes every c fail; for c = 2, U = span(d1, d2) with d1 from the smallest direction set and d2 from
// the first label not hit by d1.
// Usage: ./codimcheck data_all.txt leaves.txt     (lines "LEAF x b r phi," or "x b r phi verdict")
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
using namespace std;
static const int P = 7, M_RES = 18;
static int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
static inline int md(int a) { a %= P; return a < 0 ? a + P : a; }
int NX; vector<vector<int>> MX; vector<vector<vector<int>>> MB;
vector<pair<int,int>> PAIRS, LABELS;
int pw[10];

vector<vector<int>> nullspace(vector<vector<int>> M, int ncol) {
    int rows = M.size(), r = 0; vector<int> piv;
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

int main(int argc, char** argv) {
    pw[0] = 1; for (int i = 1; i < 10; i++) pw[i] = pw[i-1] * 7;
    FILE* f = fopen(argv[1], "r"); int t;
    for (int i = 0; i < 576; i++) if (fscanf(f, "%d", &t) != 1) return 1;
    if (fscanf(f, "%d", &NX) != 1) return 1;
    MX.resize(NX); MB.resize(NX);
    for (int x = 0; x < NX; x++) {
        int pr[12], ty, st, nb; for (int j = 0; j < 12; j++) if (fscanf(f, "%d", &pr[j]) != 1) return 1;
        if (fscanf(f, "%d %d %d", &ty, &st, &nb) != 3) return 1;
        MX[x].assign(12, 0); for (int e = 0; e < 6; e++) { MX[x][pr[2*e]] = pr[2*e+1]; MX[x][pr[2*e+1]] = pr[2*e]; }
        MB[x].resize(nb);
        for (int b = 0; b < nb; b++) {
            int q[12], t2, sz; for (int j = 0; j < 12; j++) if (fscanf(f, "%d", &q[j]) != 1) return 1;
            if (fscanf(f, "%d %d", &t2, &sz) != 2) return 1;
            MB[x][b].assign(12, 0); for (int e = 0; e < 6; e++) { MB[x][b][q[2*e]] = q[2*e+1]; MB[x][b][q[2*e+1]] = q[2*e]; }
        }
    }
    fclose(f);
    for (int a = 0; a < 12; a++) for (int b = a + 1; b < 12; b++) { PAIRS.push_back({a, b}); if (a / 2 != b / 2) LABELS.push_back({a, b}); }
    FILE* lf = fopen(argv[2], "r"); char buf[512];
    while (fgets(buf, sizeof buf, lf)) {
        char* q = buf; if (!strncmp(q, "LEAF", 4)) q += 4;
        int x, b, r; char ph[256]; if (sscanf(q, "%d %d %d %255s", &x, &b, &r, ph) != 4) continue;
        int phi[12], phinv[12]; { char* s = ph; for (int i = 0; i < 12; i++) { phi[i] = strtol(s, &s, 10); s++; } }
        for (int i = 0; i < 12; i++) phinv[phi[i]] = i;
        vector<int>& mu = MX[x]; vector<int>& nu = MB[x][b];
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
        if (neg) { printf("%d %d %d %s SIGN\n", x, b, r, ph); fflush(stdout); continue; }
        vector<vector<int>> E;
        for (int Pp = 0; Pp < 12; Pp++) {
            vector<int> r1(24, 0), r2(24, 0);
            r1[mu[Pp]] += 1; r1[Pp ^ 1] += 1; r1[12 + phi[Pp]] += 1; r1[12 + Pp] += 3; r1[12 + (Pp ^ 1)] += 1;
            r2[12 + nu[Pp]] += 1; r2[12 + (Pp ^ 1)] += 1; r2[phinv[Pp]] += 1; r2[Pp] += 3; r2[Pp ^ 1] += 1;
            for (int j = 0; j < 24; j++) { r1[j] %= P; r2[j] %= P; }
            E.push_back(r1); E.push_back(r2);
        }
        { vector<int> s1(24, 0), s2(24, 0); for (int j = 0; j < 12; j++) { s1[j] = 1; s2[12 + j] = 1; } E.push_back(s1); E.push_back(s2); }
        vector<vector<int>> K = nullspace(E, 24); int k = K.size();
        if (k != 22 - r) { printf("%d %d %d %s ERROR(k=%d)\n", x, b, r, ph, k); fflush(stdout); continue; }
        int codim = (M_RES - r) / 2;
        int cvec[10][12]; for (int i = 0; i < k; i++) for (int Pp = 0; Pp < 12; Pp++)
            cvec[i][Pp] = md(3 * K[i][Pp] + K[i][Pp ^ 1] + 3 * K[i][12 + Pp] + K[i][12 + (Pp ^ 1)]);
        int NC = pw[k]; int nwords = (NC + 63) / 64;
        // per label: has zero option, set of projective directions (canonical: first nonzero coordinate 1), as bitset + list
        vector<char> hasZero(60, 0), hasAny(60, 0);
        vector<vector<uint64_t>> dirbits(60); vector<vector<int>> dirs(60);
        for (int li = 0; li < 60; li++) {
            dirbits[li].assign(nwords, 0);
            int Pp = LABELS[li].first, Q = LABELS[li].second;
            for (auto& e : PAIRS) { int e1 = e.first, e2 = e.second; if (mu[e1] == e2) continue;
                if (!(Nx[Pp][e1] > 0 && Nx[Pp][e2] > 0 && Nx[Q][e1] > 0 && Nx[Q][e2] > 0)) continue;
                for (auto& g : PAIRS) { int f1 = g.first, f2 = g.second; if (nu[f1] == f2) continue;
                    if (!(Ny[Pp][f1] > 0 && Ny[Pp][f2] > 0 && Ny[Q][f1] > 0 && Ny[Q][f2] > 0)) continue;
                    if (!Kt[e1][f1] || !Kt[e1][f2] || !Kt[e2][f1] || !Kt[e2][f2]) continue;
                    hasAny[li] = 1;
                    int v[10]; bool zero = true;
                    for (int i = 0; i < k; i++) { v[i] = md(K[i][e1] + K[i][e2] + K[i][12 + f1] + K[i][12 + f2] + cvec[i][Pp] + cvec[i][Q]); if (v[i]) zero = false; }
                    if (zero) { hasZero[li] = 1; continue; }
                    int lead = 0; while (!v[lead]) lead++; int iv = inv7[v[lead]];
                    int code = 0; for (int i = 0; i < k; i++) code += (v[i] * iv % 7) * pw[i];
                    if (!(dirbits[li][code >> 6] >> (code & 63) & 1)) { dirbits[li][code >> 6] |= 1ULL << (code & 63); dirs[li].push_back(code); }
                } }
        }
        auto canon = [&](int* v) { int lead = 0; while (lead < k && !v[lead]) lead++; if (lead == k) return -1; int iv = inv7[v[lead]]; int code = 0; for (int i = 0; i < k; i++) code += (v[i] * iv % 7) * pw[i]; return code; };
        auto decode = [&](int code, int* v) { for (int i = 0; i < k; i++) { v[i] = code % 7; code /= 7; } };
        auto has = [&](int li, int code) { return (dirbits[li][code >> 6] >> (code & 63)) & 1; };
        bool anyNone = false; for (int li = 0; li < 60; li++) if (!hasAny[li]) anyNone = true;
        vector<int> act; for (int li = 0; li < 60; li++) if (!hasZero[li]) act.push_back(li);
        stable_sort(act.begin(), act.end(), [&](int a, int c) { return dirs[a].size() < dirs[c].size(); });
        auto ok_c = [&](int c) -> bool {
            if (anyNone) return false;
            if (act.empty()) return true;
            if (c == 0) return false;
            if (c == 1) { for (int d : dirs[act[0]]) { bool all = true; for (size_t j = 1; j < act.size() && all; j++) if (!has(act[j], d)) all = false; if (all) return true; } return false; }
            for (int d1 : dirs[act[0]]) {
                vector<int> rest; for (size_t j = 1; j < act.size(); j++) if (!has(act[j], d1)) rest.push_back(act[j]);
                if (rest.empty()) return true;
                int v1[10]; decode(d1, v1);
                for (int d2 : dirs[rest[0]]) {
                    int v2[10]; decode(d2, v2);
                    int codes[8]; codes[0] = d1;
                    for (int tt = 0; tt < 7; tt++) { int w[10]; for (int i = 0; i < k; i++) w[i] = (v2[i] + tt * v1[i]) % 7; codes[1 + tt] = canon(w); }
                    bool all = true;
                    for (size_t j = 1; j < rest.size() && all; j++) { bool hit = false; for (int q2 = 0; q2 < 8 && !hit; q2++) if (codes[q2] >= 0 && has(rest[j], codes[q2])) hit = true; if (!hit) all = false; }
                    if (all) return true;
                }
            }
            return false;
        };
        string verdict;
        if (codim == 0) verdict = (anyNone || !act.empty()) ? "EMPTY" : "SURVIVE";
        else {
            int found = -1; for (int c = 0; c <= codim; c++) if (ok_c(c)) { found = c; break; }
            if (found >= 0) verdict = "SURVIVE(codim" + to_string(found) + ")";
            else verdict = codim == 1 ? "CODIM1" : (codim == 2 ? "CODIM2" : "CODIM" + to_string(codim));
        }
        printf("%d %d %d %s %s\n", x, b, r, ph, verdict.c_str()); fflush(stdout);
    }
}
