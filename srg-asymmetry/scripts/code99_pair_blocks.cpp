// Block decomposition of pair configurations.
// The equations E1(P), E2(P) of Lemma 10.4(b) only couple points in one orbit of <mu, nu, phi, '> (a "block").
// So ker E = (+)_B ker E_B, every block carries its indicator (1_B, 1_B), and K = sum-zero part of ker E.
// For each leaf: blocks (in lines), dim ker E_B, and for EMPTY leaves which blocks the single killers use.
// Usage: ./blocks data_all.txt leaflog [maxleaves] [verdict|ALL]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <map>
#include <set>
#include <algorithm>
using namespace std;
static const int P = 7;
static int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
static inline int md(int a) { a %= P; return a < 0 ? a + P : a; }
int NX; vector<vector<int>> MX; vector<vector<vector<int>>> MB;
vector<pair<int,int>> PAIRS, LABELS; int pw[8];

int rank7(vector<vector<int>> M, int ncol) {
    int rows = M.size(), r = 0;
    for (int c = 0; c < ncol && r < rows; c++) {
        int pv = -1; for (int i = r; i < rows; i++) if (M[i][c]) { pv = i; break; }
        if (pv < 0) continue; swap(M[r], M[pv]);
        int iv = inv7[M[r][c]]; for (int j = 0; j < ncol; j++) M[r][j] = M[r][j] * iv % P;
        for (int i = 0; i < rows; i++) if (i != r && M[i][c]) { int f = M[i][c]; for (int j = 0; j < ncol; j++) M[i][j] = md(M[i][j] - f * M[r][j]); }
        r++;
    }
    return r;
}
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
    pw[0] = 1; for (int i = 1; i < 8; i++) pw[i] = pw[i-1] * 7;
    FILE* f = fopen(argv[1], "r"); int P0[24][24];
    for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) if (fscanf(f, "%d", &P0[i][j]) != 1) return 1;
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
    long maxleaves = argc > 3 ? atol(argv[3]) : 1L << 40; const char* vf = argc > 4 ? argv[4] : "ALL";
    FILE* lf = fopen(argv[2], "r"); char buf[512];
    map<string,long> structs, structs_by_verdict, killerblocks; map<int,long> kcheck;
    long nconf = 0, mismatch = 0;
    while (fgets(buf, sizeof buf, lf) && nconf < maxleaves) {
        int x, b, r; char ph[256], verdict[64];
        if (sscanf(buf, "%d %d %d %255s %63s", &x, &b, &r, ph, verdict) != 5) continue;
        if (strcmp(vf, "ALL") && strcmp(verdict, vf) != 0) continue;
        int phi[12]; { char* s = ph; for (int i = 0; i < 12; i++) { phi[i] = strtol(s, &s, 10); s++; } }
        vector<int>& mu = MX[x]; vector<int>& nu = MB[x][b];
        int phinv[12]; for (int i = 0; i < 12; i++) phinv[phi[i]] = i;
        // blocks: orbits of <mu, nu, phi, '>
        int comp[12]; for (int i = 0; i < 12; i++) comp[i] = -1; int nb = 0;
        for (int s = 0; s < 12; s++) if (comp[s] < 0) {
            vector<int> st = {s}; comp[s] = nb;
            while (!st.empty()) { int p = st.back(); st.pop_back();
                int nbrs[5] = {mu[p], nu[p], phi[p], phinv[p], p ^ 1};
                for (int q : nbrs) if (comp[q] < 0) { comp[q] = nb; st.push_back(q); } }
            nb++;
        }
        // per block: local E system
        vector<int> bl_lines(nb, 0), bl_dim(nb, 0);
        vector<vector<vector<int>>> bl_ker(nb);
        for (int B = 0; B < nb; B++) {
            vector<int> pts; for (int p = 0; p < 12; p++) if (comp[p] == B) pts.push_back(p);
            bl_lines[B] = pts.size() / 2;
            int n = pts.size(); int idx[12]; for (int i = 0; i < n; i++) idx[pts[i]] = i;
            vector<vector<int>> E;
            for (int Pp : pts) {
                vector<int> r1(2 * n, 0), r2(2 * n, 0);
                r1[idx[mu[Pp]]] += 1; r1[idx[Pp ^ 1]] += 1; r1[n + idx[phi[Pp]]] += 1; r1[n + idx[Pp]] += 3; r1[n + idx[Pp ^ 1]] += 1;
                r2[n + idx[nu[Pp]]] += 1; r2[n + idx[Pp ^ 1]] += 1; r2[idx[phinv[Pp]]] += 1; r2[idx[Pp]] += 3; r2[idx[Pp ^ 1]] += 1;
                for (int j = 0; j < 2 * n; j++) { r1[j] %= P; r2[j] %= P; }
                E.push_back(r1); E.push_back(r2);
            }
            bl_ker[B] = nullspace(E, 2 * n); bl_dim[B] = bl_ker[B].size();
        }
        int tot = 0; for (int B = 0; B < nb; B++) tot += bl_dim[B];
        // structure string: sorted (lines:dim)
        vector<pair<int,int>> sd; for (int B = 0; B < nb; B++) sd.push_back({bl_lines[B], bl_dim[B]});
        sort(sd.rbegin(), sd.rend());
        string key; for (auto& e : sd) { char t[16]; snprintf(t, sizeof t, "%d:%d ", e.first, e.second); key += t; }
        key += "| r=" + to_string(r);
        structs[key]++;
        structs_by_verdict[string(verdict) + "  " + key]++;
        // consistency: k from E on all 24 coordinates
        vector<vector<int>> Efull;
        for (int Pp = 0; Pp < 12; Pp++) {
            vector<int> r1(24, 0), r2(24, 0);
            r1[mu[Pp]] += 1; r1[Pp ^ 1] += 1; r1[12 + phi[Pp]] += 1; r1[12 + Pp] += 3; r1[12 + (Pp ^ 1)] += 1;
            r2[12 + nu[Pp]] += 1; r2[12 + (Pp ^ 1)] += 1; r2[phinv[Pp]] += 1; r2[Pp] += 3; r2[Pp ^ 1] += 1;
            for (int j = 0; j < 24; j++) { r1[j] %= P; r2[j] %= P; }
            Efull.push_back(r1); Efull.push_back(r2);
        }
        int dimkerE = 24 - rank7(Efull, 24);
        if (dimkerE != tot) mismatch++;
        { vector<vector<int>> E2 = Efull; vector<int> s1(24, 0), s2(24, 0); for (int j = 0; j < 12; j++) { s1[j] = 1; s2[12 + j] = 1; } E2.push_back(s1); E2.push_back(s2);
          int k = 24 - rank7(E2, 24); kcheck[(tot - k) * 100 + (22 - r == k)]++; }
        nconf++;
    }
    printf("configurations: %ld   (ker E = sum of block kernels fails in %ld)\n", nconf, mismatch);
    printf("dim ker E - k (and whether k = 22 - r):"); for (auto& kv : kcheck) printf(" [%d,%s]:%ld", kv.first / 100, kv.first % 100 ? "yes" : "no", kv.second); printf("\n");
    printf("block structures (lines:dim ker E_B ...) by count:\n");
    vector<pair<long,string>> v; for (auto& kv : structs_by_verdict) v.push_back({kv.second, kv.first}); sort(v.rbegin(), v.rend());
    for (int i = 0; i < (int)v.size() && i < 60; i++) printf("  %8ld  %s\n", v[i].first, v[i].second.c_str());
    printf("distinct structures: %zu\n", v.size());
}
