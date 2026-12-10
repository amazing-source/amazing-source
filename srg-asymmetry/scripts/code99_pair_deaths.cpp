// Death analysis engine v2 for pair configurations (CODE99 §10, Prop 10.6).
// Duality: a subspace W of the relation space K empties label l  <=>  the annihilator W^perp (in the dual,
// coordinates = option functionals F) misses the option set S_l.  So the minimal certificate dimension is
//   d_min = k - max{ dim U : U subspace of F_7^k, U ∩ S_l = ∅ for some l }.
// Single killers (d = 1) are hyperplanes U = c^perp.
// Usage: ./deaths2 data_all.txt leaflog [maxleaves] [verdict] [examples_file]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <map>
#include <algorithm>
#include <array>
using namespace std;
static const int P = 7;
static int inv7[7] = {0, 1, 4, 5, 2, 3, 6};
static inline int md(int a) { a %= P; return a < 0 ? a + P : a; }
int NX; vector<vector<int>> MX; vector<vector<vector<int>>> MB;
vector<pair<int,int>> PAIRS, LABELS;
vector<vector<int>> GRP;
int pw[8];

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

// all u-dim subspaces of F_7^k, each given as the list of codes of its nonzero vectors
// (generated lazily via RREF enumeration; callback returns true to stop)
template <class F>
bool for_subspaces(int k, int u, F&& cb) {
    if (u == 0) { vector<int> none; return cb(none); }
    vector<int> pivs(u); for (int i = 0; i < u; i++) pivs[i] = i;
    while (true) {
        // free positions: for row i, columns c > pivs[i], c not a pivot
        vector<pair<int,int>> fr;
        for (int i = 0; i < u; i++) for (int c = pivs[i] + 1; c < k; c++) if (find(pivs.begin(), pivs.end(), c) == pivs.end()) fr.push_back({i, c});
        long nf = 1; for (size_t t = 0; t < fr.size(); t++) nf *= 7;
        vector<array<int,8>> rows(u);
        for (long a = 0; a < nf; a++) {
            for (int i = 0; i < u; i++) { rows[i].fill(0); rows[i][pivs[i]] = 1; }
            long t = a; for (auto& e : fr) { rows[e.first][e.second] = t % 7; t /= 7; }
            vector<int> codes; codes.reserve(pw[u]);
            for (int comb = 1; comb < pw[u]; comb++) {
                int co[8]; int tt = comb; for (int i = 0; i < u; i++) { co[i] = tt % 7; tt /= 7; }
                int code = 0; for (int c = 0; c < k; c++) { int v = 0; for (int i = 0; i < u; i++) v += co[i] * rows[i][c]; code += (v % 7) * pw[c]; }
                codes.push_back(code);
            }
            if (cb(codes)) return true;
        }
        // next pivot combination
        int i = u - 1; while (i >= 0 && pivs[i] == k - u + i) i--;
        if (i < 0) break; pivs[i]++; for (int j = i + 1; j < u; j++) pivs[j] = pivs[j-1] + 1;
    }
    return false;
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
    long maxleaves = argc > 3 ? atol(argv[3]) : 1L << 40; const char* vf = argc > 4 ? argv[4] : "EMPTY";
    FILE* ex = fopen(argc > 5 ? argv[5] : "killers2_examples.txt", "w");
    FILE* lf = fopen(argv[2], "r"); char buf[512];
    map<int,long> kdist, dminhist, nkill_hist, killsupp, nkillable; map<string,long> killshape, dbyk;
    long nconf = 0, withkiller = 0, sumk = 0, sumproj = 0;
    while (fgets(buf, sizeof buf, lf) && nconf < maxleaves) {
        int x, b, r; char ph[256], verdict[64];
        if (sscanf(buf, "%d %d %d %255s %63s", &x, &b, &r, ph, verdict) != 5) continue;
        if (strcmp(verdict, vf) != 0) continue;
        int phi[12]; { char* s = ph; for (int i = 0; i < 12; i++) { phi[i] = strtol(s, &s, 10); s++; } }
        vector<int>& mu = MX[x]; vector<int>& nu = MB[x][b];
        int phinv[12]; for (int i = 0; i < 12; i++) phinv[phi[i]] = i;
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
        if (k == 0 || k > 6) continue;
        int Nx[12][12], Ny[12][12], Kt[12][12];
        for (int y = 0; y < 12; y++) for (int S = 0; S < 12; S++) {
            if (S == y) { Nx[y][S] = Ny[y][S] = 1 - (phi[S] == S); }
            else { Nx[y][S] = 2 - (S == (y ^ 1)) - (mu[S] == y) - (phi[S] == y); Ny[y][S] = 2 - (S == (y ^ 1)) - (nu[S] == y) - (phinv[S] == y); }
        }
        for (int S = 0; S < 12; S++) for (int T = 0; T < 12; T++)
            Kt[S][T] = (phi[S] == T) ? 1 - (S == T) : 2 - (S == T) - (phi[mu[S]] == T) - (phi[S] == nu[T]);
        vector<pair<int,int>> NA, NB; for (auto& e : PAIRS) { if (mu[e.first] != e.second) NA.push_back(e); if (nu[e.first] != e.second) NB.push_back(e); }
        int cvec[6][12]; for (int i = 0; i < k; i++) for (int Pp = 0; Pp < 12; Pp++)
            cvec[i][Pp] = md(3 * K[i][Pp] + K[i][Pp ^ 1] + 3 * K[i][12 + Pp] + K[i][12 + (Pp ^ 1)]);
        int NC = pw[k];
        vector<vector<uint64_t>> present(60, vector<uint64_t>((NC + 63) / 64, 0)); vector<vector<int>> lst(60);
        for (int li = 0; li < 60; li++) {
            int Pp = LABELS[li].first, Q = LABELS[li].second;
            for (auto& e : NA) {
                if (!Nx[Pp][e.first] || !Nx[Pp][e.second] || !Nx[Q][e.first] || !Nx[Q][e.second]) continue;
                for (auto& g : NB) {
                    if (!Ny[Pp][g.first] || !Ny[Pp][g.second] || !Ny[Q][g.first] || !Ny[Q][g.second]) continue;
                    if (!Kt[e.first][g.first] || !Kt[e.first][g.second] || !Kt[e.second][g.first] || !Kt[e.second][g.second]) continue;
                    int code = 0;
                    for (int i = 0; i < k; i++) { int v = md(K[i][e.first] + K[i][e.second] + K[i][12 + g.first] + K[i][12 + g.second] + cvec[i][Pp] + cvec[i][Q]); code += v * pw[i]; }
                    if (!(present[li][code >> 6] >> (code & 63) & 1)) { present[li][code >> 6] |= 1ULL << (code & 63); lst[li].push_back(code); }
                }
            }
        }
        vector<int> killable; for (int li = 0; li < 60; li++) if (!(present[li][0] & 1)) killable.push_back(li);
        nkillable[min((int)killable.size(), 20)]++;
        // single killers: projective c in K with c^perp ∩ S_l = ∅ (i.e. no F in S_l with F.c = 0)
        int nkill = 0, nproj = 0;
        for (int cc = 1; cc < NC; cc++) {
            int c[6]; int t = cc; for (int i = 0; i < k; i++) { c[i] = t % 7; t /= 7; }
            int lead = -1; for (int i = k - 1; i >= 0; i--) if (c[i]) { lead = i; break; }
            if (c[lead] != 1) continue; nproj++;
            int killed = -1;
            for (int li : killable) {
                bool hit = false;
                for (int code : lst[li]) { int s = 0, tt = code; for (int i = 0; i < k; i++) { s += (tt % 7) * c[i]; tt /= 7; } if (s % 7 == 0) { hit = true; break; } }
                if (!hit) { killed = li; break; }
            }
            if (killed >= 0) {
                nkill++;
                int g[24], sa = 0, sb = 0; for (int j = 0; j < 24; j++) { int v = 0; for (int i = 0; i < k; i++) v += c[i] * K[i][j]; g[j] = v % 7; }
                for (int j = 0; j < 12; j++) { sa += g[j] != 0; sb += g[12 + j] != 0; }
                killsupp[sa + sb]++;
                char sh[64]; snprintf(sh, sizeof sh, "|a|=%d |b|=%d", sa, sb); killshape[sh]++;
                if (nkill <= 3) {
                    fprintf(ex, "x=%d b=%d r=%d k=%d phi=%s label=(%d,%d) mu=", x, b, r, k, ph, LABELS[killed].first, LABELS[killed].second);
                    for (int j = 0; j < 12; j++) fprintf(ex, "%d%c", mu[j], j < 11 ? ',' : ' ');
                    fprintf(ex, "nu="); for (int j = 0; j < 12; j++) fprintf(ex, "%d%c", nu[j], j < 11 ? ',' : ' ');
                    fprintf(ex, "alpha="); for (int j = 0; j < 12; j++) fprintf(ex, "%d", g[j]);
                    fprintf(ex, " beta="); for (int j = 0; j < 12; j++) fprintf(ex, "%d", g[12 + j]);
                    fprintf(ex, "\n");
                }
            }
        }
        int dmin = nkill ? 1 : 0;
        for (int u = k - 2; u >= 0 && !dmin; u--) {
            bool found = for_subspaces(k, u, [&](const vector<int>& codes) {
                for (int li : killable) {
                    bool hit = false;
                    for (int code : codes) if (present[li][code >> 6] >> (code & 63) & 1) { hit = true; break; }
                    if (!hit) return true;
                }
                return false; });
            if (found) dmin = k - u;
        }
        dminhist[dmin]++;
        char key[32]; snprintf(key, sizeof key, "k=%d d=%d", k, dmin); dbyk[key]++;
        nconf++; withkiller += nkill > 0; kdist[k]++; nkill_hist[min(nkill, 40)]++; sumk += nkill; sumproj += nproj;
    }
    printf("configurations analysed: %ld (verdict %s); with a single killer: %ld (%.1f%%)\n", nconf, vf, withkiller, 100.0 * withkiller / max(1L, nconf));
    printf("fraction of projective relations that are single killers: %.4f\n", sumproj ? (double)sumk / sumproj : 0.0);
    printf("k distribution:"); for (auto& kv : kdist) printf(" k=%d:%ld", kv.first, kv.second); printf("\n");
    printf("number of killable labels (0 not an option functional):"); for (auto& kv : nkillable) printf(" %d:%ld", kv.first, kv.second); printf("\n");
    printf("minimal certificate dimension:"); for (auto& kv : dbyk) printf(" [%s]:%ld", kv.first.c_str(), kv.second); printf("\n");
    printf("number of single killers per configuration:"); for (auto& kv : nkill_hist) printf(" %d:%ld", kv.first, kv.second); printf("\n");
    printf("killer support |supp a|+|supp b|:"); for (auto& kv : killsupp) printf(" %d:%ld", kv.first, kv.second); printf("\n");
    printf("killer shapes:"); { vector<pair<long,string>> v; for (auto& kv : killshape) v.push_back({kv.second, kv.first}); sort(v.rbegin(), v.rend()); for (int i = 0; i < (int)v.size() && i < 16; i++) printf(" [%s]:%ld", v[i].second.c_str(), v[i].first); } printf("\n");
    fclose(ex);
}
