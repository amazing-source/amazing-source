// route36: split enum36 -stream output into engine inputs.
//   enum36 ... -stream | route36 DATA 3>R22_stream 4>LOW_stream
//   leaf line "x b rank TAG phi0..phi11":
//     TAG R22         -> fd 3 as "x b mu(12) nu(12) phi(12)"   (fast22p_prod pipe - ocn=1)
//     TAG R21/R20/R19- -> fd 4 as "mu(12) nu(12) phi(12)"      (radfast prod /dev/stdin)
//     TAG DISC        -> fd 6 (if open) in the R22 format, else counted only
//   '#' lines -> fd 5 (if open) else stderr.  Final tallies -> stderr.
//   route36 DATA [K M [skip19]] : only leaves with running index i (over all leaf lines, from 0) with i % M == K are routed;
//                        with skip19, R19- leaves are counted but not routed (they are settled in a separate tail phase)
//                        (the other leaves are counted as 'skipped'); the per-part tallies are printed on stderr.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <fcntl.h>
#include <unistd.h>
using namespace std;
int main(int argc, char** argv) {
    if (argc < 2) { fprintf(stderr, "usage: route36 DATA [K M]\n"); return 1; }
    long PK = argc > 3 ? atol(argv[2]) : 0, PM = argc > 3 ? atol(argv[3]) : 1; bool SKIP19 = argc > 4 && !strcmp(argv[4], "skip19");
    if (PM < 1 || PK < 0 || PK >= PM) { fprintf(stderr, "bad part\n"); return 1; }
    FILE* f = fopen(argv[1], "r"); if (!f) { fprintf(stderr, "no data\n"); return 1; }
    int t; for (int i = 0; i < 576; i++) if (fscanf(f, "%d", &t) != 1) return 1;
    int nx; if (fscanf(f, "%d", &nx) != 1) return 1;
    vector<vector<int>> MU(nx); vector<vector<vector<int>>> NU(nx);
    for (int x = 0; x < nx; x++) {
        int pr[12], ty, st, nb; for (int j = 0; j < 12; j++) if (fscanf(f, "%d", &pr[j]) != 1) return 1;
        if (fscanf(f, "%d %d %d", &ty, &st, &nb) != 3) return 1;
        MU[x].assign(12, 0); for (int e = 0; e < 6; e++) { MU[x][pr[2*e]] = pr[2*e+1]; MU[x][pr[2*e+1]] = pr[2*e]; }
        NU[x].resize(nb);
        for (int b = 0; b < nb; b++) { int q[12], t2, sz; for (int j = 0; j < 12; j++) if (fscanf(f, "%d", &q[j]) != 1) return 1;
            if (fscanf(f, "%d %d", &t2, &sz) != 2) return 1;
            NU[x][b].assign(12, 0); for (int e = 0; e < 6; e++) { NU[x][b][q[2*e]] = q[2*e+1]; NU[x][b][q[2*e+1]] = q[2*e]; } }
    }
    fclose(f);
    auto openfd = [](int fd) -> FILE* { if (fcntl(fd, F_GETFD) == -1) return nullptr; return fdopen(fd, "w"); };
    FILE* o22 = openfd(3); FILE* olow = openfd(4); FILE* olog = openfd(5); FILE* odisc = openfd(6);
    if (!olog) olog = stderr;
    static char line[4096]; long cnt[6] = {0}; long bad = 0, idx = -1, skipped = 0;
    const char* names[5] = {"R22", "DISC", "R21", "R20", "R19-"};
    while (fgets(line, sizeof line, stdin)) {
        if (line[0] == '#' || line[0] == 'N' || line[0] == 'T') { fputs(line, olog); continue; }
        idx++; if (idx % PM != PK) { skipped++; continue; }   // not this part: skip without parsing
        int x, b, rank; char tag[16]; int phi[12]; int off = 0;
        if (sscanf(line, "%d %d %d %15s%n", &x, &b, &rank, tag, &off) != 4) { fputs(line, olog); bad++; continue; }
        char* p = line + off; bool ok = true;
        for (int i = 0; i < 12; i++) { char* e; long v = strtol(p, &e, 10); if (e == p) { ok = false; break; } phi[i] = (int)v; p = e; }
        if (!ok || x < 0 || x >= nx || b < 0 || b >= (int)NU[x].size()) { bad++; fprintf(stderr, "bad leaf: %s", line); continue; }
        int k = -1; for (int i = 0; i < 5; i++) if (!strcmp(tag, names[i])) k = i;
        if (k < 0) { bad++; fprintf(stderr, "bad tag: %s", line); continue; }
        cnt[k]++;
        FILE* out = (k == 0) ? o22 : (k == 1 ? odisc : olow);
        if (k == 4 && SKIP19) continue;
        if (!out) continue;
        if (k <= 1) fprintf(out, "%d %d", x, b);
        for (int i = 0; i < 12; i++) fprintf(out, k <= 1 || i ? " %d" : "%d", MU[x][i]);
        for (int i = 0; i < 12; i++) fprintf(out, " %d", NU[x][b][i]);
        for (int i = 0; i < 12; i++) fprintf(out, " %d", phi[i]);
        fputc('\n', out);
    }
    if (o22) fclose(o22); if (olow) fclose(olow); if (odisc) fclose(odisc);
    fprintf(stderr, "route36: part %ld/%ld R22 %ld DISC %ld R21 %ld R20 %ld R19- %ld skipped %ld bad %ld%s\n", PK, PM, cnt[0], cnt[1], cnt[2], cnt[3], cnt[4], skipped, bad, SKIP19 ? " skip19" : "");
    return bad ? 2 : 0;
}
