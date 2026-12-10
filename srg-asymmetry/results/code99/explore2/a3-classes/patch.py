s=open('nspace.cpp').read()
s=s.replace("struct Opt { int e, f; int tsign; vector<int> bJ, hb; int pa, pb, fa, fb; };","struct Opt { int e, f; int tsign; vector<int> bJ, hb; int pa, pb, fa, fb; int tn; };")
s=s.replace("OPTS[li].push_back({ei, fi, tsign, bJ, hb, e1, e2, f1, f2}); };","OPTS[li].push_back({ei, fi, tsign, bJ, hb, e1, e2, f1, f2, md(5 - nrm)}); };")
s=s.replace("if (nrm != 5) { nfail++; continue; }","if (!getenv(\"NSPACE\") && nrm != 5) { nfail++; continue; }")
func=r'''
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
'''
s=s.replace("vector<vector<int>> DMX;",func+"\nvector<vector<int>> DMX;",1)
hook=r'''            if (getenv("NSPACE")) {
                SUBL.clear(); for (int l = 0; l < NL; l++) if (!SUBMODE || SUBSET[l]) SUBL.push_back(l);
                size_t tot = 0; for (int l : SUBL) tot += OPTS[l].size();
                int dsq = discsq; int dforced = getenv("NSDELTA") ? atoi(getenv("NSDELTA")) : 1;
                bool plane_sq = ((dforced == 1) == (dsq == 1));
                long n1 = 0, n2 = 0;
                int pa = 1, pb_forced = plane_sq ? 1 : 3, pb_other = plane_sq ? 3 : 1;
                int r1 = nspace_run(pa, pb_forced, r, n1);
                int r2 = nspace_run(pa, pb_other, r, n2);
                printf("cfg %d: rank %d disc=%s opts(sub)=%zu plane_forced=%s forced:%s(%ld) other:%s(%ld)\n", cfg, r, dsq ? "sq" : "nsq", tot, plane_sq ? "ell" : "hyp",
                       r1 == 1 ? "FEAS" : r1 == 0 ? "INF" : "LIM", n1, r2 == 1 ? "FEAS" : r2 == 0 ? "INF" : "LIM", n2); fflush(stdout);
                continue;
            }
'''
s=s.replace("            // compat rows are computed lazily",hook+"            // compat rows are computed lazily",1)
s=s.replace("nodelimit = argc > 4 ? atol(argv[4]) : 50000000L;","nodelimit = argc > 4 ? atol(argv[4]) : 50000000L; nslimit = getenv(\"NSLIMIT\") ? atol(getenv(\"NSLIMIT\")) : 200000;")
open('nspace.cpp','w').write(s)
