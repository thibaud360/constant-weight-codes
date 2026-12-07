// Row-reduction search for covering arrays CA(N; t, k, v), t <= 6.
// Start from a known array (optionally a random subset of k of its columns), delete the least useful rows
// down to a target, then simulated annealing on single cells to cover every t-tuple again (objective =
// number of uncovered interactions, focused moves). Each time the array is repaired it is written out and
// one more row is removed. Stops at time limit.
// Usage: ./ca_sa start.txt t v k Ntarget secs seed outprefix
//   k <= columns of start (seeded random column subset when smaller); Ntarget: first size to try
//   (0 = start N - 1). Writes outprefix_N.txt for every repaired size N; prints "best N" at the end.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
static int t, v, k, N, NMAX; static uint8_t *A; // A[r*k + c]
static long nts, vt, NI; static uint16_t *cnt; static int32_t *pos, *unc; static long nunc;
static uint8_t *tscol; // nts * t sorted columns
static int nper; static int32_t *per_ts; static uint8_t *per_oth; static int32_t *per_w; // per column c: nper tsets
static long binom[64][8];
static uint64_t rs = 88172645463325252ull;
static inline uint64_t rnd(void){ rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline double urand(void){ return (rnd() >> 11) * (1.0 / 9007199254740992.0); }
static double now(void){ struct timespec q; clock_gettime(CLOCK_MONOTONIC, &q); return q.tv_sec + 1e-9 * q.tv_nsec; }
static long tsindex(const int *c){ long x = 0; for (int i = 0; i < t; i++) x += binom[c[i]][i+1]; return x; }
static inline void unc_add(long id){ pos[id] = (int32_t)nunc; unc[nunc++] = (int32_t)id; }
static inline void unc_del(long id){ long p = pos[id]; long last = unc[--nunc]; unc[p] = (int32_t)last; pos[last] = (int32_t)p; pos[id] = -1; }
static long tuple_of(int r, long ts){ long x = 0; const uint8_t *c = tscol + ts * t; for (int i = 0; i < t; i++) x = x * v + A[r*k + c[i]]; return x; }
static void rebuild(void){
    memset(cnt, 0, sizeof(uint16_t) * NI); nunc = 0;
    for (long ts = 0; ts < nts; ts++) for (int r = 0; r < N; r++){ long id = ts * vt + tuple_of(r, ts); if (cnt[id] < 65535) cnt[id]++; }
    for (long id = 0; id < NI; id++){ pos[id] = -1; if (!cnt[id]) unc_add(id); }
}
// remove row r (swap with last)
static void drop_row(int r){
    for (long ts = 0; ts < nts; ts++){ long id = ts * vt + tuple_of(r, ts); if (--cnt[id] == 0) unc_add(id); }
    if (r != N - 1) memcpy(A + r*k, A + (N-1)*k, k);
    N--;
}
static int least_useful_row(void){
    int best = 0; long bs = -1;
    for (int r = 0; r < N; r++){ long s = 0; for (long ts = 0; ts < nts; ts++) if (cnt[ts * vt + tuple_of(r, ts)] == 1) s++;
        if (bs < 0 || s < bs){ bs = s; best = r; } }
    return best;
}
static long *tabu_until; static int RS = 1 << 30, TENURE = 10; // RS: rows tried per move (default all; sampling diverges)
static void set_cell(int r, int c, int s){
    int old = A[r*k + c]; if (old == s) return;
    const int32_t *PT = per_ts + c*nper, *PW = per_w + c*nper;
    for (int j = 0; j < nper; j++){
        long tsj = PT[j]; const uint8_t *tc = tscol + tsj * t; long base = 0;
        for (int i = 0; i < t; i++){ int col = tc[i]; base = base * v + (col == c ? 0 : A[r*k + col]); }
        long io = tsj * vt + base + (long)old * PW[j], in = tsj * vt + base + (long)s * PW[j];
        if (--cnt[io] == 0) unc_add(io);
        if (cnt[in]++ == 0) unc_del(in);
    }
    A[r*k + c] = (uint8_t)s;
}
static void write_array(const char *path){
    FILE *o = fopen(path, "w"); for (int r = 0; r < N; r++){ for (int c = 0; c < k; c++) fprintf(o, c ? " %d" : "%d", A[r*k + c]); fputc('\n', o); } fclose(o);
}
int main(int argc, char **argv){
    if (argc < 9){ fprintf(stderr, "usage: ca_sa start t v k Ntarget secs seed outprefix\n"); return 1; }
    t = atoi(argv[2]); v = atoi(argv[3]); k = atoi(argv[4]); int Nt = atoi(argv[5]); double secs = atof(argv[6]);
    rs ^= (uint64_t)atoll(argv[7]) * 0x9E3779B97F4A7C15ull; for (int i = 0; i < 10; i++) rnd();
    for (int n = 0; n < 64; n++){ binom[n][0] = 1; for (int j = 1; j < 8; j++) binom[n][j] = n ? binom[n-1][j-1] + binom[n-1][j] : 0; }
    // read start
    int cap = 4096, K0 = -1, N0 = 0; uint8_t *S = NULL; char *line = NULL; size_t ll = 0;
    if (!strncmp(argv[1], "random:", 7)){ // random:N start
        N0 = atoi(argv[1] + 7); K0 = k; S = malloc((size_t)N0 * K0); for (long i = 0; i < (long)N0 * K0; i++) S[i] = rnd() % v;
    } else {
    FILE *f = fopen(argv[1], "r"); if (!f){ perror("start"); return 1; }
    while (getline(&line, &ll, f) > 0){ int vals[512], m = 0; char *p = line, *e; while (m < 512){ long x = strtol(p, &e, 10); if (e == p) break; vals[m++] = (int)x; p = e; }
        if (!m) continue; if (K0 < 0){ K0 = m; S = malloc((size_t)cap * K0); } if (N0 == cap){ cap *= 2; S = realloc(S, (size_t)cap * K0); }
        for (int i = 0; i < K0; i++) S[(size_t)N0*K0 + i] = (uint8_t)vals[i]; N0++; }
    fclose(f);
    }
    if (k > K0 || k > 63){ fprintf(stderr, "k too large\n"); return 1; }
    int colsel[512]; for (int i = 0; i < K0; i++) colsel[i] = i;
    if (k < K0) for (int i = 0; i < k; i++){ int j = i + rnd() % (K0 - i); int x = colsel[i]; colsel[i] = colsel[j]; colsel[j] = x; }
    N = N0; NMAX = N0; A = malloc((size_t)N0 * k);
    for (int r = 0; r < N0; r++) for (int c = 0; c < k; c++) A[r*k + c] = S[(size_t)r*K0 + colsel[c]];
    // t-sets
    vt = 1; for (int i = 0; i < t; i++) vt *= v; nts = binom[k][t]; NI = nts * vt;
    fprintf(stderr, "start N=%d k=%d (of %d), t-sets %ld, interactions %ld (%.0f MB)\n", N0, k, K0, nts, NI, NI * 6.0 / 1e6);
    tscol = malloc(nts * t); { int c[8]; for (int i = 0; i < t; i++) c[i] = i;
        while (1){ long id = tsindex(c); for (int i = 0; i < t; i++) tscol[id*t + i] = (uint8_t)c[i];
            int i = t - 1; while (i >= 0 && c[i] == k - t + i) i--; if (i < 0) break; c[i]++; for (int j = i+1; j < t; j++) c[j] = c[j-1] + 1; } }
    // per column: tsets containing it, the other columns, weight of c inside the tuple
    nper = (int)binom[k-1][t-1]; per_ts = malloc(sizeof(int32_t) * k * nper); per_oth = malloc((size_t)k * nper * (t > 1 ? t-1 : 1)); per_w = malloc(sizeof(int32_t) * k * nper);
    { int fill[64] = {0};
      for (long ts = 0; ts < nts; ts++) for (int i = 0; i < t; i++){ int c = tscol[ts*t + i]; int j = fill[c]++; per_ts[c*nper + j] = (int32_t)ts;
          long w = 1; for (int q = i + 1; q < t; q++) w *= v; per_w[c*nper + j] = (int32_t)w;
          int m = 0; for (int q = 0; q < t; q++) if (q != i) per_oth[((size_t)c*nper + j)*(t-1) + m++] = tscol[ts*t + q]; } }
    cnt = malloc(sizeof(uint16_t) * NI); pos = malloc(sizeof(int32_t) * NI); unc = malloc(sizeof(int32_t) * NI);
    rebuild();
    int israndom = !strncmp(argv[1], "random:", 7);
    if (nunc && !israndom){ fprintf(stderr, "start is not a covering array (%ld uncovered)\n", nunc); return 1; }
    if (Nt <= 0) Nt = israndom ? N0 : N0 - 1;
    while (N > Nt) drop_row(least_useful_row());
    int bestN = israndom ? 1 << 30 : N0; double t0 = now(), tend = t0 + secs; char path[1024];
    // per-weight sub-tuple helper: tuple index of tset ts in row r with column c replaced is base + s*w
    if (getenv("CA_RS")) RS = atoi(getenv("CA_RS")); if (getenv("CA_TENURE")) TENURE = atoi(getenv("CA_TENURE"));
    tabu_until = calloc((size_t)NMAX * k, sizeof(long));
    long it = 0; long bestU = nunc; double tlast = now(), tprint = now(); (void)tlast;
    fprintf(stderr, "[%.0fs] N=%d start uncovered %ld (row sample %d, tenure %d)\n", now() - t0, N, nunc, RS, TENURE);
    while (now() < tend){
        if (nunc == 0){
            bestN = N; snprintf(path, sizeof path, "%s_%d.txt", argv[8], N); write_array(path);
            fprintf(stderr, "[%.0fs] repaired N=%d -> %s\n", now() - t0, N, path); fflush(stderr);
            drop_row(least_useful_row()); bestU = nunc; tlast = now(); memset(tabu_until, 0, sizeof(long) * (size_t)NMAX * k);
            continue;
        }
        // Nurmela-style tabu move: pick an uncovered interaction; among a sample of rows, make the row cover it
        // (set the differing cells), keep the change with the smallest resulting number of uncovered
        // interactions, skipping tabu cells unless the move beats the best seen at this N.
        long id = unc[rnd() % nunc]; long ts = id / vt; long tup = id % vt;
        int sym[8]; { long x = tup; for (int i = t - 1; i >= 0; i--){ sym[i] = (int)(x % v); x /= v; } }
        const uint8_t *tc = tscol + ts * t;
        int R = N < RS ? N : RS; long bestd = 1L << 40; int bestr = -1, nties = 0;
        for (int q = 0; q < R; q++){
            int r = (R == N) ? q : (int)(rnd() % N);
            int chg[8], olds[8], m = 0, tabu = 0;
            for (int i = 0; i < t; i++){ int c = tc[i]; if (A[r*k + c] != sym[i]){ chg[m] = i; olds[m] = A[r*k + c]; m++; if (tabu_until[(long)r*k + c] > it) tabu = 1; } }
            if (!m) continue;
            long before = nunc;
            for (int j = 0; j < m; j++) set_cell(r, tc[chg[j]], sym[chg[j]]);
            long d = (long)nunc - before;
            for (int j = m - 1; j >= 0; j--) set_cell(r, tc[chg[j]], olds[j]);
            if (tabu && !(before + d < bestU)) continue;
            if (d < bestd){ bestd = d; bestr = r; nties = 1; } else if (d == bestd && rnd() % (++nties) == 0) bestr = r;
        }
        it++;
        if (bestr < 0) continue;
        for (int i = 0; i < t; i++){ int c = tc[i]; if (A[bestr*k + c] != sym[i]){ set_cell(bestr, c, sym[i]); tabu_until[(long)bestr*k + c] = it + TENURE + rnd() % (TENURE + 1); } }
        if ((long)nunc < bestU){ bestU = nunc; tlast = now(); }
        if ((it & 0x3fff) == 0 && now() - tprint > 30){ tprint = now(); fprintf(stderr, "[%.0fs] N=%d uncovered %ld (best %ld)\n", now()-t0, N, nunc, bestU); fflush(stderr); }
    }
    printf("best %d (start %d) k=%d uncovered_now %ld at N=%d\n", bestN, N0, k, nunc, N);
    return 0;
}
