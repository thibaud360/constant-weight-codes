// ARW-style iterated local search for maximum independent set on the conflict graph of a pool.
// Usage: ./ils pool.hex seconds seed out.hex [init.hex]
// Vertices = pool words; edge if |a&b| >= 10 (distance < 12). Writes best solution whenever improved.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

static int P; static uint32_t *W; static int *adjs, *deg; static int **adj;
static char *inS; static int *tau, *pos, *sol, ns; // solution set with positions
static int *fpos, *fre, nf;                         // free (tau==0, not in S) set
static uint64_t rs;
static int PERM[32], usePerm = 0;
static uint32_t rot(uint32_t x){
    if (usePerm){ uint32_t r = 0; for (int i = 0; i < 32; i++) if (x >> i & 1) r |= 1u << PERM[i]; return r; }
    uint32_t hi = x >> 30, lo = x & 0x3fffffff; return (hi << 30) | ((lo & 0xffffff) << 6) | (lo >> 24); }
static inline uint64_t rnd(void){ rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9*t.tv_nsec; }
static void fadd(int v){ fpos[v] = nf; fre[nf++] = v; }
static void fdel(int v){ int p = fpos[v]; int u = fre[--nf]; fre[p] = u; fpos[u] = p; fpos[v] = -1; }
// undo log
static int *ulog, nlog; static int logging;
static void ins(int v){
    inS[v] = 1; pos[v] = ns; sol[ns++] = v; if (fpos[v] >= 0) fdel(v);
    for (int i = 0; i < deg[v]; i++){ int u = adj[v][i]; if (tau[u]++ == 0 && !inS[u] && fpos[u] >= 0) fdel(u); }
    if (logging) ulog[nlog++] = v + 1;
}
static void del(int v){
    inS[v] = 0; int p = pos[v]; int u = sol[--ns]; sol[p] = u; pos[u] = p;
    for (int i = 0; i < deg[v]; i++){ int x = adj[v][i]; if (--tau[x] == 0 && !inS[x]) fadd(x); }
    if (tau[v] == 0) fadd(v);
    if (logging) ulog[nlog++] = -(v + 1);
}
static int *mark, mstamp, *cand, *queue, nq; static char *inq;
static void qpush(int v){ if (!inq[v]){ inq[v] = 1; queue[nq++] = v; } }
static void fill_free(void){ while (nf > 0){ int v = fre[rnd() % nf]; ins(v); for (int i = 0; i < deg[v]; i++) ; } }
// try (1,2)-swap on solution vertex x. returns 1 if improved.
static int try_swap(int x){
    int nc = 0;
    for (int i = 0; i < deg[x]; i++){ int u = adj[x][i]; if (!inS[u] && tau[u] == 1) cand[nc++] = u; }
    if (nc < 2) return 0;
    // random rotation for diversity
    int off = rnd() % nc;
    for (int a = 0; a < nc; a++){
        int u = cand[(a + off) % nc]; mstamp++;
        for (int i = 0; i < deg[u]; i++) mark[adj[u][i]] = mstamp;
        for (int b = 0; b < nc; b++){ int w = cand[b]; if (w != u && mark[w] != mstamp){
            del(x); ins(u); ins(w); fill_free();
            for (int i = 0; i < deg[u]; i++){ int y = adj[u][i]; for (int j = 0; j < deg[y]; j++) if (inS[adj[y][j]]) qpush(adj[y][j]); }
            qpush(u); qpush(w);
            return 1; } }
    }
    return 0;
}
static void local_search(void){
    while (nq > 0){ int x = queue[--nq]; inq[x] = 0; if (inS[x]) try_swap(x); }
}
int main(int argc, char **argv){
    if (argc < 5){ fprintf(stderr, "usage: ils pool secs seed out [init]\n"); return 1; }
    double secs = atof(argv[2]); rs = 0x9E3779B97F4A7C15ull ^ (uint64_t)atoll(argv[3]) * 0x2545F4914F6CDD1Dull; for (int i = 0; i < 10; i++) rnd();
    // symmetric mode: vertices = Z5 orbits (rotation of five 6-bit blocks, bits 30,31 fixed)
    // argv[6] = fixed words file (kept, all orbit vertices conflicting with them are dropped)
    if (getenv("PERM")){ FILE *pf = fopen(getenv("PERM"), "r"); for (int i = 0; i < 32; i++) if (fscanf(pf, "%d", &PERM[i]) != 1) return 1; fclose(pf); usePerm = 1; }
    uint32_t fx[64]; int nfx = 0;
    if (argc > 6){ FILE *g = fopen(argv[6], "r"); while (nfx < 64 && fscanf(g, "%x", &fx[nfx]) == 1) nfx++; fclose(g); }
    FILE *f = fopen(argv[1], "r"); int cap = 1 << 16; W = malloc(4*cap); P = 0; uint32_t w;
    while (fscanf(f, "%x", &w) == 1){
        uint32_t o[5]; o[0] = w; for (int k = 1; k < 5; k++) o[k] = rot(o[k-1]);
        uint32_t mn = o[0]; for (int k = 1; k < 5; k++) if (o[k] < mn) mn = o[k];
        if (mn != w) continue;            // keep only orbit representative
        if (o[1] == w) continue;          // invariant word
        int ok = 1;
        for (int k = 1; k < 5 && ok; k++) if (__builtin_popcount(w & o[k]) >= 10) ok = 0;
        for (int k = 0; k < 5 && ok; k++) for (int t = 0; t < nfx; t++) if (__builtin_popcount(o[k] & fx[t]) >= 10) ok = 0;
        if (!ok) continue;
        W[P] = w; if (++P == cap){ cap *= 2; W = realloc(W, 4*cap);} }
    fclose(f);
    uint32_t (*O)[5] = malloc(sizeof(uint32_t)*5*P);
    for (int i = 0; i < P; i++){ O[i][0] = W[i]; for (int k = 1; k < 5; k++) O[i][k] = rot(O[i][k-1]); }
    deg = calloc(P, sizeof(int)); adj = malloc(sizeof(int*)*P);
    char *A = calloc((size_t)P*P, 1); long long E = 0;
    for (int i = 0; i < P; i++) for (int j = i+1; j < P; j++){
        int c = 0; for (int k = 0; k < 5 && !c; k++) if (__builtin_popcount(W[i] & O[j][k]) >= 10) c = 1;
        if (c){ A[(size_t)i*P+j] = 1; deg[i]++; deg[j]++; E++; } }
    for (int i = 0; i < P; i++){ adj[i] = malloc(sizeof(int)*(deg[i]+1)); deg[i] = 0; }
    for (int i = 0; i < P; i++) for (int j = i+1; j < P; j++) if (A[(size_t)i*P+j]){ adj[i][deg[i]++] = j; adj[j][deg[j]++] = i; }
    free(A);
    fprintf(stderr, "orbits %d (fixed words %d), edges %lld, avg deg %.1f\n", P, nfx, E, 2.0*E/P);
    inS = calloc(P,1); tau = calloc(P,4); pos = malloc(4*P); sol = malloc(4*P); fpos = malloc(4*P); fre = malloc(4*P);
    mark = calloc(P,4); cand = malloc(4*P); queue = malloc(4*P); inq = calloc(P,1); ulog = malloc(sizeof(int)*64*P);
    int *age = calloc(P,4); int *bestS = malloc(4*P); int nbest = 0;
    nf = 0; for (int v = 0; v < P; v++){ fpos[v] = -1; fadd(v); }
    if (argc > 5 && argv[5][0] != '-'){ // init solution: insert pool words appearing in init file if feasible
        FILE *g = fopen(argv[5], "r"); int k = 0;
        while (fscanf(g, "%x", &w) == 1){ uint32_t mn = w, y = w; for (int k = 0; k < 4; k++){ y = rot(y); if (y < mn) mn = y; } w = mn; for (int v = 0; v < P; v++) if (W[v] == w){ if (!inS[v] && tau[v] == 0){ ins(v); k++; } break; } }
        fclose(g); fprintf(stderr, "init: %d words inserted\n", k);
    }
    fill_free(); for (int i = 0; i < ns; i++) qpush(sol[i]); local_search();
    nbest = ns; memcpy(bestS, sol, 4*ns);
    double t0 = now(), tl = t0; long long it = 0; int cur;
    fprintf(stderr, "start %d\n", ns);
    while (1){
        it++;
        if ((it & 255) == 0){ double t = now(); if (t - t0 > secs) break; if (t - tl > 30){ fprintf(stderr, "[%.0fs] it %lld cur %d best %d\n", t-t0, it, ns, nbest); tl = t; } }
        cur = ns; nlog = 0; logging = 1;
        // perturbation: force 1 (sometimes more) non-solution vertices, pick oldest of a few random
        int k = 1; if (rnd() % (2*ns) == 0){ k = 1; while (k < 4 && (rnd()&1)) k++; }
        for (int r = 0; r < k; r++){
            int v = -1;
            for (int tr = 0; tr < 4; tr++){ int u = rnd() % P; if (inS[u]) continue; if (v < 0 || age[u] < age[v]) v = u; }
            if (v < 0) continue;
            for (int i = 0; i < deg[v]; i++){ int u = adj[v][i]; if (inS[u]) del(u); }
            ins(v); age[v] = it;
            for (int i = 0; i < deg[v]; i++){ int y = adj[v][i]; for (int j = 0; j < deg[y]; j++) if (inS[adj[y][j]]) qpush(adj[y][j]); }
        }
        fill_free(); qpush(sol[rnd()%ns]); local_search();
        logging = 0;
        if (ns > nbest){
            nbest = ns; memcpy(bestS, sol, 4*ns);
            fprintf(stderr, "[%.1fs] it %lld new best %d orbits = %d words\n", now()-t0, it, nbest, 5*nbest+nfx);
            FILE *o = fopen(argv[4], "w"); for (int i = 0; i < ns; i++) for (int k = 0; k < 5; k++) fprintf(o, "%08x\n", O[sol[i]][k]); for (int t = 0; t < nfx; t++) fprintf(o, "%08x\n", fx[t]); fclose(o);
        }
        if (ns < cur){
            int d1 = cur - ns, d2 = nbest - ns;
            if (rnd() % (1 + d1*d2) != 0){ // revert
                for (int i = nlog-1; i >= 0; i--){ int e = ulog[i]; if (e > 0) del(e-1); else ins(-e-1); }
            }
        }
        // keep free set consistent (fill after revert should be empty)
    }
    fprintf(stderr, "done: best %d after %lld iterations\n", nbest, it);
    printf("%d\n", nbest);
    return 0;
}
