// Generic (any n,d,w): edge iff |a&b| > T where T = env CW_T (= w - d/2).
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
static uint64_t rs; static int T = 9;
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
    if (getenv("CW_T")) T = atoi(getenv("CW_T"));
    double secs = atof(argv[2]); rs = 0x9E3779B97F4A7C15ull ^ (uint64_t)atoll(argv[3]) * 0x2545F4914F6CDD1Dull; for (int i = 0; i < 10; i++) rnd();
    // vertices = orbits (one per line: words in hex); keep only orbits of maximal size
    FILE *f = fopen(argv[1], "r"); int cap = 1 << 14; P = 0;
    uint32_t **OW = malloc(sizeof(void*)*cap); int *OS = malloc(sizeof(int)*cap); int maxs = 0;
    char *line = NULL; size_t ll = 0;
    while (getline(&line, &ll, f) > 0){
        uint32_t tmp[20000]; int m = 0; char *p = line, *e;
        while (m < 20000){ unsigned long v = strtoul(p, &e, 16); if (e == p) break; tmp[m++] = (uint32_t)v; p = e; }
        if (!m) continue;
        if (P == cap){ cap *= 2; OW = realloc(OW, sizeof(void*)*cap); OS = realloc(OS, sizeof(int)*cap); }
        OW[P] = malloc(4*m); memcpy(OW[P], tmp, 4*m); OS[P] = m; if (m > maxs) maxs = m; P++;
    }
    fclose(f);
    { int q = 0; for (int i = 0; i < P; i++) if (OS[i] == maxs){ OW[q] = OW[i]; OS[q] = OS[i]; q++; } P = q; }
    W = malloc(4*P); for (int i = 0; i < P; i++) W[i] = OW[i][0];
    deg = calloc(P, sizeof(int)); adj = malloc(sizeof(int*)*P);
    long long E = 0; char *A = calloc((size_t)P*P, 1);
    if (!A){ fprintf(stderr, "too many orbits for adjacency matrix\n"); return 3; }
    for (int i = 0; i < P; i++) for (int j = i+1; j < P; j++){
        uint32_t r = OW[i][0]; int c = 0; for (int k = 0; k < maxs && !c; k++) if (__builtin_popcount(r & OW[j][k]) > T) c = 1;
        if (c){ A[(size_t)i*P+j] = 1; deg[i]++; deg[j]++; E++; } }
    { double mx = getenv("CW_MAXMEM") ? atof(getenv("CW_MAXMEM")) : 1.5e9;
      if (8.0*E > mx){ fprintf(stderr, "adjacency too large: %lld edges\n", E); return 3; } }
    for (int i = 0; i < P; i++){ adj[i] = malloc(sizeof(int)*(deg[i]+1)); deg[i] = 0; }
    for (int i = 0; i < P; i++) for (int j = i+1; j < P; j++) if (A[(size_t)i*P+j]){ adj[i][deg[i]++] = j; adj[j][deg[j]++] = i; }
    free(A);
    fprintf(stderr, "orbits %d of size %d, edges %lld, avg deg %.1f\n", P, maxs, E, P ? 2.0*E/P : 0);
    inS = calloc(P,1); tau = calloc(P,4); pos = malloc(4*P); sol = malloc(4*P); fpos = malloc(4*P); fre = malloc(4*P);
    mark = calloc(P,4); cand = malloc(4*P); queue = malloc(4*P); inq = calloc(P,1); ulog = malloc(sizeof(int)*64*P);
    int *age = calloc(P,4); int *bestS = malloc(4*P); int nbest = 0;
    nf = 0; for (int v = 0; v < P; v++){ fpos[v] = -1; fadd(v); }
    if (argc > 5){ // init solution: insert pool words appearing in init file if feasible
        FILE *g = fopen(argv[5], "r"); uint32_t w; int k = 0;
        while (fscanf(g, "%x", &w) == 1){ for (int v = 0; v < P; v++){ int hit = 0; for (int q = 0; q < maxs; q++) if (OW[v][q] == w){ hit = 1; break; } if (hit){ if (!inS[v] && tau[v] == 0){ ins(v); k++; } break; } } }
        fclose(g); fprintf(stderr, "init: %d words inserted\n", k);
    }
    fill_free(); for (int i = 0; i < ns; i++) qpush(sol[i]); local_search();
    nbest = ns; memcpy(bestS, sol, 4*ns);
    { FILE *o = fopen(argv[4], "w"); for (int i = 0; i < ns; i++) for (int q = 0; q < maxs; q++) fprintf(o, "%08x\n", OW[sol[i]][q]); fclose(o); }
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
            fprintf(stderr, "[%.1fs] it %lld new best %d orbits = %d words\n", now()-t0, it, nbest, nbest*maxs);
            FILE *o = fopen(argv[4], "w"); for (int i = 0; i < ns; i++) for (int q = 0; q < maxs; q++) fprintf(o, "%08x\n", OW[sol[i]][q]); fclose(o);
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
