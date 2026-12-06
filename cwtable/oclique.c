// Exact (time-limited) maximum weighted clique on the orbit COMPATIBILITY graph:
// vertices = valid orbits (weight = orbit size), edge = no conflicting pair across the two orbits.
// Branch and bound with a greedy weighted-colouring bound (Tomita/Kumlander style), bitset graph.
// Only searches for codes strictly larger than TARGET (e.g. the table bound), which prunes hard.
// Usage: ./oclique orbits.txt n d w TARGET seconds out.hex   (prints best size found; "exhausted" if complete)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
static int P, T, wt; static uint32_t **OW; static int *OS; static uint64_t **adj; static int WB;
static double t0, lim; static int samegroup = 0; static long long nodes; static int timeout_hit;
static int best = 0, *bestset, nbestset, *cur, ncur;
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9*t.tv_nsec; }
static inline int has(uint64_t *b, int i){ return b[i >> 6] >> (i & 63) & 1; }
static void expand(int *cand, int nc, int curw){
    if ((++nodes & 1023) == 0 && now() - t0 > lim){ timeout_hit = 1; }
    if (timeout_hit) return;
    // weighted greedy colouring: order cand, colour classes, bound = curw + cumulative max weight
    int *order = malloc(sizeof(int)*nc), *bound = malloc(sizeof(int)*nc);
    char *used = calloc(nc, 1); int done = 0, cum = 0, k = 0;
    while (done < nc){
        int cls[4096]; int ncl = 0, mx = 0;
        for (int i = 0; i < nc; i++) if (!used[i]){
            int v = cand[i], ok = 1; for (int q = 0; q < ncl; q++) if (has(adj[v], cand[cls[q]])){ ok = 0; break; }
            if (ok && ncl < 4096){ cls[ncl++] = i; used[i] = 1; if (OS[v] > mx) mx = OS[v]; } }
        cum += mx; for (int q = 0; q < ncl; q++){ order[k] = cand[cls[q]]; bound[k] = cum; k++; } done += ncl;
    }
    free(used);
    for (int i = nc - 1; i >= 0 && !timeout_hit; i--){
        if (curw + bound[i] <= best) break;
        int v = order[i];
        cur[ncur++] = v; int nw = curw + OS[v];
        if (nw > best){ best = nw; nbestset = ncur; memcpy(bestset, cur, sizeof(int)*ncur); fprintf(stderr, "[%.1fs] new best %d (%d orbits)\n", now()-t0, best, ncur); }
        int *nc2 = malloc(sizeof(int)*i); int m = 0;
        for (int j = 0; j < i; j++) if (has(adj[v], order[j])) nc2[m++] = order[j];
        if (m) expand(nc2, m, nw);
        free(nc2); ncur--;
    }
    free(order); free(bound);
}
int main(int argc, char **argv){
    if (argc < 8){ fprintf(stderr, "usage: oclique orbits n d w target secs out\n"); return 1; }
    int n = atoi(argv[2]), d = atoi(argv[3]); wt = atoi(argv[4]); T = wt - d/2; best = atoi(argv[5]); lim = atof(argv[6]);
    (void)n; if (getenv("OC_SAMEGROUP")) samegroup = 1;
    FILE *f = fopen(argv[1], "r"); int cap = 1 << 14; P = 0; OW = malloc(sizeof(void*)*cap); OS = malloc(sizeof(int)*cap);
    char *line = NULL; size_t ll = 0;
    while (getline(&line, &ll, f) > 0){
        uint32_t tmp[20000]; int m = 0; char *p = line, *e;
        while (m < 20000){ unsigned long v = strtoul(p, &e, 16); if (e == p) break; tmp[m++] = (uint32_t)v; p = e; }
        if (!m) continue;
        if (P == cap){ cap *= 2; OW = realloc(OW, sizeof(void*)*cap); OS = realloc(OS, sizeof(int)*cap); }
        OW[P] = malloc(4*m); memcpy(OW[P], tmp, 4*m); OS[P] = m; P++;
    }
    fclose(f);
    WB = (P + 63) / 64; adj = malloc(sizeof(void*)*P); long long E = 0;
    for (int i = 0; i < P; i++) adj[i] = calloc(WB, 8);
    // compatibility: no word of j conflicts with any word of i (orbits are G-invariant only if same group,
    // so test all pairs to be safe for mixed inputs)
    for (int i = 0; i < P; i++) for (int j = i+1; j < P; j++){
        int ok = 1; int na = samegroup ? 1 : OS[i];
        for (int a = 0; a < na && ok; a++) for (int b = 0; b < OS[j]; b++){ int x = __builtin_popcount(OW[i][a] & OW[j][b]); if (x > T){ ok = 0; break; } }
        if (ok){ adj[i][j >> 6] |= 1ull << (j & 63); adj[j][i >> 6] |= 1ull << (i & 63); E++; } }
    fprintf(stderr, "orbits %d, compatible pairs %lld (density %.4f), searching for > %d\n", P, E, P > 1 ? 2.0*E/((double)P*(P-1)) : 0, best);
    bestset = malloc(sizeof(int)*P); cur = malloc(sizeof(int)*P); nbestset = 0;
    int target = best;
    int *cand = malloc(sizeof(int)*P); for (int i = 0; i < P; i++) cand[i] = i;
    t0 = now(); expand(cand, P, 0);
    printf("%d %s nodes=%lld\n", best > target ? best : target, timeout_hit ? "timeout" : "exhausted", nodes);
    if (best > target){
        FILE *o = fopen(argv[7], "w"); for (int i = 0; i < nbestset; i++) for (int q = 0; q < OS[bestset[i]]; q++) fprintf(o, "%08x\n", OW[bestset[i]][q]); fclose(o);
    }
    return 0;
}
