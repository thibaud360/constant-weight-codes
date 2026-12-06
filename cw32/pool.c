// Build candidate pool: all weight-15 words with <= C conflicts (|a&b| >= 10, a != b) against a base code.
// Usage: ./pool base.hex C CAP seed out.hex
// If more than CAP words qualify, keeps lowest-conflict words first, random subset at the cut level.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <pthread.h>

static uint32_t base[4096]; static int nb, C; static int NT = 8; // overridden by NT env
static uint16_t *lists[17]; static int nlist[17];
typedef struct { uint32_t *w; uint8_t *c; size_t n, cap; } vec;
static vec res[64];
static void push(vec *v, uint32_t w, uint8_t c){ if (v->n == v->cap){ v->cap = v->cap ? 2*v->cap : 1<<16; v->w = realloc(v->w, 4*v->cap); v->c = realloc(v->c, v->cap);} v->w[v->n] = w; v->c[v->n++] = c; }
static void *work(void *p){
    int t = (int)(intptr_t)p; vec *R = &res[t];
    for (uint32_t h = t; h < 65536; h += NT){
        int k = __builtin_popcount(h); if (k > 15) continue;
        uint16_t *L = lists[15-k]; int n = nlist[15-k];
        for (int i = 0; i < n; i++){
            uint32_t w = (h<<16)|L[i]; int c = 0;
            for (int j = 0; j < nb; j++){ int x = __builtin_popcount(w & base[j]); if (x >= 10 && x < 15){ if (++c > C) break; } }
            if (c <= C) push(R, w, c);
        }
    }
    return 0;
}
int main(int argc, char **argv){
    if (argc < 6){ fprintf(stderr, "usage\n"); return 1; }
    FILE *f = fopen(argv[1], "r"); while (nb < 4096 && fscanf(f, "%x", &base[nb]) == 1) nb++; fclose(f);
    C = atoi(argv[2]); size_t cap = atol(argv[3]); srand(atoi(argv[4]));
    for (int k = 0; k <= 16; k++){ lists[k] = malloc(2*13000); nlist[k] = 0; }
    for (uint32_t v = 0; v < 65536; v++){ int k = __builtin_popcount(v); lists[k][nlist[k]++] = v; }
    pthread_t th[64]; for (int t = 0; t < NT; t++) pthread_create(&th[t], 0, work, (void*)(intptr_t)t);
    for (int t = 0; t < NT; t++) pthread_join(th[t], 0);
    size_t byc[64] = {0}, tot = 0; for (int t = 0; t < NT; t++) for (size_t i = 0; i < res[t].n; i++){ byc[res[t].c[i]]++; tot++; }
    fprintf(stderr, "base %d words; pool by conflicts:", nb); for (int c = 0; c <= C; c++) fprintf(stderr, " %d:%zu", c, byc[c]); fprintf(stderr, " total %zu\n", tot);
    FILE *o = fopen(argv[5], "w"); size_t kept = 0;
    for (int c = 0; c <= C; c++){
        size_t room = cap - kept; double pr = byc[c] <= room ? 1.0 : (double)room / byc[c];
        for (int t = 0; t < NT; t++) for (size_t i = 0; i < res[t].n; i++) if (res[t].c[i] == c && kept < cap && (pr >= 1.0 || rand() < pr * RAND_MAX)){ fprintf(o, "%08x\n", res[t].w[i]); kept++; }
    }
    fclose(o); fprintf(stderr, "kept %zu\n", kept);
    return 0;
}
