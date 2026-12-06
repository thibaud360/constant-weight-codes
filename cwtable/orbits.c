// Enumerate the orbits of a permutation group G on weight-w words of length n, keeping only orbits that
// are internally valid (all pairs within the orbit at distance >= d). Optionally keep only orbits whose
// representative has <= K conflicts with a base code (cap via a two-pass cut, like pool.c).
// Output: one orbit per line, its words in hex separated by spaces.
// Usage: ./orbits n d w gens.txt base.hex|- K CAP out.txt   (gens: one permutation per line, n integers)
#include <stdio.h>
#include <string.h>
#include "enum.h"
#define MAXG 20000
static int n, d, w, T, ng; static uint8_t (*G)[32]; static uint32_t (*TB)[4][256];
static uint32_t *base; static int nb;
static inline uint32_t app(int g, uint32_t x){ return TB[g][0][x & 255] | TB[g][1][(x >> 8) & 255] | TB[g][2][(x >> 16) & 255] | TB[g][3][x >> 24]; }
static int compl_ = 0; static uint32_t MASK;
static int rep_conf(uint32_t x, int cap){ int c = 0; for (int j = 0; j < nb; j++){ int y = __builtin_popcount(x & base[j]); if (y > T && y < w && ++c > cap) break; } return c; }
int main(int argc, char **argv){
    if (argc < 9){ fprintf(stderr, "usage: orbits n d w gens base|- K CAP out\n"); return 1; }
    n = atoi(argv[1]); d = atoi(argv[2]); w = atoi(argv[3]); T = w - d/2; int K = atoi(argv[6]); long cap = atol(argv[7]);
    G = malloc(sizeof(*G) * MAXG);
    MASK = n == 32 ? 0xffffffffu : ((1u << n) - 1);
    if (getenv("OR_COMPL") && 2*w == n) compl_ = 1;
    // read generators
    FILE *f = fopen(argv[4], "r"); int gens[64][32], ngen = 0;
    while (ngen < 64){ int ok = 1; for (int i = 0; i < n; i++) if (fscanf(f, "%d", &gens[ngen][i]) != 1){ ok = 0; break; } if (!ok) break; ngen++; }
    fclose(f);
    // group closure (BFS), identity first
    for (int i = 0; i < 32; i++) G[0][i] = i; ng = 1;
    for (int k = 0; k < ng; k++) for (int g = 0; g < ngen; g++){
        uint8_t p[32]; for (int i = 0; i < 32; i++) p[i] = i;
        for (int i = 0; i < n; i++) p[i] = gens[g][G[k][i]];
        int seen = 0; for (int m = 0; m < ng && !seen; m++) if (!memcmp(G[m], p, 32)) seen = 1;
        if (!seen){ if (ng >= MAXG){ fprintf(stderr, "group too large (> %d)\n", MAXG); return 2; } memcpy(G[ng++], p, 32); }
    }
    fprintf(stderr, "group order %d (%d generators)\n", ng, ngen);
    TB = malloc(sizeof(*TB) * ng);
    for (int g = 0; g < ng; g++) for (int b = 0; b < 4; b++) for (int v = 0; v < 256; v++){
        uint32_t r = 0; for (int i = 0; i < 8; i++) if (v >> i & 1){ int pos = 8*b + i; if (pos < n) r |= 1u << G[g][pos]; } TB[g][b][v] = r; }
    nb = 0; base = malloc(4*4096);
    if (strcmp(argv[5], "-")){ FILE *bf = fopen(argv[5], "r"); while (nb < 4096 && fscanf(bf, "%x", &base[nb]) == 1) nb++; fclose(bf); }
    enum_init();
    long hist[64] = {0}; long nvalid = 0, norb = 0;
    uint32_t *img = malloc(8*ng);
    // pass 0 stores valid representatives (up to SMAX) so pass 1 needn't re-enumerate the whole word space
    long SMAX = 8000000, ns = 0; uint32_t *sr = malloc(4*SMAX); uint8_t *sc = malloc(SMAX); int stored_ok = 1;
    for (int pass = 0; pass < 2; pass++){
        int cut = 63; double prob = 1.0; FILE *o = 0;
        if (pass == 1){
            long kept = 0; cut = -1;
            for (int k = 0; k <= K; k++){ if (kept + hist[k] <= cap){ kept += hist[k]; cut = k; } else { cut = k; prob = (double)(cap - kept) / hist[k]; break; } }
            fprintf(stderr, "orbits %ld, valid %ld; rep conflicts:", norb, nvalid); for (int k = 0; k <= K; k++) fprintf(stderr, " %d:%ld", k, hist[k]);
            fprintf(stderr, " | cut %d prob %.4f\n", cut, prob);
            o = fopen(argv[8], "w");
        }
        uint64_t rs = 88172645463325252ull;
#define ORB_BODY(fromstore) { \
            int isrep = 1; if (!(fromstore)){ for (int g = 1; g < ng; g++){ uint32_t y = app(g, word); if (y < word || (compl_ && (~y & MASK) < word)){ isrep = 0; break; } } \
            if (compl_ && (~word & MASK) < word) isrep = 0; } \
            if (isrep){ \
                if (pass == 0) norb++; \
                int ok = 1, m = 0; \
                for (int g = 0; g < ng && ok; g++){ uint32_t y = app(g, word); \
                    if (y != word){ int c = __builtin_popcount(y & word); if (c > T) ok = 0; } \
                    int dup = 0; for (int q = 0; q < m; q++) if (img[q] == y){ dup = 1; break; } if (!dup) img[m++] = y; \
                    if (compl_){ uint32_t z = ~y & MASK; if (z != word){ int c = __builtin_popcount(z & word); if (c > T) ok = 0; } \
                        dup = 0; for (int q = 0; q < m; q++) if (img[q] == z){ dup = 1; break; } if (!dup) img[m++] = z; } } \
                if (ok){ \
                    int c = (fromstore) ? sc[si] : (nb ? rep_conf(word, K) : 0); \
                    if (pass == 0){ nvalid++; if (c <= K) hist[c]++; if (c <= K){ if (ns < SMAX){ sr[ns] = word; sc[ns] = c; ns++; } else stored_ok = 0; } } \
                    else if (c < cut || (c == cut && (prob >= 1.0 || ((rs ^= rs << 13, rs ^= rs >> 7, rs ^= rs << 17), (double)(rs >> 11) / 9007199254740992.0 < prob)))){ \
                        for (int q = 0; q < m; q++) fprintf(o, q ? " %08x" : "%08x", img[q]); fputc('\n', o); } \
                } \
            } }
        if (pass == 1 && stored_ok){ for (long si = 0; si < ns; si++){ uint32_t word = sr[si]; ORB_BODY(1) } }
        else { long si = 0; (void)si; ENUM_WORDS(n, w, 0, 1, ORB_BODY(0)); }
        if (o) fclose(o);
    }
    return 0;
}
