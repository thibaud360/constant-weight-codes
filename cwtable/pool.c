// Candidate pool for MIS search: weight-w words of length n with few conflicts against a base code.
// Conflict: T < |a&b| < w (distance < d), with T = w - d/2.
// Two passes: (1) histogram of conflict counts (capped), (2) keep lowest-conflict words up to CAP,
// sampling the cut level with a deterministic hash so threads agree. Base words are always kept.
// Usage: ./pool n d w base.hex KMAX CAP seed out.hex     (threads from env NT, default 1)
#include <stdio.h>
#include <string.h>
#include <pthread.h>
#include "enum.h"
static uint32_t *base; static int nb, n, d, w, T, KMAX, NT = 1, cut; static double prob; static uint64_t salt;
static uint64_t hist[64][40]; static FILE *out; static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static inline int conflicts(uint32_t word, int cap){
    int c = 0; for (int j = 0; j < nb; j++){ int x = __builtin_popcount(word & base[j]); if (x > T && x < w){ if (++c > cap) break; } }
    return c; }
static void *p1(void *p){ int t = (int)(intptr_t)p; ENUM_WORDS(n, w, t, NT, { hist[t][conflicts(word, KMAX)]++; }); return 0; }
static inline uint64_t mix(uint64_t x){ x ^= salt; x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33; return x; }
static void *p2(void *p){ int t = (int)(intptr_t)p; char buf[1<<16]; int bl = 0;
    ENUM_WORDS(n, w, t, NT, { int c = conflicts(word, cut);
        if (c < cut || (c == cut && (double)(mix(word) >> 11) / 9007199254740992.0 < prob)){
            bl += sprintf(buf + bl, "%08x\n", word);
            if (bl > (1<<16) - 64){ pthread_mutex_lock(&mu); fwrite(buf, 1, bl, out); pthread_mutex_unlock(&mu); bl = 0; } } });
    pthread_mutex_lock(&mu); fwrite(buf, 1, bl, out); pthread_mutex_unlock(&mu); return 0; }
int main(int argc, char **argv){
    if (argc < 9){ fprintf(stderr, "usage: pool n d w base KMAX CAP seed out\n"); return 1; }
    n = atoi(argv[1]); d = atoi(argv[2]); w = atoi(argv[3]); T = w - d/2; KMAX = atoi(argv[5]); if (KMAX > 38) KMAX = 38;
    long cap = atol(argv[6]); salt = 0x5bd1e995ull * (atoi(argv[7]) + 7);
    if (getenv("NT")) NT = atoi(getenv("NT"));
    FILE *f = fopen(argv[4], "r"); int bc = 1024; base = malloc(4*bc); nb = 0;
    while (fscanf(f, "%x", &base[nb]) == 1){ if (++nb == bc){ bc *= 2; base = realloc(base, 4*bc);} } fclose(f);
    enum_init(); pthread_t th[64];
    for (int t = 0; t < NT; t++) pthread_create(&th[t], 0, p1, (void*)(intptr_t)t);
    for (int t = 0; t < NT; t++) pthread_join(th[t], 0);
    uint64_t hs[40] = {0}; for (int t = 0; t < NT; t++) for (int k = 0; k <= KMAX+1; k++) hs[k] += hist[t][k];
    long kept = 0; cut = -1; prob = 1.0;
    for (int k = 0; k <= KMAX; k++){ if (kept + (long)hs[k] <= cap){ kept += hs[k]; cut = k; prob = 1.0; } else { cut = k; prob = (double)(cap - kept) / hs[k]; break; } }
    // if all levels fit, cut = KMAX with prob 1
    fprintf(stderr, "base %d; conflicts:", nb); for (int k = 0; k <= KMAX; k++) fprintf(stderr, " %d:%llu", k, (unsigned long long)hs[k]);
    fprintf(stderr, " | cut %d prob %.4f\n", cut, prob);
    out = fopen(argv[8], "w");
    for (int t = 0; t < NT; t++) pthread_create(&th[t], 0, p2, (void*)(intptr_t)t);
    for (int t = 0; t < NT; t++) pthread_join(th[t], 0);
    fclose(out);
    return 0;
}
