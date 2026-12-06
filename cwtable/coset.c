// Starting points from cosets of (shortened) extended BCH / RM codes of length 32.
// The code is shortened to n coordinates (a seeded random choice of kept positions; seed 0 = first n),
// so every coset of the shortened code has min distance >= the code's distance >= d.
// Writes the weight-w words of the K best cosets to PREFIX_i.hex (n-bit words) and prints their sizes.
// Usage: ./coset n d w K seed PREFIX     (threads from env NT, default 1)
#include <stdio.h>
#include <string.h>
#include <pthread.h>
#include "enum.h"
static int gexp[64], glog[32]; static uint32_t col[32];
static int n, d, w, NT = 1, R; static uint32_t synlo[65536], synhi[65536];
static uint32_t **H;
static inline uint32_t syn(uint32_t x){ return synlo[x & 0xffff] ^ synhi[x >> 16]; }
static int gmul(int a,int b){ if(!a||!b) return 0; return gexp[(glog[a]+glog[b])%31]; }
static void *hw(void *p){ int t = (int)(intptr_t)p; uint32_t *h = H[t]; ENUM_WORDS(n, w, t, NT, { h[syn(word)]++; }); return 0; }
static int16_t *want; static FILE **outs; static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static void *dw(void *p){ int t = (int)(intptr_t)p; ENUM_WORDS(n, w, t, NT, { int r = want[syn(word)];
    if (r >= 0){ pthread_mutex_lock(&mu); fprintf(outs[r], "%08x\n", word); pthread_mutex_unlock(&mu);} }); return 0; }
int main(int argc, char **argv){
    if (argc < 7){ fprintf(stderr, "usage: coset n d w K seed prefix\n"); return 1; }
    n = atoi(argv[1]); d = atoi(argv[2]); w = atoi(argv[3]); int K = atoi(argv[4]); int seed = atoi(argv[5]);
    if (getenv("NT")) NT = atoi(getenv("NT"));
    int x = 1; for (int i = 0; i < 31; i++){ gexp[i] = x; glog[x] = i; x <<= 1; if (x & 32) x ^= 0x25; }
    for (int i = 31; i < 64; i++) gexp[i] = gexp[i-31];
    int reps[8], nr = 0;
    if (d <= 4){ reps[0]=1; nr=1; } else if (d <= 6){ reps[0]=1; reps[1]=3; nr=2; }
    else if (d <= 8){ reps[0]=1; reps[1]=3; reps[2]=5; nr=3; }
    else if (d <= 12){ reps[0]=1; reps[1]=3; reps[2]=5; reps[3]=7; nr=4; }
    else if (d <= 16){ reps[0]=1; reps[1]=3; reps[2]=5; reps[3]=7; reps[4]=11; nr=5; }
    else { fprintf(stderr, "d too large for coset start\n"); return 2; }
    int isroot[31] = {0};
    for (int r = 0; r < nr; r++){ int j = reps[r]; for (int t = 0; t < 5; t++){ isroot[j] = 1; j = (j*2)%31; } }
    int poly[32] = {0}; poly[0] = 1; int deg = 0;
    for (int j = 0; j < 31; j++) if (isroot[j]){ int r = gexp[j];
        for (int i = deg+1; i >= 0; i--){ int v = (i ? poly[i-1] : 0) ^ gmul(poly[i], r); poly[i] = v; } deg++; }
    uint32_t g = 0; for (int i = 0; i <= deg; i++) if (poly[i]) g |= 1u << i;
    R = deg + 1; // syndrome bits
    for (int i = 0; i < 31; i++){ uint32_t r = 1u << i; for (int b = 30; b >= deg; b--) if (r >> b & 1) r ^= g << (b-deg); col[i] = r | (1u << deg); }
    col[31] = 1u << deg;
    // kept coordinates
    int kept[32]; for (int i = 0; i < 32; i++) kept[i] = i;
    uint64_t rs = 0x9E3779B97F4A7C15ull * (seed + 1);
    if (seed) for (int i = 31; i > 0; i--){ rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; int j = rs % (i+1); int t = kept[i]; kept[i] = kept[j]; kept[j] = t; }
    for (uint32_t v = 0; v < 65536; v++){ uint32_t a = 0, b = 0; for (int i = 0; i < 16; i++) if (v>>i&1){ if (i < n) a ^= col[kept[i]]; if (16+i < n) b ^= col[kept[16+i]]; } synlo[v] = a; synhi[v] = b; }
    enum_init();
    size_t NS = (size_t)1 << R;
    H = malloc(sizeof(void*)*NT); pthread_t th[64];
    for (int t = 0; t < NT; t++){ H[t] = calloc(NS, 4); pthread_create(&th[t], 0, hw, (void*)(intptr_t)t); }
    for (int t = 0; t < NT; t++) pthread_join(th[t], 0);
    for (int t = 1; t < NT; t++){ for (size_t s = 0; s < NS; s++) H[0][s] += H[t][s]; free(H[t]); }
    uint32_t *hist = H[0];
    // pick K best syndromes (random tie-break via scan start)
    want = malloc(sizeof(int16_t)*NS); for (size_t s = 0; s < NS; s++) want[s] = -1;
    rs ^= 12345; rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; size_t off = rs % NS;
    for (int r = 0; r < K; r++){ uint32_t bc = 0; size_t bs = 0;
        for (size_t q = 0; q < NS; q++){ size_t s = (q + off) % NS; if (want[s] < 0 && hist[s] > bc){ bc = hist[s]; bs = s; } }
        if (!bc) { K = r; break; } want[bs] = r; printf("%d %u\n", r, bc); }
    outs = malloc(sizeof(FILE*)*K);
    for (int r = 0; r < K; r++){ char fn[512]; snprintf(fn, sizeof fn, "%s_%d.hex", argv[6], r); outs[r] = fopen(fn, "w"); }
    for (int t = 0; t < NT; t++) pthread_create(&th[t], 0, dw, (void*)(intptr_t)t);
    for (int t = 0; t < NT; t++) pthread_join(th[t], 0);
    for (int r = 0; r < K; r++) fclose(outs[r]);
    return 0;
}
