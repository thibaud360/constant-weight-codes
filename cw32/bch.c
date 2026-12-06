// Extended BCH [32,11,12]: build, check d=12, syndrome histogram of all weight-15 words,
// group top cosets into orbits under AGammaL(1,32), dump coset words.
// Usage: ./bch NTOP   -> writes cosets/coset_RR.hex (one hex word per line) for NTOP orbit reps
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>

static int gexp[64], glog[32];
static uint32_t col[32];        // syndrome column for each coordinate
static uint32_t synlo[65536], synhi[65536];
static uint16_t *lists[17]; static int nlist[17];
#define NS (1u<<21)
static int NT = 8;

static uint32_t syn(uint32_t w){ return synlo[w & 0xffff] ^ synhi[w >> 16]; }

static int gmul(int a,int b){ if(!a||!b) return 0; return gexp[(glog[a]+glog[b])%31]; }

typedef struct { int t; uint32_t *hist; } targ;
static void *histw(void *p){
    targ *a = p; uint32_t *H = a->hist;
    for (uint32_t h = a->t; h < 65536; h += NT){
        int k = __builtin_popcount(h); if (k > 15 || 15-k > 16) continue;
        uint32_t sh = synhi[h]; uint16_t *L = lists[15-k]; int n = nlist[15-k];
        for (int i = 0; i < n; i++) H[sh ^ synlo[L[i]]]++;
    }
    return 0;
}

static int16_t *want; static FILE **outs; static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static void *dumpw(void *p){
    targ *a = p;
    for (uint32_t h = a->t; h < 65536; h += NT){
        int k = __builtin_popcount(h); if (k > 15 || 15-k > 16) continue;
        uint32_t sh = synhi[h]; uint16_t *L = lists[15-k]; int n = nlist[15-k];
        for (int i = 0; i < n; i++){ int r = want[sh ^ synlo[L[i]]]; if (r >= 0){
            pthread_mutex_lock(&mu); fprintf(outs[r], "%08x\n", (h<<16)|L[i]); pthread_mutex_unlock(&mu);} }
    }
    return 0;
}

int main(int argc, char **argv){
    int NTOP = argc > 1 ? atoi(argv[1]) : 20;
    // GF(32) with x^5+x^2+1
    int x = 1; for (int i = 0; i < 31; i++){ gexp[i] = x; glog[x] = i; x <<= 1; if (x & 32) x ^= 0x25; }
    for (int i = 31; i < 64; i++) gexp[i] = gexp[i-31];
    // g(x) = prod over roots alpha^j, j in cyclotomic cosets of 1,3,5,7
    int isroot[31] = {0};
    for (int c = 1; c <= 10; c++){ int j = c; for (int t = 0; t < 5; t++){ isroot[j] = 1; j = (j*2)%31; } }
    int poly[32] = {0}; poly[0] = 1; int deg = 0; // coefficients in GF(32)
    for (int j = 0; j < 31; j++) if (isroot[j]){
        int r = gexp[j]; // multiply by (x + r)
        for (int i = deg+1; i >= 0; i--){ int v = (i ? poly[i-1] : 0) ^ gmul(poly[i], r); poly[i] = v; }
        deg++;
    }
    uint32_t g = 0; for (int i = 0; i <= deg; i++){ if (poly[i] > 1){ fprintf(stderr,"non-binary g\n"); return 1;} if (poly[i]) g |= 1u<<i; }
    printf("deg g = %d, g = 0x%x, k = %d\n", deg, g, 31-deg);
    // syndrome columns: x^i mod g (deg bits) | parity bit
    for (int i = 0; i < 31; i++){
        uint32_t r = 1u << i;
        for (int b = 30; b >= deg; b--) if (r >> b & 1) r ^= g << (b-deg);
        col[i] = r | (1u << deg);
    }
    col[31] = 1u << deg;
    for (uint32_t v = 0; v < 65536; v++){ uint32_t a = 0, b = 0; for (int i = 0; i < 16; i++) if (v>>i&1){ a ^= col[i]; b ^= col[16+i]; } synlo[v] = a; synhi[v] = b; }
    // enumerate codewords: m(x) g(x), plus parity
    int mind = 99, wd[33] = {0};
    for (uint32_t m = 1; m < 2048; m++){
        uint32_t c = 0; for (int i = 0; i < 11; i++) if (m>>i&1) c ^= g << i;
        if (__builtin_popcount(c) & 1) c |= 1u<<31;
        if (syn(c)) { fprintf(stderr, "syndrome bug\n"); return 1; }
        int w = __builtin_popcount(c); wd[w]++; if (w < mind) mind = w;
    }
    printf("ext BCH min distance = %d; weight distribution:", mind);
    for (int i = 0; i <= 32; i++) if (wd[i]) printf(" %d:%d", i, wd[i]); printf("\n");
    // affine-invariance check: coordinate i<31 <-> alpha^i, 31 <-> 0
    // perm for map x -> a*x^(2^f) + b
    // build 16-bit lists
    for (int k = 0; k <= 16; k++){ lists[k] = malloc(sizeof(uint16_t)*13000); nlist[k] = 0; }
    for (uint32_t v = 0; v < 65536; v++){ int k = __builtin_popcount(v); lists[k][nlist[k]++] = v; }
    uint32_t **H = malloc(sizeof(void*)*NT); pthread_t th[64]; targ ta[64];
    for (int t = 0; t < NT; t++){ H[t] = calloc(NS, 4); ta[t].t = t; ta[t].hist = H[t]; pthread_create(&th[t], 0, histw, &ta[t]); }
    for (int t = 0; t < NT; t++) pthread_join(th[t], 0);
    for (int t = 1; t < NT; t++) for (uint32_t s = 0; s < NS; s++) H[0][s] += H[t][s];
    uint32_t *hist = H[0]; uint64_t tot = 0; uint32_t mx = 0; int cnt[2000] = {0};
    for (uint32_t s = 0; s < NS; s++){ tot += hist[s]; if (hist[s] > mx) mx = hist[s]; if (hist[s] < 2000) cnt[hist[s]]++; }
    printf("total weight-15 words = %llu, max coset count = %u\n", (unsigned long long)tot, mx);
    printf("top count distribution:"); for (int c = mx; c >= 0 && c > (int)mx-30; c--) if (cnt[c]) printf(" %d:%d", c, cnt[c]); printf("\n");
    // orbit reps under AGammaL(1,32): build all 4960 permutations
    static uint8_t perms[4960][32]; int np = 0;
    for (int f = 0; f < 5; f++) for (int a = 1; a < 32; a++) for (int b = 0; b < 32; b++){
        for (int i = 0; i < 32; i++){
            int e = (i < 31) ? gexp[i] : 0; // element
            int ef = e; for (int t = 0; t < f; t++) ef = gmul(ef, ef);
            int y = gmul(a, ef) ^ b;
            perms[np][i] = y ? glog[y] : 31;
        }
        np++;
    }
    // check invariance
    for (int p = 0; p < np; p++){ uint32_t c = 0; for (int i = 0; i < 11; i++) c ^= g << i; // m=all ones
        if (__builtin_popcount(c)&1) c |= 1u<<31; uint32_t d = 0; for (int i = 0; i < 32; i++) if (c>>i&1) d |= 1u<<perms[p][i];
        if (syn(d)) { printf("WARNING: not affine invariant (perm %d)\n", p); break; } }
    // to map coset syndrome under perm, need a coset leader: syndrome -> any word with that syndrome.
    // leader via solving: columns span; pick basis greedily
    uint32_t basis_syn[21], basis_w[21]; int nb = 0;
    for (int i = 0; i < 32 && nb < 21; i++){ uint32_t s = col[i], w = 1u<<i;
        for (int j = 0; j < nb; j++) if ((s ^ basis_syn[j]) < s){ s ^= basis_syn[j]; w ^= basis_w[j]; }
        if (s){ // insert keeping reduced by leading bit
            basis_syn[nb] = s; basis_w[nb] = w; nb++;
            for (int a2 = nb-1; a2 > 0 && basis_syn[a2] > basis_syn[a2-1]; a2--){ uint32_t t1=basis_syn[a2]; basis_syn[a2]=basis_syn[a2-1]; basis_syn[a2-1]=t1; t1=basis_w[a2]; basis_w[a2]=basis_w[a2-1]; basis_w[a2-1]=t1; }
        } }
    if (nb != 21) { printf("rank %d\n", nb); return 1; }
    want = malloc(sizeof(int16_t)*NS); for (uint32_t s = 0; s < NS; s++) want[s] = -1;
    uint8_t *seen = calloc(NS, 1);
    int nrep = 0; uint32_t reps[256]; int orb[256];
    for (int c = mx; c >= 0 && nrep < NTOP; c--) for (uint32_t s = 0; s < NS && nrep < NTOP; s++) if (hist[s] == (uint32_t)c && !seen[s]){
        uint32_t s2 = s, w = 0; for (int j = 0; j < 21; j++) if ((s2 ^ basis_syn[j]) < s2){ s2 ^= basis_syn[j]; w ^= basis_w[j]; }
        if (s2 || syn(w) != s){ printf("leader bug\n"); return 1; }
        int os = 0;
        for (int p = 0; p < np; p++){ uint32_t d = 0; for (int i = 0; i < 32; i++) if (w>>i&1) d |= 1u<<perms[p][i];
            uint32_t t = syn(d); if (!seen[t]){ seen[t] = 1; os++; if (hist[t] != (uint32_t)c) printf("orbit count mismatch!\n"); } }
        want[s] = nrep; reps[nrep] = s; orb[nrep] = os; nrep++;
        printf("rep %d: syndrome %06x count %d orbit size %d\n", nrep-1, s, c, os);
    }
    system("mkdir -p cosets");
    outs = malloc(sizeof(FILE*)*nrep);
    for (int r = 0; r < nrep; r++){ char fn[64]; sprintf(fn, "cosets/coset_%02d.hex", r); outs[r] = fopen(fn, "w"); }
    for (int t = 0; t < NT; t++){ ta[t].t = t; pthread_create(&th[t], 0, dumpw, &ta[t]); }
    for (int t = 0; t < NT; t++) pthread_join(th[t], 0);
    for (int r = 0; r < nrep; r++) fclose(outs[r]);
    FILE *f = fopen("cosets/g.txt", "w"); fprintf(f, "%u %d\n", g, deg); fclose(f);
    return 0;
}
