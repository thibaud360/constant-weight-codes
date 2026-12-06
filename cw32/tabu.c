// Penalty-based tabu search in the full space of weight-15 words (no pool).
// Keeps M words; violation of a pair = max(0, |a&b| - 9). Objective = sum of pair-weight * violation.
// Move: in one conflicted word, swap a 1-bit out and a 0-bit in (255 moves). Breakout: when at a local
// minimum, weights of violated pairs are increased. When all violations vanish, writes the code and
// adds one more word (M+1).
// Usage: ./tabu init.hex M seconds seed out_prefix
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define MAXM 800
static int M; static uint32_t X[MAXM]; static uint8_t I[MAXM][MAXM]; static uint16_t Wt[MAXM][MAXM];
static long long tabu[MAXM][32]; static int cnt[MAXM];
static void recount(void){ for (int a = 0; a < M; a++){ cnt[a] = 0; for (int b = 0; b < M; b++) if (b != a && I[a][b] > 9) cnt[a]++; } }
static uint64_t rs; static int useW = 1; static double Temp = 0.5;
static inline uint64_t rnd(void){ rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9*t.tv_nsec; }
static uint32_t randword(void){ uint32_t w = 0; while (__builtin_popcount(w) < 15) w |= 1u << (rnd() & 31); return w; }
static void recompute(int a){ for (int b = 0; b < M; b++) if (b != a){ I[a][b] = I[b][a] = __builtin_popcount(X[a] & X[b]); } I[a][a] = 0; }
static long viol_of(int a){ long v = 0; for (int b = 0; b < M; b++) if (b != a && I[a][b] > 9) v += I[a][b] - 9; return v; }
static long total_viol(void){ long v = 0; for (int a = 0; a < M; a++) v += viol_of(a); return v/2; }
static void save(const char *pre, int m){ char fn[256]; sprintf(fn, "%s_%d.hex", pre, m); FILE *o = fopen(fn, "w"); for (int a = 0; a < m; a++) fprintf(o, "%08x\n", X[a]); fclose(o); }
static void add_word(void){ // best of many random words (min violation vs current)
    uint32_t bw = 0; long bv = 1L<<40;
    for (int t = 0; t < 3000 && bv > 1; t++){ uint32_t w = randword(); long v = 0;
        for (int b = 0; b < M; b++){ int x = __builtin_popcount(w & X[b]); if (x > 9) v += x - 9; }
        int improved = 1;
        while (improved){ improved = 0;
            for (int i = 0; i < 32 && !improved; i++) if (w >> i & 1) for (int j = 0; j < 32 && !improved; j++) if (!(w >> j & 1)){
                uint32_t w2 = (w & ~(1u<<i)) | (1u<<j); long v2 = 0;
                for (int b = 0; b < M && v2 < v; b++){ int x = __builtin_popcount(w2 & X[b]); if (x > 9) v2 += x - 9; }
                if (v2 < v){ v = v2; w = w2; improved = 1; } } }
        int dup = 0; for (int b = 0; b < M; b++) if (X[b] == w) dup = 1;
        if (!dup && v < bv){ bv = v; bw = w; } }
    X[M] = bw; M++; recompute(M-1); for (int b = 0; b < M; b++){ Wt[M-1][b] = Wt[b][M-1] = 1; }
    fprintf(stderr, "added word with violation %ld -> M=%d\n", bv, M);
}
int main(int argc, char **argv){
    if (argc < 6){ fprintf(stderr, "usage\n"); return 1; }
    int target = atoi(argv[2]); double secs = atof(argv[3]); rs = 0x12345678ABCDEFull ^ (uint64_t)atoll(argv[4]) * 0x9E3779B97F4A7C15ull; for (int i = 0; i < 20; i++) rnd();
    if (argc > 6) useW = atoi(argv[6]); if (argc > 7) Temp = atof(argv[7]);
    FILE *f = fopen(argv[1], "r"); M = 0; while (M < MAXM && fscanf(f, "%x", &X[M]) == 1) M++; fclose(f);
    for (int a = 0; a < M; a++) recompute(a);
    for (int a = 0; a < MAXM; a++) for (int b = 0; b < MAXM; b++) Wt[a][b] = 1;
    fprintf(stderr, "init %d words, violation %ld\n", M, total_viol());
    while (M < target) add_word();
    recount(); long V = total_viol(); long long it = 0; double t0 = now(), tl = t0; long bestV = V;
    int conf[MAXM]; int nconf;
    while (now() - t0 < secs){
        it++;
        if (V == 0){
            fprintf(stderr, "[%.1fs] it %lld: FEASIBLE with M=%d\n", now()-t0, it, M); save(argv[5], M);
            add_word(); recount(); V = total_viol(); bestV = V;
            for (int a = 0; a < M; a++) for (int b = 0; b < M; b++) Wt[a][b] = 1;
            continue;
        }
        if (useW == 3){ // plain Metropolis SA: random word (biased to conflicted half the time), random swap
            int a;
            if (rnd() & 1){ int k = rnd() % M; while (cnt[k] == 0) k = (k + 1) % M; a = k; } else a = rnd() % M;
            uint32_t xa = X[a]; int i, j;
            do i = rnd() & 31; while (!(xa >> i & 1));
            do j = rnd() & 31; while (xa >> j & 1);
            uint32_t nw = (xa & ~(1u<<i)) | (1u<<j); long d = 0;
            for (int b = 0; b < M; b++) if (b != a){ int o = I[a][b]; int x = o - ((X[b]>>i)&1) + ((X[b]>>j)&1);
                d += (x > 9 ? x-9 : 0) - (o > 9 ? o-9 : 0); if (x == 15) d += 100; }
            if (d > 0 && (double)(rnd() % 1000000) / 1e6 > exp(-d / Temp)) {
                if (now() - tl > 30){ tl = now(); fprintf(stderr, "[%.0fs] it %lld M=%d V=%ld best %ld\n", tl-t0, it, M, V, bestV); }
                continue; }
            X[a] = nw;
            for (int b = 0; b < M; b++) if (b != a){ int o = I[a][b]; uint8_t x = o - ((X[b] >> i) & 1) + ((X[b] >> j) & 1); I[a][b] = I[b][a] = x;
                V += (x > 9 ? x-9 : 0) - (o > 9 ? o-9 : 0);
                if (o > 9 && x <= 9){ cnt[a]--; cnt[b]--; } else if (o <= 9 && x > 9){ cnt[a]++; cnt[b]++; } }
            if (V < bestV) bestV = V;
            continue;
        }
        nconf = 0; for (int a = 0; a < M; a++) if (cnt[a] > 0) conf[nconf++] = a;
        int allconf = nconf;
        if (nconf > 2){ // min-conflicts style: endpoints of one random violated pair
            int a = conf[rnd() % nconf], k = rnd() % cnt[a], b2 = -1;
            for (int b = 0; b < M; b++) if (b != a && I[a][b] > 9 && k-- == 0){ b2 = b; break; }
            conf[0] = a; conf[1] = b2; nconf = 2; }
        // evaluate all moves of conflicted words: weighted delta
        long bestD = 1L<<50; int ba = -1, bi = -1, bj = -1, nties = 0;
        for (int c = 0; c < nconf; c++){
            int a = conf[c]; uint32_t xa = X[a];
            long D[32][32]; // D[i][j], i in xa, j not in xa
            int ones[15], zeros[17], no = 0, nz = 0;
            for (int p = 0; p < 32; p++){ if (xa >> p & 1) ones[no++] = p; else zeros[nz++] = p; }
            for (int u = 0; u < no; u++) for (int v = 0; v < nz; v++) D[ones[u]][zeros[v]] = 0;
            for (int b = 0; b < M; b++){
                if (b == a) continue; int x = I[a][b]; if (x < 9) continue;
                long w = Wt[a][b]; uint32_t xb = X[b];
                long dm = w * ((x-1 > 9 ? x-10 : 0) - (x > 9 ? x-9 : 0)); // b_i=1,b_j=0: x-1
                long dp = w * ((x+1 > 9 ? x-8 : 0) - (x > 9 ? x-9 : 0));  // b_i=0,b_j=1: x+1
                for (int u = 0; u < no; u++){ int i = ones[u]; int bi_ = xb >> i & 1;
                    for (int v = 0; v < nz; v++){ int j = zeros[v]; int bj_ = xb >> j & 1;
                        if (bi_ && !bj_) D[i][j] += dm; else if (!bi_ && bj_) D[i][j] += dp; } }
            }
            for (int u = 0; u < no; u++) for (int v = 0; v < nz; v++){
                int i = ones[u], j = zeros[v]; long d = D[i][j];
                int istabu = tabu[a][i] > it || tabu[a][j] > it;
                if (istabu) continue;
                if (d < bestD){ bestD = d; ba = a; bi = i; bj = j; nties = 1; }
                else if (d == bestD && rnd() % (++nties) == 0){ ba = a; bi = i; bj = j; }
            }
        }
        if (ba < 0) continue;
        if (useW == 1 && bestD > 0){ // local minimum: breakout - increase weights of violated pairs
            for (int c = 0; c < nconf; c++){ int a = conf[c]; for (int b = 0; b < M; b++) if (b != a && I[a][b] > 9) Wt[a][b]++; }
        }
        if (useW == 2 && bestD > 0 && (double)(rnd() % 1000000) / 1e6 > exp(-bestD / Temp)) continue;
        // apply move
        X[ba] = (X[ba] & ~(1u << bi)) | (1u << bj);
        for (int b = 0; b < M; b++) if (b != ba){ int o = I[ba][b]; uint8_t x = o - ((X[b] >> bi) & 1) + ((X[b] >> bj) & 1); I[ba][b] = I[b][ba] = x;
            V += (x > 9 ? x-9 : 0) - (o > 9 ? o-9 : 0);
            if (o > 9 && x <= 9){ cnt[ba]--; cnt[b]--; } else if (o <= 9 && x > 9){ cnt[ba]++; cnt[b]++; } }
        int tt = 7 + rnd() % 10;
        tabu[ba][bi] = it + tt; tabu[ba][bj] = it + tt;
        if (V < bestV){ bestV = V; }
        if (now() - tl > 30){ tl = now(); fprintf(stderr, "[%.0fs] it %lld M=%d V=%ld best %ld nconf %d\n", tl-t0, it, M, V, bestV, allconf); }
    }
    fprintf(stderr, "end M=%d V=%ld\n", M, V);
    return 0;
}
