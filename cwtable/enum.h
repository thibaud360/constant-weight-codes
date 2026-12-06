// Shared helpers: enumerate all n-bit words of weight w (n <= 32), split into high/low 16-bit halves
// so the work can be divided among threads by the high half.
#pragma once
#include <stdint.h>
#include <stdlib.h>
#include <time.h>
static uint16_t *E_lists[17]; static int E_nlist[17];
static void enum_init(void){
    for (int k = 0; k <= 16; k++){ E_lists[k] = malloc(2*13000); E_nlist[k] = 0; }
    for (uint32_t v = 0; v < 65536; v++){ int k = __builtin_popcount(v); E_lists[k][E_nlist[k]++] = v; }
}
// call f(word, ctx) for every weight-w word of length n whose high part h satisfies h % NT == t
// low part uses min(n,16) bits
#define ENUM_WORDS(n, w, t, NT, ...) do { \
    int _lb = (n) < 16 ? (n) : 16; uint32_t _hmax = 1u << ((n) - _lb); \
    for (uint32_t _h = (t); _h < _hmax; _h += (NT)) { \
        int _kh = __builtin_popcount(_h); int _kl = (w) - _kh; if (_kl < 0 || _kl > _lb) continue; \
        uint16_t *_L = E_lists[_kl]; int _nl = E_nlist[_kl]; \
        for (int _i = 0; _i < _nl; _i++) { if (_lb < 16 && (_L[_i] >> _lb)) continue; \
            uint32_t word = (_h << _lb) | _L[_i]; __VA_ARGS__ } } } while (0)
static double now_s(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9*t.tv_nsec; }
