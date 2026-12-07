// Independent exact checker for covering arrays (kept separate from the search code on purpose).
// Reads an N x k array (one row per line, symbols as whitespace-separated integers 0..v-1) and checks
// that every set of t columns contains every one of the v^t tuples.
// Usage: ./ca_check file t v      -> prints "OK: CA(N;t,k,v)" and exits 0, or "FAIL ..." and exits 1
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
int main(int argc, char **argv){
    if (argc < 4){ fprintf(stderr, "usage: ca_check file t v\n"); return 2; }
    int t = atoi(argv[2]), v = atoi(argv[3]);
    FILE *f = fopen(argv[1], "r"); if (!f){ perror("open"); return 2; }
    int cap = 1024, N = 0, k = -1; uint8_t **A = malloc(sizeof(void*) * cap);
    char *line = NULL; size_t ll = 0;
    while (getline(&line, &ll, f) > 0){
        int vals[100000], m = 0; char *p = line, *e;
        while (1){ long x = strtol(p, &e, 10); if (e == p) break; if (x < 0 || x >= v){ printf("FAIL: symbol %ld out of range in row %d\n", x, N+1); return 1; } vals[m++] = (int)x; p = e; }
        if (m == 0) continue;
        if (k < 0) k = m; else if (m != k){ printf("FAIL: row %d has %d entries, expected %d\n", N+1, m, k); return 1; }
        if (N == cap){ cap *= 2; A = realloc(A, sizeof(void*) * cap); }
        A[N] = malloc(k); for (int i = 0; i < k; i++) A[N][i] = (uint8_t)vals[i]; N++;
    }
    fclose(f);
    if (k < t){ printf("FAIL: k=%d < t=%d\n", k, t); return 1; }
    long vt = 1; for (int i = 0; i < t; i++) vt *= v;
    uint8_t *seen = malloc(vt);
    int c[16]; for (int i = 0; i < t; i++) c[i] = i;
    long nsets = 0, missing = 0;
    while (1){
        memset(seen, 0, vt); long got = 0;
        for (int r = 0; r < N && got < vt; r++){
            long x = 0; for (int i = 0; i < t; i++) x = x * v + A[r][c[i]];
            if (!seen[x]){ seen[x] = 1; got++; }
        }
        nsets++;
        if (got < vt){
            if (missing < 5){ printf("missing %ld tuples in columns", vt - got); for (int i = 0; i < t; i++) printf(" %d", c[i]); printf("\n"); }
            missing += vt - got;
        }
        int i = t - 1; while (i >= 0 && c[i] == k - t + i) i--;
        if (i < 0) break;
        c[i]++; for (int j = i + 1; j < t; j++) c[j] = c[j-1] + 1;
    }
    if (missing){ printf("FAIL: %ld uncovered t-tuples (N=%d, t=%d, k=%d, v=%d)\n", missing, N, t, k, v); return 1; }
    printf("OK: CA(%d;%d,%d,%d): all %ld column %d-sets cover all %ld tuples\n", N, t, k, v, nsets, t, vt);
    return 0;
}
