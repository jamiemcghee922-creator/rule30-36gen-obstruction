
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
static int L, drv[128], req[128];
static uint64_t rows[130];
static long long sols = 0;
static int dump = 0; static FILE *fo = NULL;
static inline uint64_t step(uint64_t row) { return (row << 1) ^ (row | (row >> 1)); }
static void dfs(int p) {
    int t = p - 2;
    if (p > 2) {
        for (int s = 0; s < t; s++) {
            uint64_t cur = (rows[s] & ~2ULL) | ((uint64_t)drv[s] << 1);
            rows[s+1] = step(cur) & ~3ULL;
        }
    }
    int r = (rows[t] >> 2) & 1;
    if (req[t] >= 0 && r != req[t]) return;
    if (t == L - 1) {
        sols++;
        if (dump) { for (int j = 2; j <= L + 1; j++) fputc('0' + (int)((rows[0] >> j) & 1), fo); fputc('\n', fo); }
        return;
    }
    for (int b = 0; b < 2; b++) {
        if (b) rows[0] |= (1ULL << (p + 1)); else rows[0] &= ~(1ULL << (p + 1));
        dfs(p + 1);
    }
    rows[0] &= ~(1ULL << (p + 1));
}
int main(int argc, char **argv) {
    L = atoi(argv[1]);
    const char *D = argv[2], *C = argv[3];
    if (argc > 4) { dump = 1; fo = fopen(argv[4], "w"); }
    for (int i = 0; i < L; i++) { drv[i] = D[i] - '0'; req[i] = (C[i] == '.') ? -1 : C[i] - '0'; }
    rows[0] = 0;
    for (int b = 0; b < 2; b++) { if (b) rows[0] |= 4ULL; else rows[0] &= ~4ULL; dfs(2); }
    if (dump) fclose(fo);
    printf("%lld\n", sols);
    return 0;
}
