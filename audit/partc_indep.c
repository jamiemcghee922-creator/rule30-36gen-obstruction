/* Independent exhaustive counter for the hidden-boundary problem.
   Cells j = 2..L+1 unknown at t=0 (bit j of row word). Column j=1 overwritten by driver a(t) before each step.
   step: new[j] = old[j-1] XOR (old[j] OR old[j+1]). Constraint t: x(t,2) == req[t] (req=-1 -> free).
   Enumerate x(0,2), then x(0,p+1) for p=2..L, checking constraint t=p-2 once it is determined. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int L, drv[64], req[64];
static uint64_t rows[70];
static long long sols = 0;
static unsigned long long one[70][70];
static long long r35_hist[2] = {0,0};
static FILE *fo = NULL;
static int stopfirst = 0; static int found = 0;
static inline uint64_t step(uint64_t r){ return (r << 1) ^ (r | (r >> 1)); }
static void leaf(void){
    sols++;
    if (stopfirst) { found = 1; return; }
    for (int s = 0; s < L; s++){
        uint64_t cur = (rows[s] & ~2ULL) | ((uint64_t)drv[s] << 1);
        rows[s+1] = step(cur);
    }
    r35_hist[(rows[35] >> 2) & 1]++;
    for (int t = 0; t <= L; t++){
        uint64_t row = rows[t];
        if (t < L) row = (row & ~2ULL) | ((uint64_t)drv[t] << 1);
        for (int j = 1; j <= L + 1; j++){ if ((row >> j) & 1) one[t][j]++; }
    }
    if (fo){ for (int j = 2; j <= L + 1; j++) fputc('0' + (int)((rows[0] >> j) & 1), fo); fputc('\n', fo); }
}
static void dfs(int p){
    if (found) return;
    int t = p - 2;
    if (p > 2){
        for (int s = 0; s < t; s++){
            uint64_t cur = (rows[s] & ~2ULL) | ((uint64_t)drv[s] << 1);
            rows[s+1] = step(cur);
        }
    }
    int r = (rows[t] >> 2) & 1;
    if (req[t] >= 0 && r != req[t]) return;
    if (t == L - 1){ leaf(); return; }
    for (int b = 0; b < 2; b++){
        if (b) rows[0] |= (1ULL << (p + 1)); else rows[0] &= ~(1ULL << (p + 1));
        dfs(p + 1);
    }
    rows[0] &= ~(1ULL << (p + 1));
}
int main(int argc, char **argv){
    L = atoi(argv[1]);
    const char *D = argv[2], *C = argv[3];
    int map = (argc > 4 && strcmp(argv[4], "map") == 0);
    stopfirst = (argc > 4 && strcmp(argv[4], "exists") == 0);
    if (argc > 5) fo = fopen(argv[5], "w");
    for (int i = 0; i < L; i++){ drv[i] = D[i]-'0'; req[i] = (C[i]=='.') ? -1 : C[i]-'0'; }
    memset(rows, 0, sizeof rows);
    for (int b = 0; b < 2; b++){ if (b) rows[0] |= 4ULL; else rows[0] &= ~4ULL; dfs(2); }
    if (fo) fclose(fo);
    printf("solutions %lld\n", sols);
    printf("r35_hist r35=0: %lld  r35=1: %lld\n", r35_hist[0], r35_hist[1]);
    if (sols > 0 && map){
        long long forced = 0;
        printf("forced map rows t=0..%d, columns j=1..%d:\n", L, L+1);
        for (int t = 0; t <= L; t++){
            for (int j = 1; j <= L + 1; j++){
                char ch;
                if (one[t][j] == (unsigned long long)sols) ch = '1';
                else if (one[t][j] == 0) ch = '0';
                else ch = '.';
                if (ch != '.' && j >= 2) forced++;
                putchar(ch);
            }
            putchar('\n');
        }
        printf("forced cells (j>=2) %lld\n", forced);
    }
    return 0;
}
