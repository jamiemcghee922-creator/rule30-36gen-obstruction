
// Distinct boundary traces r(0..L-1) for right half-plane driven by a(t), with requirements req.
// Diagonal DP: after choosing initial bits x(0,2..P), cells with j+t<=P are known.
// State = (diag P, diag P-1) where diag Q holds x(t, Q-t) for t=0..Q-2 (bit t), plus trace r(0..P-2).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef struct { uint64_t d1; uint64_t d0; uint64_t trace; } St; // d1 = diag P, d0 = diag P-1
static uint64_t splitmix(uint64_t x) { x += 0x9e3779b97f4a7c15ULL; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL; x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL; return x ^ (x >> 31); }
static inline uint64_t hsh(St s) { return splitmix(s.d1 * 0x9e3779b97f4a7c15ULL ^ splitmix(s.d0) ^ splitmix(s.trace + 12345)); }
static int insert(St *tb, size_t cp, St s) {
    size_t i = hsh(s) & (cp - 1);
    while (tb[i].d1 != ~0ULL || tb[i].trace != ~0ULL) {
        if (tb[i].d1 == s.d1 && tb[i].d0 == s.d0 && tb[i].trace == s.trace) return 0;
        i = (i + 1) & (cp - 1);
    }
    tb[i] = s; return 1;
}
int L; const char *D, *Q;
static St *tab; static size_t cap, cnt;
int main(int argc, char **argv) {
    L = atoi(argv[1]); D = argv[2]; Q = argv[3];
    cap = 1 << 16; tab = malloc(cap * sizeof(St));
    memset(tab, 0xff, cap * sizeof(St)); cnt = 0;
    // P = 2: diag 2: x(0,2) (t=0); diag 1: empty
    for (int b = 0; b < 2; b++) {
        if (Q[0] != '.' && Q[0] - '0' != b) continue;
        St s = { (uint64_t)b, 0, (uint64_t)b };
        if (insert(tab, cap, s)) cnt++;
    }
    for (int P = 2; P < L + 1; P++) {
        // choose x(0,P+1); compute diag P+1 for t=1..P-1
        size_t ncap = 1 << 16; while (ncap < 4 * (2 * cnt + 16)) ncap <<= 1;
        St *nt = malloc(ncap * sizeof(St)); memset(nt, 0xff, ncap * sizeof(St)); size_t nc = 0;
        for (size_t i = 0; i < cap; i++) {
            if (tab[i].d1 == ~0ULL && tab[i].trace == ~0ULL) continue;
            for (int b = 0; b < 2; b++) {
                uint64_t nd = (uint64_t)b; // t=0: x(0,P+1)
                int ok = 1; int rnew = -1;
                for (int t = 1; t <= P - 1; t++) {
                    int j = P + 1 - t;
                    // left = x(t-1, j-1): diag (j-1 + t-1) = P-1 -> bit t-1 of d0
                    int left = (j == 2) ? (D[t - 1] - '0') : (int)((tab[i].d0 >> (t - 1)) & 1);
                    // self = x(t-1, j): diag j+t-1 = P -> bit t-1 of d1
                    int self = (int)((tab[i].d1 >> (t - 1)) & 1);
                    // right = x(t-1, j+1): diag P+1 -> bit t-1 of nd
                    int right = (int)((nd >> (t - 1)) & 1);
                    int v = left ^ (self | right);
                    nd |= (uint64_t)v << t;
                    if (j == 2) rnew = v;
                }
                if (rnew >= 0) {
                    int tt = P - 1; // boundary time
                    if (Q[tt] != '.' && Q[tt] - '0' != rnew) ok = 0;
                }
                if (!ok) continue;
                St s = { nd, tab[i].d1, tab[i].trace | (rnew >= 0 ? ((uint64_t)rnew << (P - 1)) : 0) };
                if (insert(nt, ncap, s)) nc++;
            }
        }
        free(tab); tab = nt; cap = ncap; cnt = nc;
    }
    // distinct traces
    size_t tcap = 1; while (tcap < 4 * cnt + 16) tcap <<= 1;
    uint64_t *ts = malloc(tcap * 8); memset(ts, 0xff, tcap * 8); size_t ntr = 0;
    for (size_t i = 0; i < cap; i++) {
        if (tab[i].d1 == ~0ULL && tab[i].trace == ~0ULL) continue;
        uint64_t tr = tab[i].trace; size_t j = splitmix(tr) & (tcap - 1);
        while (ts[j] != ~0ULL && ts[j] != tr) j = (j + 1) & (tcap - 1);
        if (ts[j] == ~0ULL) { ts[j] = tr; ntr++; }
    }
    printf("%zu states %zu\n", ntr, cnt);
    return 0;
}
