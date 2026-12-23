
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc, char **argv) {
    long N = atol(argv[1]); int mode = argc > 3 ? atoi(argv[3]) : 0;
    long W = 2 * N + 8; long words = W / 64 + 2;
    uint64_t *row = calloc(words, 8), *nw = calloc(words, 8);
    long off = N + 3;
    row[off >> 6] |= 1ULL << (off & 63);
    FILE *f = fopen(argv[2], "wb");
    if (mode == 0) {
        unsigned char *out = malloc(N);
        for (long t = 0; t < N; t++) {
            out[t] = (row[off >> 6] >> (off & 63)) & 1;
            long lo = (off - t - 2) >> 6, hi = ((off + t + 2) >> 6) + 1;
            if (lo < 1) lo = 1; if (hi > words - 1) hi = words - 1;
            for (long i = lo; i <= hi; i++) {
                uint64_t l = (row[i] << 1) | (row[i-1] >> 63);
                uint64_t r = (row[i] >> 1) | (row[i+1] << 63);
                nw[i] = l ^ (row[i] | r);
            }
            uint64_t *tmp = row; row = nw; nw = tmp;
        }
        fwrite(out, 1, N, f);
    } else {
        long T = N; long cols = 2 * T + 3; long c0 = T + 1;
        unsigned char *out = malloc(cols);
        for (long t = 0; t < T; t++) {
            for (long k = 0; k < cols; k++) { long b = off - c0 + k; out[k] = (row[b >> 6] >> (b & 63)) & 1; }
            fwrite(out, 1, cols, f);
            for (long i = 0; i < words; i++) {
                uint64_t l = (row[i] << 1) | (i > 0 ? row[i-1] >> 63 : 0);
                uint64_t r = (row[i] >> 1) | (i + 1 < words ? row[i+1] << 63 : 0);
                nw[i] = l ^ (row[i] | r);
            }
            uint64_t *tmp = row; row = nw; nw = tmp;
        }
    }
    fclose(f); return 0;
}
