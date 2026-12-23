
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "rb");
    int nmax = atoi(argv[2]);
    unsigned char *s = malloc(nmax + 1);
    if (fread(s, 1, nmax, f) != (size_t)nmax) return 1;
    fclose(f);
    unsigned char *C = calloc(nmax + 1, 1), *B = calloc(nmax + 1, 1), *T = malloc(nmax + 1);
    C[0] = 1; B[0] = 1;
    int Lc = 0, m = 1;
    int cps[64], ncp = 0;
    char *tok = strtok(argv[3], ",");
    while (tok) { cps[ncp++] = atoi(tok); tok = strtok(NULL, ","); }
    int *jumps = malloc(sizeof(int) * (nmax + 1)); int nj = 0;
    for (int n = 0; n < nmax; n++) {
        int d = s[n];
        for (int i = 1; i <= Lc; i++) d ^= C[i] & s[n - i];
        if (d) {
            memcpy(T, C, nmax + 1);
            for (int i = 0; i + m <= nmax; i++) C[i + m] ^= B[i];
            if (2 * Lc <= n) { Lc = n + 1 - Lc; memcpy(B, T, nmax + 1); m = 1; jumps[nj++] = n + 1; }
            else m++;
        } else m++;
        for (int q = 0; q < ncp; q++) if (cps[q] == n + 1) printf("L %d %d\n", n + 1, Lc);
    }
    printf("jumps");
    for (int i = 0; i < nj; i++) printf(" %d", jumps[i]);
    printf("\n");
    return 0;
}
