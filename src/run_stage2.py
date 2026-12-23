#!/usr/bin/env python3
"""
Stage 2 of a Rule 30 harmonics / interacting-wave investigation.

Parts
  A  multi-wave harmonics, beating, wave packets, colliding fronts, mod-3 out-of-sample test
  B  pattern-in-the-chaos: GF(2) linear complexity, RQA, nonlinear/higher-order predictability
  C  Hidden-Boundary Archive: 36-generation obstruction, MUS, repeatable branching, single-seed relevance

Usage:  python3 run_stage2.py      (writes stage2_results.json next to this script)
Requires: numpy, scipy, gcc (compiles the small C helpers below into <repo>/build/,
or into the directory given by the RULE30_BUILD_DIR environment variable).
Optional: z3-solver (only used for the MUS enumeration in Part C; pip install z3-solver).
Run from anywhere:  python3 src/run_stage2.py   (writes src/stage2_results.json).
Conventions: c(t) = centre cell at time t, t = 0..N-1, c(0) = 1, single seed (same as Stage 1).
Nulls: i.i.d. fair coins of the same length through the identical pipeline.  p = (1 + #{null >= obs})/(M+1) etc.
Seed 20261225.
"""
import json, math, os, subprocess, sys, time, itertools
import numpy as np
from scipy import stats, signal

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("RULE30_BUILD_DIR", os.path.join(os.path.dirname(HERE), "build"))
os.makedirs(BIN, exist_ok=True)
SEED = 20261225
rng = np.random.default_rng(SEED)
T0 = time.time()
RES = {"meta": {"seed": SEED, "convention": "c(t), t=0..N-1, c(0)=1, single seed",
                "p_value_convention": "Monte Carlo p = (1 + #{null at least as extreme})/(M+1)"}}
POOL = None
NPROC = min(8, os.cpu_count() or 1)

def pmap(fn, items):
    items = list(items)
    if POOL is None or len(items) < 4:
        return [fn(x) for x in items]
    return POOL.map(fn, items, chunksize=max(1, len(items) // (4 * NPROC)))

TESTS = []   # family of Stage-2 hypothesis tests for multiple-testing correction

def log(*a):
    print(f"[{time.time()-T0:7.1f}s]", *a, flush=True)

# ----------------------------------------------------------------------------- C helpers
GEN_C = r"""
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
"""
BM_C = r"""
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
"""
# Right-cone DFS counter. Right half-plane j>=2 driven by a(t)=x(t,1) (bit 1 of the row before stepping).
# Counts initial assignments x(0,2..L+1) consistent with boundary requirements ('.' free).
SOLVER_C = r"""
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
"""

TRACEDP_C = r"""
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
"""

def build_helpers():
    for name, src in [("genrule30", GEN_C), ("bm", BM_C), ("conesolver", SOLVER_C), ("tracedp", TRACEDP_C)]:
        cpath = os.path.join(BIN, name + ".c"); bpath = os.path.join(BIN, name)
        with open(cpath, "w") as f: f.write(src)
        subprocess.run(["gcc", "-O3", "-o", bpath, cpath], check=True)

def gen_centre(N):
    p = os.path.join(BIN, f"c_{N}.bin")
    subprocess.run([os.path.join(BIN, "genrule30"), str(N), p, "0"], check=True)
    return np.fromfile(p, dtype=np.uint8)

def gen_spacetime(T):
    p = os.path.join(BIN, f"st_{T}.bin")
    subprocess.run([os.path.join(BIN, "genrule30"), str(T), p, "1"], check=True)
    cols = 2 * T + 3
    G = np.fromfile(p, dtype=np.uint8).reshape(T, cols)
    return G, T + 1   # column index of x=0

def bm_profile(bits, nmax, cps):
    p = os.path.join(BIN, "bm_in.bin"); bits[:nmax].astype(np.uint8).tofile(p)
    out = subprocess.run([os.path.join(BIN, "bm"), p, str(nmax), ",".join(map(str, cps))],
                         check=True, capture_output=True, text=True).stdout.split("\n")
    prof = {}; jumps = []
    for line in out:
        if line.startswith("L "):
            _, n, l = line.split(); prof[int(n)] = int(l)
        elif line.startswith("jumps"):
            jumps = [int(v) for v in line.split()[1:]]
    return prof, jumps

def cone_count(L, driver, req, dump_path=None):
    cmd = [os.path.join(BIN, "conesolver"), str(L), driver, req] + ([dump_path] if dump_path else [])
    return int(subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.strip())

# ----------------------------------------------------------------------------- stats helpers
def mc(obs, nulls, tail="upper"):
    nulls = np.asarray(nulls, float); obs = float(obs); M = len(nulls)
    sd = float(nulls.std(ddof=1)) if M > 1 else 0.0
    z = (obs - float(nulls.mean())) / sd if sd > 0 else 0.0
    if tail == "upper": p = (1 + np.sum(nulls >= obs)) / (M + 1)
    elif tail == "lower": p = (1 + np.sum(nulls <= obs)) / (M + 1)
    else: p = (1 + np.sum(np.abs(nulls - nulls.mean()) >= abs(obs - nulls.mean()))) / (M + 1)
    return {"obs": obs, "null_mean": float(nulls.mean()), "null_sd": sd, "z": float(z),
            "p": float(p), "tail": tail, "M": int(M)}

def record(part, name, res):
    res = dict(res); res["part"] = part; res["test"] = name
    TESTS.append(res)
    return res

def bh(pvals):
    p = np.asarray(pvals, float); n = len(p); order = np.argsort(p)
    adj = np.empty(n); prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        prev = min(prev, p[i] * n / rank); adj[i] = prev
    return adj

# ============================================================================= PART A
def part_a(c20):
    A = {}
    N20 = len(c20)
    # ---- A1 mod-3 out-of-sample
    def mod3_stats(c, t0):
        t = np.arange(t0, len(c))
        out = {"t_range": [int(t0), int(len(c))], "residues": {}}
        chi = 0.0
        for r in range(3):
            sel = (t % 3) == r
            n = int(sel.sum()); k = int(c[t0:][sel].sum())
            z = (k - n / 2) / math.sqrt(n / 4)
            pv = float(stats.binomtest(k, n, 0.5).pvalue)
            out["residues"][r] = {"n": n, "ones": k, "P1": k / n, "z": z, "binom_two_sided_p": pv}
            chi += z * z
        out["chi2_df3"] = chi; out["chi2_p"] = float(stats.chi2.sf(chi, 3))
        # direct contrast residue 1 vs pooled 0,2 (two-proportion z), two-sided
        r1 = out["residues"][1]; o = [out["residues"][0], out["residues"][2]]
        k0 = o[0]["ones"] + o[1]["ones"]; n0 = o[0]["n"] + o[1]["n"]
        p_all = (r1["ones"] + k0) / (r1["n"] + n0)
        se = math.sqrt(p_all * (1 - p_all) * (1 / r1["n"] + 1 / n0))
        zc = (r1["P1"] - k0 / n0) / se
        out["contrast_res1_vs_others"] = {"diff": r1["P1"] - k0 / n0, "z": zc,
                                          "two_sided_p": float(2 * stats.norm.sf(abs(zc)))}
        return out
    A["A1_mod3_stage1_region_[0,2^18)"] = mod3_stats(c20[:1 << 18], 0)
    A["A1_mod3_heldout_[2^18,2^20)"] = mod3_stats(c20, 1 << 18)
    A["A1_mod3_cumulative_[0,2^20)"] = mod3_stats(c20, 0)
    # held-out by quarter of the held-out region (stability)
    ho = []
    q = (1 << 20) - (1 << 18)
    for i in range(3):
        a = (1 << 18) + i * (q // 3); b = (1 << 18) + (i + 1) * (q // 3) if i < 2 else 1 << 20
        s = mod3_stats(c20[:b], a); ho.append({"range": [a, b], "P1": [s["residues"][r]["P1"] for r in range(3)],
                                               "contrast_z": s["contrast_res1_vs_others"]["z"]})
    A["A1_mod3_heldout_thirds"] = ho
    h = A["A1_mod3_heldout_[2^18,2^20)"]
    record("A", "A1_mod3_heldout_chi2", {"obs": h["chi2_df3"], "p": h["chi2_p"], "tail": "chi2 analytic", "null_mean": 3.0})
    record("A", "A1_mod3_heldout_contrast_res1", {"obs": h["contrast_res1_vs_others"]["z"],
                                                 "p": h["contrast_res1_vs_others"]["two_sided_p"], "tail": "two-sided analytic"})
    log("A1 done")

    # ---- A2 multi-frequency superpositions, train/test
    N = 1 << 18; ntr = 1 << 17
    Ks = [2, 3, 5, 10, 25]
    def multiwave(c):
        s = 2.0 * c[:N].astype(float) - 1.0
        tr, te = s[:ntr], s[ntr:]
        F = np.fft.rfft(tr - tr.mean()); P = np.abs(F) ** 2
        idx = np.argsort(P[1:])[::-1] + 1
        top = idx[:max(Ks)]
        # parabolic (quadratic) interpolation on log-power
        ref = []
        lp = np.log(P + 1e-300)
        for k in top:
            if 1 <= k < len(P) - 1:
                a, b, cc = lp[k - 1], lp[k], lp[k + 1]
                den = a - 2 * b + cc
                d = 0.5 * (a - cc) / den if den != 0 else 0.0
                d = float(np.clip(d, -0.5, 0.5))
            else: d = 0.0
            ref.append((k + d) / ntr)
        bin_f = [k / ntr for k in top]
        out = {}
        tt_all = np.arange(N, dtype=float)
        for label, freqs in (("bin", bin_f), ("interp", ref)):
            ang = 2 * np.pi * np.outer(tt_all, np.asarray(freqs, float))
            Dall = np.empty((N, 1 + 2 * len(freqs)))
            Dall[:, 0] = 1.0; Dall[:, 1::2] = np.cos(ang); Dall[:, 2::2] = np.sin(ang)
            for K in Ks:
                D_ = Dall[:, :1 + 2 * K]
                Dtr, Dte = D_[:ntr], D_[ntr:]
                if label == "bin":
                    beta = np.linalg.solve(Dtr.T @ Dtr, Dtr.T @ tr)
                else:
                    beta, *_ = np.linalg.lstsq(Dtr, tr, rcond=None)
                ytr = Dtr @ beta; yte = Dte @ beta
                r_te = float(np.corrcoef(te, yte)[0, 1]) if yte.std() > 0 else 0.0
                acc = float(np.mean(np.sign(yte) == te))
                r_tr = float(np.corrcoef(tr, ytr)[0, 1])
                out[(label, K)] = (r_te, acc, r_tr)
        return out, [float(f) for f in bin_f[:5]]
    obs_mw, topf = multiwave(c20)
    null_mw = [x[0] for x in pmap(multiwave, NULLS_18)]
    MW = {"top5_train_bin_frequencies_cycles_per_step": topf}
    for key, (r_te, acc, r_tr) in obs_mw.items():
        label, K = key
        MW[f"{label}_K{K}"] = {
            "test_pearson_r": record("A", f"A2_multiwave_{label}_K{K}_test_r", mc(r_te, [n[key][0] for n in null_mw], "upper")),
            "test_sign_accuracy": record("A", f"A2_multiwave_{label}_K{K}_test_acc", mc(acc, [n[key][1] for n in null_mw], "upper")),
            "train_pearson_r_in_sample": r_tr}
    A["A2_multiwave_superposition"] = MW
    log("A2 multiwave done")

    # ---- A2b envelope modulation (beating) spectra
    bands = [(0.5 / 2 ** (k + 1), 0.5 / 2 ** k) for k in range(8)]   # (0.25,0.5], (0.125,0.25], ...
    def envelope_stats(c):
        s = 2.0 * c[:N].astype(float) - 1.0
        S = np.fft.fft(s); fr = np.fft.fftfreq(N)
        res = []
        for lo, hi in bands:
            mask = (np.abs(fr) >= lo) & (np.abs(fr) < hi)
            Sb = np.where(mask, S, 0)
            h = np.zeros(N); h[0] = 1; h[1:(N // 2)] = 2; h[N // 2] = 1   # analytic signal multiplier
            z = np.fft.ifft(Sb * h)
            env = np.abs(z)[256:-256]            # drop edges
            E = np.abs(np.fft.rfft(env - env.mean())) ** 2
            E = E[1:]
            res.append((float(E.max() / E.mean()), float(np.sort(E)[-5:].sum() / E.sum())))
        return np.array(res)
    obs_env = envelope_stats(c20)
    null_env = np.array(pmap(envelope_stats, NULLS_18))
    EV = {"bands_cycles_per_step": bands, "per_band": {}}
    for b in range(8):
        EV["per_band"][b] = {"env_spectrum_max_over_mean": mc(obs_env[b, 0], null_env[:, b, 0], "upper"),
                             "top5_modulation_energy_fraction": mc(obs_env[b, 1], null_env[:, b, 1], "upper")}
    # standardized max over bands (max over bands of the null-standardized statistic)
    def std_max(o, nl):
        mu = nl.mean(0); sd = nl.std(0, ddof=1) + 1e-300
        return float(np.max((o - mu) / sd)), [float(np.max((v - mu) / sd)) for v in nl]
    om, nm = std_max(obs_env[:, 0], null_env[:, :, 0])
    EV["max_over_bands_std_env_peak"] = record("A", "A2_envelope_modulation_maxband_peak", mc(om, nm, "upper"))
    om, nm = std_max(obs_env[:, 1], null_env[:, :, 1])
    EV["max_over_bands_std_top5_energy"] = record("A", "A2_envelope_modulation_maxband_top5", mc(om, nm, "upper"))
    A["A2_envelope_modulation"] = EV
    log("A2 envelope done")

    # ---- A2c Morlet scalogram N=2^15
    Nw = 1 << 15
    periods = np.geomspace(4, 2048, 40); scales_f = 1.0 / periods
    w0 = 6.0
    tt = np.arange(Nw) - Nw // 2
    kernels = []
    for f in scales_f:
        sc = w0 / (2 * np.pi * f)          # scale in samples
        psi = np.exp(1j * w0 * tt / sc) * np.exp(-0.5 * (tt / sc) ** 2) * (np.pi ** -0.25) / np.sqrt(sc)
        kernels.append(np.fft.fft(np.fft.ifftshift(psi)))
    kernels = np.array(kernels)
    def scalogram_stats(c):
        s = 2.0 * c[:Nw].astype(float) - 1.0
        S = np.fft.fft(s)
        W = np.array([np.fft.ifft(S * np.conj(k)) for k in kernels])
        Pw = np.abs(W) ** 2
        # normalize per scale by its mean (removes trivial scale-energy differences) then global normalize
        Pn = Pw / Pw.mean(axis=1, keepdims=True)
        p = Pn / Pn.sum()
        shan = float(-(p * np.log(p + 1e-300)).sum())
        renyi2 = float(-np.log((p ** 2).sum()))
        maxpack = float(Pn.max())
        # packet energy: max over scale of the smoothed (window = one period) power
        return maxpack, shan, renyi2
    o = scalogram_stats(c20)
    nl = np.array(pmap(scalogram_stats, [x[:Nw] for x in NULLS_18]))
    A["A2_morlet_scalogram_N2^15"] = {
        "periods": [float(periods[0]), float(periods[-1]), 40],
        "max_normalized_packet_power": record("A", "A2_scalogram_max_packet_power", mc(o[0], nl[:, 0], "upper")),
        "shannon_entropy": record("A", "A2_scalogram_shannon_entropy", mc(o[1], nl[:, 1], "lower")),
        "renyi2_entropy": record("A", "A2_scalogram_renyi2_entropy", mc(o[2], nl[:, 2], "lower"))}
    log("A2 scalogram done")
    return A

def part_a3(A):
    T = 4096
    G, C0 = gen_spacetime(T)
    # L(t,x) = x(t,x) XOR x(t-1,x+1);  R(t,x) = x(t,x) XOR x(t-1,x-1)
    Lm = np.zeros_like(G); Rm = np.zeros_like(G)
    Lm[1:, :-1] = G[1:, :-1] ^ G[:-1, 1:]
    Rm[1:, 1:] = G[1:, 1:] ^ G[:-1, :-1]
    W = 64
    t = np.arange(1, T)
    left_in = Lm[1:, C0 + 1:C0 + 1 + W].mean(1)     # left-moving activity on x in [1, W] (right side, moving toward 0)
    right_in = Rm[1:, C0 - W:C0].mean(1)            # right-moving activity on x in [-W, -1]
    centre = G[1:, C0].astype(float)
    flip = (G[1:, C0] ^ G[:-1, C0]).astype(float)
    Lc = Lm[1:, C0].astype(float); Rc = Rm[1:, C0].astype(float)
    coll_c = Lc * Rc                                # both directional indicators active at the centre
    def ncc(a, b, lag):
        # corr(a(t), b(t+lag))
        if lag >= 0: x, y = a[:len(a) - lag], b[lag:]
        else: x, y = a[-lag:], b[:len(b) + lag]
        if x.std() == 0 or y.std() == 0: return 0.0
        return float(np.corrcoef(x, y)[0, 1])
    lags = list(range(-32, 33))
    xc = np.array([ncc(left_in, right_in, k) for k in lags])
    # time-shifted surrogate controls: circularly shift right_in by offsets >= 200
    offs = rng.choice(np.arange(200, len(t) - 200), size=200, replace=False)
    surr_max = []; surr_xc = []
    for o in offs:
        rs = np.roll(right_in, int(o))
        xs = np.array([ncc(left_in, rs, k) for k in lags]); surr_xc.append(xs); surr_max.append(np.max(np.abs(xs)))
    surr_xc = np.array(surr_xc)
    out = {"strip_halfwidth": W, "lags": [lags[0], lags[-1]],
           "xcorr_leftIn_vs_rightIn": {"max_abs": record("A", "A3_front_xcorr_max_abs", mc(np.max(np.abs(xc)), surr_max, "upper")),
                                       "lag_of_max_abs": int(lags[int(np.argmax(np.abs(xc)))]),
                                       "lag0": float(xc[lags.index(0)]),
                                       "surr_lag0_mean_sd": [float(surr_xc[:, lags.index(0)].mean()), float(surr_xc[:, lags.index(0)].std(ddof=1))]}}
    # do incoming fronts / collisions predict the centre?
    coll_in = left_in * right_in
    preds = {"left_in": left_in, "right_in": right_in, "product_in": coll_in,
             "L_at_centre": Lc, "R_at_centre": Rc, "collision_at_centre_L*R": coll_c}
    pr = {}
    for name, p in preds.items():
        for tgt_name, tgt in (("c(t)", centre), ("flip(t)", flip)):
            r_obs = ncc(p, tgt, 0)
            rs = []
            for o in offs:
                rs.append(ncc(np.roll(p, int(o)), tgt, 0))
            pr[f"{name}->{tgt_name}"] = mc(r_obs, rs, "two")
    # record the strongest |z| among the 12 prediction correlations as one family test, keep all details
    out["prediction_correlations_lag0"] = pr
    best = max(pr.items(), key=lambda kv: abs(kv[1]["z"]))
    record("A", "A3_front_prediction_max_abs_z_over_12", {"obs": abs(best[1]["z"]),
           "p": min(1.0, 12 * min(v["p"] for v in pr.values())), "tail": "Bonferroni over 12 surrogate tests",
           "note": f"largest |z|: {best[0]}"})
    # scale dependence: collision rates by octave
    oct_rows = []
    for k in range(6, 12):
        sel = (t >= 2 ** k) & (t < 2 ** (k + 1))
        oct_rows.append({"octave_start": 2 ** k, "left_in": float(left_in[sel].mean()), "right_in": float(right_in[sel].mean()),
                         "collision_at_centre": float(coll_c[sel].mean()), "L_centre": float(Lc[sel].mean()),
                         "R_centre": float(Rc[sel].mean()), "centre_flip_rate": float(flip[sel].mean())})
    out["octave_rates"] = oct_rows
    lx = np.log2(t.astype(float))
    def slope(y):
        return float(np.polyfit(lx[t >= 64], y[t >= 64], 1)[0])
    sl = {}
    for name, y in (("collision_at_centre", coll_c), ("product_in", coll_in), ("left_in", left_in), ("right_in", right_in)):
        so = slope(y); ss = [slope(np.roll(y, int(o))) for o in offs]
        sl[name] = mc(so, ss, "two")
    out["slope_vs_log2t_t>=64"] = sl
    record("A", "A3_collision_rate_slope_vs_log2t", sl["collision_at_centre"])
    A["A3_colliding_fronts_T4096"] = out
    log("A3 done")

# ============================================================================= PART B
def _cent_k(k):
    def f(cn):
        cent, split = _CENT
        return cent(cn, k, split)
    return f

def part_b(c20):
    B = {}
    cps = [256, 512, 1024, 2048, 4096]
    prof, jumps = bm_profile(c20, 4096, cps)
    nulls = [bm_profile(rng.integers(0, 2, 4096).astype(np.uint8), 4096, cps) for _ in range(100)]
    bm = {"profile": {}}
    for n in cps:
        bm["profile"][n] = record("B", f"B1_BM_L({n})-n/2", mc(prof[n] - n / 2, [p[n] - n / 2 for p, j in nulls], "two"))
        bm["profile"][n]["L"] = prof[n]
    def jstats(j):
        j = np.asarray(j); gaps = np.diff(j)
        return len(j), float(gaps.mean()) if len(gaps) else 0.0, float(gaps.max()) if len(gaps) else 0.0, float((gaps ** 2).mean()) if len(gaps) else 0.0
    oj = jstats(jumps); nj = np.array([jstats(j) for p, j in nulls])
    bm["n_jumps"] = mc(oj[0], nj[:, 0], "two")
    bm["mean_gap_between_jumps"] = mc(oj[1], nj[:, 1], "two")
    bm["max_gap_between_jumps"] = record("B", "B1_BM_max_jump_gap", mc(oj[2], nj[:, 2], "upper"))
    bm["mean_squared_gap"] = mc(oj[3], nj[:, 3], "two")
    B["B1_linear_complexity"] = bm
    log("B1 done")

    # ---- RQA
    W = 4096
    def rqa(c, m):
        x = c[:W + m - 1].astype(np.int64)
        words = np.zeros(W, np.int64)
        for j in range(m): words |= x[j:j + W] << j
        R = words[:, None] == words[None, :]
        np.fill_diagonal(R, False)
        nrec = int(R.sum())
        rr = nrec / (W * (W - 1))
        # diagonal lines: recurrence point has a diagonal neighbour R[i+-1, j+-1]
        Fd = np.zeros_like(R); Fd[:-1, :-1] = R[1:, 1:]
        Bd = np.zeros_like(R); Bd[1:, 1:] = R[:-1, :-1]
        diag_pts = int((R & (Fd | Bd)).sum())
        # vertical lines: vertical neighbour R[i+-1, j]
        Fv = np.zeros_like(R); Fv[:-1, :] = R[1:, :]
        Bv = np.zeros_like(R); Bv[1:, :] = R[:-1, :]
        vert_pts = int((R & (Fv | Bv)).sum())
        # longest diagonal line: positions starting a run of length k
        Bk = R.copy(); k = 1; lmax = 0
        while Bk.any():
            lmax = k
            nb = np.zeros_like(Bk); nb[:-1, :-1] = Bk[1:, 1:]
            Bk = Bk & nb; k += 1
        return rr, diag_pts / nrec if nrec else 0.0, vert_pts / nrec if nrec else 0.0, lmax
    def rqa_all(c):
        return [rqa(c, m) for m in (8, 10, 12)]
    RQ = {}
    obs_rq = rqa_all(c20)
    null_rq = np.array(pmap(rqa_all, NULLS_RQ))
    for im, m in enumerate((8, 10, 12)):
        o = obs_rq[im]
        nl = null_rq[:, im, :]
        RQ[f"m{m}"] = {"RR": record("B", f"B2_RQA_m{m}_RR", mc(o[0], nl[:, 0], "two")),
                       "DET": record("B", f"B2_RQA_m{m}_DET", mc(o[1], nl[:, 1], "upper")),
                       "LAM": record("B", f"B2_RQA_m{m}_LAM", mc(o[2], nl[:, 2], "upper")),
                       "Lmax": record("B", f"B2_RQA_m{m}_Lmax", mc(o[3], nl[:, 3], "upper"))}
    B["B2_RQA_window4096"] = RQ
    log("B2 done")

    # ---- conditional entropy and out-of-sample majority prediction
    def ctx_codes(c, k):
        n = len(c) - k
        code = np.zeros(n, np.int64)
        ci = c.astype(np.int64)
        for j in range(1, k + 1):
            code |= ci[k - j:k - j + n] << (j - 1)
        return code, ci[k:]
    def cent(c, k, split):
        code, nxt = ctx_codes(c, k)
        idx = code * 2 + nxt
        full = np.bincount(idx, minlength=2 ** (k + 1)).reshape(-1, 2)
        def H(counts):
            pp = counts / counts.sum(); pp = pp[pp > 0]; return float(-(pp * np.log2(pp)).sum())
        Hc = H(full.sum(1)); Hcn = H(full.ravel())
        tr = np.bincount(idx[:split - k], minlength=2 ** (k + 1)).reshape(-1, 2)
        maj = (tr[:, 1] > tr[:, 0]).astype(np.int64)
        tie = tr[:, 1] == tr[:, 0]
        pred = maj[code[split - k:]]
        actual = nxt[split - k:]
        unseen_or_tie = tie[code[split - k:]]
        corr = (pred == actual).astype(float)
        corr[unseen_or_tie] = 0.5
        return Hcn - Hc, float(corr.mean())
    split = 1 << 19
    CE = {}
    null_c = [rng.integers(0, 2, len(c20)).astype(np.uint8) for _ in range(100)]
    global _CENT
    _CENT = (cent, split)
    for k in range(1, 15):
        h, acc = cent(c20, k, split)
        nl = np.array([cent(cn, k, split) for cn in null_c])
        CE[k] = {"H_next_given_ctx_bits": record("B", f"B3_cond_entropy_k{k}", mc(h, nl[:, 0], "lower")),
                 "oos_majority_accuracy": record("B", f"B3_oos_majority_acc_k{k}", mc(acc, nl[:, 1], "upper")),
                 "plugin_bias_note_null_mean_entropy": float(nl[:, 0].mean())}
    B["B3_conditional_entropy_and_prediction"] = {"train": "[0,2^19)", "test": "[2^19,2^20)", "by_k": CE}
    log("B3 done")

    # ---- higher-order Boolean interaction predictor
    N = 1 << 18; ntr = 1 << 17
    pairs = list(itertools.combinations(range(1, 13), 2))
    triples = list(itertools.combinations(range(1, 9), 3))
    def features(c):
        cc = c[:N]
        t = np.arange(24, N)
        lag = {l: cc[t - l] for l in range(1, 25)}
        cols = [lag[l] for l in range(1, 25)]
        cols += [lag[a] ^ lag[b] for a, b in pairs]
        cols += [lag[a] ^ lag[b] ^ lag[d] for a, b, d in triples]
        X = np.column_stack(cols).astype(np.float64) * 2 - 1
        y = cc[t].astype(np.float64) * 2 - 1
        trm = t < ntr
        return X[trm], y[trm], X[~trm], y[~trm]
    def fit_eval(c, lam=1.0):
        Xtr, ytr, Xte, yte = features(c)
        Xtr1 = np.column_stack([np.ones(len(Xtr)), Xtr]); Xte1 = np.column_stack([np.ones(len(Xte)), Xte])
        # ridge (closed form)
        Areg = Xtr1.T @ Xtr1 + lam * np.eye(Xtr1.shape[1]); Areg[0, 0] -= lam
        beta = np.linalg.solve(Areg, Xtr1.T @ ytr)
        # logistic (Newton), L2 on non-intercept
        w = np.zeros(Xtr1.shape[1]); y01 = (ytr + 1) / 2
        R = lam * np.eye(Xtr1.shape[1]); R[0, 0] = 0
        for _ in range(25):
            p = 1 / (1 + np.exp(-Xtr1 @ w))
            g = Xtr1.T @ (p - y01) + R @ w
            Hs = Xtr1.T @ (Xtr1 * (p * (1 - p))[:, None]) + R
            step = np.linalg.solve(Hs, g); w -= step
            if np.max(np.abs(step)) < 1e-9: break
        out = {}
        sr = Xte1 @ beta
        out["ridge_acc"] = float(np.mean(np.sign(sr) == yte))
        pl = 1 / (1 + np.exp(-Xte1 @ w)); yte01 = (yte + 1) / 2
        pl = np.clip(pl, 1e-12, 1 - 1e-12)
        out["logit_acc"] = float(np.mean((pl > 0.5) == (yte01 == 1)))
        out["logit_logloss_bits"] = float(-np.mean(yte01 * np.log2(pl) + (1 - yte01) * np.log2(1 - pl)))
        # in-sample accuracy for reference
        out["ridge_train_acc"] = float(np.mean(np.sign(Xtr1 @ beta) == ytr))
        return out
    o = fit_eval(c20)
    nl = pmap(fit_eval, null_c)
    B["B4_boolean_interaction_predictor"] = {
        "n_features": 24 + len(pairs) + len(triples), "train": "[0,2^17)", "test": "[2^17,2^18)", "lambda": 1.0,
        "ridge_test_acc": record("B", "B4_ridge_test_acc", mc(o["ridge_acc"], [v["ridge_acc"] for v in nl], "upper")),
        "logistic_test_acc": record("B", "B4_logistic_test_acc", mc(o["logit_acc"], [v["logit_acc"] for v in nl], "upper")),
        "logistic_test_logloss_bits": record("B", "B4_logistic_test_logloss", mc(o["logit_logloss_bits"], [v["logit_logloss_bits"] for v in nl], "lower")),
        "ridge_train_acc_in_sample": o["ridge_train_acc"]}
    log("B4 done")
    return B

# ============================================================================= PART C
def right_half_evolve(init_bits, driver, L, extra=0):
    """init_bits: array (n, L+extra) of x(0, 2..L+1+extra). returns grid G[n, t, j] j index = j (0..)."""
    n = len(init_bits)
    W = L + 4 + extra
    T = L + 1 + extra
    G = np.zeros((n, T + 1, W), np.uint8)
    G[:, 0, 2:2 + init_bits.shape[1]] = init_bits
    for t in range(T):
        if t < len(driver): G[:, t, 1] = driver[t]
        left = np.zeros_like(G[:, t]); left[:, 1:] = G[:, t, :-1]
        right = np.zeros_like(G[:, t]); right[:, :-1] = G[:, t, 1:]
        G[:, t + 1] = left ^ (G[:, t] | right)
    return G

def part_c():
    Cc = {}
    A = "111010011" * 4; C0 = "000010001" * 4
    # brute-force sanity check of cone solver for L=12: number of assignments = 2^12
    assert cone_count(12, A[:12], "." * 12) == 2 ** 12
    res = {}
    res["count_all36_constraints"] = cone_count(36, A, C0)
    res["count_first35_constraints_L35"] = cone_count(35, A, C0[:35])
    res["count_L36_r35_free"] = cone_count(36, A, C0[:35] + ".")
    drop = [27, 29, 30, 31, 32, 33, 34]
    red = "".join("." if t in drop else C0[t] for t in range(36))
    res["count_drop_{27,29..34}"] = cone_count(36, A, red)
    red2 = "".join("." if t in drop + [28] else C0[t] for t in range(36))
    res["count_drop_{27,28,29..34}"] = cone_count(36, A, red2)
    singles = {}
    z3mod = None
    try:
        import z3 as z3mod
    except ImportError:
        z3mod = None
    if z3mod is None:
        for t in range(36):
            s = "".join("." if u == t else C0[u] for u in range(36))
            singles[t] = cone_count(36, A, s)
        res["single_drop_method"] = "DFS solution counts"
    else:
        # SAT/UNSAT only (counts not needed): incremental z3 with assumption literals
        Lz = 36; Ai = [int(ch) for ch in A]; Ci = [int(ch) for ch in C0]
        Xz = [[z3mod.Bool(f"y_{t}_{j}") for j in range(Lz + 3)] for t in range(Lz + 1)]
        sz = z3mod.Solver()
        for t in range(Lz - 1):
            for j in range(2, Lz + 2):
                left = z3mod.BoolVal(Ai[t] == 1) if j == 2 else Xz[t][j - 1]
                sz.add(Xz[t + 1][j] == z3mod.Xor(left, z3mod.Or(Xz[t][j], Xz[t][j + 1])))
        pz = []
        for t in range(Lz):
            p = z3mod.Bool(f"c_{t}"); pz.append(p)
            sz.add(z3mod.Implies(p, Xz[t][2] == z3mod.BoolVal(Ci[t] == 1)))
        for t in range(36):
            singles[t] = "SAT" if sz.check(*[pz[u] for u in range(36) if u != t]) == z3mod.sat else "UNSAT"
        res["single_drop_method"] = "z3 SAT/UNSAT (incremental, assumption literals)"
    res["single_drop_counts"] = singles
    res["constraints_whose_single_removal_restores_SAT"] = [t for t in range(36) if singles[t] not in (0, "UNSAT")]
    Cc["C1_reproduction"] = res
    log("C1 reproduction done")

    # forced cells among all solutions of the 35-bit prefix
    dp = os.path.join(BIN, "sols35.txt")
    cone_count(35, A, C0[:35], dump_path=dp)
    bts = np.fromfile(dp, dtype=np.uint8)
    S = (bts[bts != 10].reshape(-1, 35) - 48).astype(np.uint8)
    os.remove(dp)
    Lf = 35; Wf = Lf + 4
    Ai = np.array([int(ch) for ch in A], np.uint8)
    allone = np.ones((Lf + 2, Wf), bool); allzero = np.ones((Lf + 2, Wf), bool)
    r35set = set()
    for s0 in range(0, len(S), 100000):
        Sc = S[s0:s0 + 100000]; m = len(Sc)
        G = np.zeros((m, Lf + 2, Wf), np.uint8)
        G[:, 0, 2:2 + Lf] = Sc
        for t in range(Lf + 1): G[:, t, 1] = Ai[t]
        for t in range(Lf + 1):
            left = np.zeros_like(G[:, t]); left[:, 1:] = G[:, t, :-1]
            right = np.zeros_like(G[:, t]); right[:, :-1] = G[:, t, 1:]
            G[:, t + 1, 2:] = (left ^ (G[:, t] | right))[:, 2:]
        allone &= G.all(0).astype(bool); allzero &= ~G.any(0).astype(bool)
        r35set |= set(np.unique(G[:, 35, 2]).tolist())
    forced = -np.ones((36, 39), int)
    for t in range(36):
        for j in range(2, 37):
            if allone[t, j]: forced[t, j] = 1
            elif allzero[t, j]: forced[t, j] = 0
    fmap = []
    for t in range(36):
        fmap.append(A[t] + "".join("." if forced[t, j] < 0 else str(forced[t, j]) for j in range(2, 37)))
    r35_vals = sorted(r35set)
    Cc["C1_forced_cells_given_first35"] = {"n_solutions": int(len(S)), "r35_values_over_solutions": r35_vals,
                                           "n_forced_cells": int((forced >= 0).sum()),
                                           "map_rows_t0..35_cols_j1..36": fmap}

    # MUS: try z3
    mus = {"method": None}
    try:
        import z3
        L = 36
        Ai = [int(ch) for ch in A]; Ci = [int(ch) for ch in C0]
        X = [[z3.Bool(f"x_{t}_{j}") for j in range(L + 3)] for t in range(L + 1)]
        base = []
        for t in range(L - 1):
            for j in range(2, L + 2):
                left = z3.BoolVal(Ai[t] == 1) if j == 2 else X[t][j - 1]
                base.append(X[t + 1][j] == z3.Xor(left, z3.Or(X[t][j], X[t][j + 1])))
        # cross-check z3 encoding vs DFS on the headline cases
        def z3_unsat(active, vals=None):
            s = z3.Solver(); s.add(base)
            for t in active: s.add(X[t][2] == z3.BoolVal(Ci[t] == 1))
            return s.check() == z3.unsat
        mus["z3_version"] = z3.get_version_string()
        mus["z3_full36_unsat"] = z3_unsat(range(36))
        # deletion-based MUS from the ascending and descending orderings; further MUSes come from the
        # exhaustive enumeration below, which is complete for sizes <= 6 given the backbone
        muses = {}
        for o in (list(range(36)), list(range(35, -1, -1))):
            act = set(range(36))
            for t in o:
                if t in act and z3_unsat(act - {t}): act.discard(t)
            muses[tuple(sorted(act))] = muses.get(tuple(sorted(act)), 0) + 1
        mus["method"] = "z3; deletion-based MUS (ascending + descending order) plus exhaustive enumeration of backbone supersets of size <= 6"
        mus["MUSes_found_by_deletion"] = [{"constraints": list(k), "size": len(k),
                                          "minimal_verified": all(not z3_unsat(set(k) - {t}) for t in k),
                                          "unsat_verified": z3_unsat(set(k))}
                                         for k in sorted(muses, key=lambda k: (len(k), k))]
        mus["in_every_MUS_backbone_by_single_drop"] = [t for t in range(36) if not z3_unsat(set(range(36)) - {t})]
        # exhaustive check of minimum cardinality: every MUS contains the backbone; enumerate supersets of sizes 4..6
        bb = set(mus["in_every_MUS_backbone_by_single_drop"])
        rest = [t for t in range(36) if t not in bb]
        small = {}
        for k in range(0, 3):
            uns = [sorted(bb | set(cmb)) for cmb in itertools.combinations(rest, k) if z3_unsat(bb | set(cmb))]
            small[len(bb) + k] = uns
        mus["exhaustive_unsat_subsets_containing_backbone_by_size"] = {str(k): v for k, v in small.items()}
    except ImportError:
        mus["method"] = "z3 not available; MUS enumeration skipped"
    Cc["C1_MUS"] = mus
    log("C1 MUS done")

    # ---- mechanism: constraint propagation (unit-propagation style closure) from constraint subsets
    def closure(active_constraints, target_extra=0, vals=None):
        """Forward/backward local deduction on cells u(t,k)=x(t,2+k). Returns dict (t,j)->value and conflict flag."""
        L = 36; T = 36
        val = {}
        drv = [int(ch) for ch in A]
        for t in active_constraints: val[(t, 2)] = int(C0[t])
        changed = True; conflict = False
        def get(t, j):
            if j == 1: return drv[t] if t < len(drv) else None
            return val.get((t, j))
        while changed and not conflict:
            changed = False
            for t in range(T - 1):
                for j in range(2, L + 2):
                    o = val.get((t + 1, j)); l = get(t, j - 1); m = val.get((t, j)); r = val.get((t, j + 1))
                    if o is not None and l is not None:
                        q = o ^ l
                        if q == 0:
                            for (tt, jj, vv) in ((t, j, m), (t, j + 1, r)):
                                if vv == 1: conflict = True
                                elif vv is None: val[(tt, jj)] = 0; changed = True
                        else:
                            if m == 0 and r == 0: conflict = True
                            elif m == 0 and r is None: val[(t, j + 1)] = 1; changed = True
                            elif r == 0 and m is None: val[(t, j)] = 1; changed = True
                    o = val.get((t + 1, j)); l = get(t, j - 1); m = val.get((t, j)); r = val.get((t, j + 1))
                    if l is not None and m is not None and r is not None:
                        oo = l ^ (m | r)
                        if o is not None:
                            if o != oo: conflict = True
                        else: val[(t + 1, j)] = oo; changed = True
                    o = val.get((t + 1, j)); m = val.get((t, j)); r = val.get((t, j + 1)); l = get(t, j - 1)
                    if o is not None and l is None:
                        if m == 1 or r == 1:
                            if j - 1 >= 2: val[(t, j - 1)] = o ^ 1; changed = True
                            elif (o ^ 1) != drv[t]: conflict = True
                        elif m == 0 and r == 0:
                            if j - 1 >= 2: val[(t, j)] = val.get((t, j)); val[(t, j - 1)] = o; changed = True
                            elif o != drv[t]: conflict = True
        return val, conflict
    mech = {}
    for name, cons in {"full36": list(range(36)), "MUS_8_10_19_26_28_35": [8, 10, 19, 26, 28, 35],
                       "MUS_8_10_19_25_28_35": [8, 10, 19, 25, 28, 35],
                       "backbone_10_19_28_35": [10, 19, 28, 35]}.items():
        val, conf = closure(cons)
        mech[name] = {"propagation_conflict": conf, "r35_deduced": val.get((35, 2)), "n_cells_deduced": len(val)}
    Cc["C1_local_propagation_closure"] = mech

    # ---- C2 single-seed relevance
    T = 16384
    Gs, c0 = gen_spacetime(T)
    a = Gs[:, c0 + 1]; r = Gs[:, c0 + 2]
    motif_stats = {}
    for motif in ("111010011", "1110"):
        mb = np.array([int(ch) for ch in motif]); Lm = len(mb)
        for reps in (1, 2, 3, 4):
            pat = np.tile(mb, reps); Lp = len(pat)
            if Lp > T: continue
            hits = [t for t in range(T - Lp + 1) if np.array_equal(a[t:t + Lp], pat)]
            # expected hits for fair coins: (T-Lp+1)/2^Lp
            exp = (T - Lp + 1) / 2 ** Lp
            entry = {"occurrences_in_a(t), t<%d" % T: len(hits), "coin_expectation": exp,
                     "first_occurrences": hits[:10]}
            if motif == "111010011" and reps <= 4:
                # boundary words observed on repeats of C0 / C1 blocks at those occurrences
                cnt = {"C0blocks": 0, "C1blocks": 0, "other": 0}
                c0b = np.array([int(ch) for ch in "000010001"]); c1b = np.array([int(ch) for ch in "010010001"])
                blocktypes = []
                for t in hits:
                    bts = []
                    for b in range(reps):
                        seg = r[t + 9 * b:t + 9 * b + 9]
                        bts.append("C0" if np.array_equal(seg, c0b) else ("C1" if np.array_equal(seg, c1b) else "other"))
                    blocktypes.append(bts)
                entry["hidden_boundary_block_types_at_occurrences"] = blocktypes[:20]
                entry["occurrences_with_all_blocks_C0"] = int(sum(all(b == "C0" for b in bt) for bt in blocktypes))
                entry["occurrences_with_all_blocks_in_{C0,C1}"] = int(sum(all(b in ("C0", "C1") for b in bt) for bt in blocktypes))
            motif_stats[f"{motif}^{reps}"] = entry
    # overall frequency of r(t) given a(t) in single seed
    Cc["C2_single_seed_driver_motifs"] = motif_stats
    Cc["C2_single_seed_boundary_balance"] = {"P(a=1)": float(a.mean()), "P(r=1)": float(r.mean()),
                                             "P(r=0 | a=0)": float((r[a == 0] == 0).mean())}
    log("C2 motifs done")

    # ---- C2b driver 1110 with r(t)=0 whenever a(t)=0: compatible trace counts (diagonal DP, capped at depth 24)
    counts = {}
    for L in range(4, 25, 4):
        drv = ("1110" * (L // 4 + 1))[:L]
        req = "".join("0" if drv[t] == "0" else "." for t in range(L))
        o = subprocess.run([os.path.join(BIN, "tracedp"), str(L), drv, req], check=True, capture_output=True, text=True).stdout.split()
        counts[L] = int(o[0])
    Cc["C2_driver1110_compatible_trace_counts_(r=0_when_a=0)"] = counts
    Cc["C2_driver1110_archive_counts_for_comparison"] = {4: 4, 8: 6, 12: 13, 16: 20, 20: 33, 24: 44}
    Cc["C2_driver1110_matches_archive_through_24"] = all(counts[L] == v for L, v in {4: 4, 8: 6, 12: 13, 16: 20, 20: 33, 24: 44}.items())
    log("C2 1110 done")
    return Cc

# ============================================================================= main
def main():
    global POOL, NULLS_18, NULLS_RQ
    build_helpers()
    NULLS_18 = [rng.integers(0, 2, 1 << 18).astype(np.uint8) for _ in range(100)]
    NULLS_RQ = [rng.integers(0, 2, 4096 + 12).astype(np.uint8) for _ in range(100)]
    try:
        from multiprocessing.pool import ThreadPool
        POOL = ThreadPool(NPROC)
    except Exception:
        POOL = None
    c20 = gen_centre(1 << 20)
    assert c20[:20].tolist() == [1, 1, 0, 1, 1, 1, 0, 0, 1, 1, 0, 0, 0, 1, 0, 1, 1, 0, 0, 1]
    log("generated centre column N=2^20")
    RES["partA"] = part_a(c20)
    part_a3(RES["partA"])
    RES["partB"] = part_b(c20)
    RES["partC"] = part_c()
    # multiple testing over recorded Stage-2 tests
    ps = [t["p"] for t in TESTS]
    adj = bh(ps); n = len(ps)
    for t, q in zip(TESTS, adj):
        t["bh_q"] = float(q); t["bonferroni_p"] = float(min(1.0, t["p"] * n))
    RES["tests"] = TESTS
    RES["multiple_testing"] = {"n_tests": n, "n_raw_p_below_0.05": int(sum(p < 0.05 for p in ps)),
                               "expected_below_0.05_by_chance": 0.05 * n,
                               "min_raw_p": float(min(ps)), "min_bh_q": float(adj.min()),
                               "min_bonferroni_p": float(min(1.0, min(ps) * n))}
    RES["meta"]["runtime_s"] = time.time() - T0
    with open(os.path.join(HERE, "stage2_results.json"), "w") as f:
        json.dump(RES, f, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    for t in sorted(TESTS, key=lambda t: t["p"]):
        print(f"{t['part']} {t['test']:<52s} obs={t['obs']:.5g} p={t['p']:.4g} bh={t['bh_q']:.3g}")
    print(json.dumps(RES["multiple_testing"]))
    log("done")

if __name__ == "__main__":
    main()
