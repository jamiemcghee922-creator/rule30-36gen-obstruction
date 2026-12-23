"""Run the C counters (primary src/ and independent audit/) and save their outputs.
Called by verify.sh as: python3 c_checks.py ROOT WORK   (binaries are in WORK)."""
import subprocess, sys, os, json

root, work = sys.argv[1], sys.argv[2]
A = "111010011" * 4
C0 = "000010001" * 4
cone = os.path.join(work, "conesolver")
indep = os.path.join(work, "partc_indep")
tracedp = os.path.join(work, "tracedp")
gen = os.path.join(work, "genrule30")
out = {}

def run(cmd):
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout

def cone_count(L, d, c):
    return int(run([cone, str(L), d, c]).strip())

def drop(indices):
    return "".join("." if t in indices else C0[t] for t in range(36))

out["primary_sanity_L12_unconstrained"] = cone_count(12, A[:12], "." * 12)
out["primary_L36_full"] = cone_count(36, A, C0)
out["primary_L35_first35"] = cone_count(35, A[:35], C0[:35])
out["primary_L36_r35_free"] = cone_count(36, A, C0[:35] + ".")
out["primary_drop_27_29to34"] = cone_count(36, A, drop([27, 29, 30, 31, 32, 33, 34]))
out["primary_drop_27to34"] = cone_count(36, A, drop(list(range(27, 35))))
sd = {t: cone_count(36, A, drop([t])) for t in range(36)}
out["primary_single_drop_counts"] = sd
out["primary_backbone"] = [t for t in range(36) if sd[t] > 0]

def indep_run(L, d, c, mode=None):
    txt = run([indep, str(L), d, c] + ([mode] if mode else []))
    lines = txt.splitlines()
    sols = int(lines[0].split()[1])
    h = lines[1].split()
    hist = [int(h[2]), int(h[4])]
    forced = int(lines[-1].split()[-1]) if mode == "map" else None
    return sols, hist, forced, txt

s, h, _, _ = indep_run(36, A, C0)
out["indep_L36_full"] = s
s, h, f, txt = indep_run(35, A[:35], C0[:35], "map")
out["indep_L35_first35"] = s
out["indep_L35_r35_hist"] = h
out["indep_L35_forced_cells"] = f
open(os.path.join(work, "forced35_out.txt"), "w").write(txt)
s, h, f, txt = indep_run(36, A, C0[:35] + ".", "map")
out["indep_L36_r35_free"] = s
out["indep_L36free_r35_hist"] = h
open(os.path.join(work, "forced36free_out.txt"), "w").write(txt)

# driver 1110 cross-check (Section 3.4): distinct compatible traces with r(t)=0 whenever a(t)=0
tr = {}
for L in range(4, 25, 4):
    drv = ("1110" * (L // 4 + 1))[:L]
    req = "".join("0" if drv[t] == "0" else "." for t in range(L))
    tr[L] = int(run([tracedp, str(L), drv, req]).split()[0])
out["tracedp_1110"] = tr

# single-seed motif counts (Section 3.4), t < 16384, pure Python
T = 16384
W = 2 * T + 8
mask = (1 << W) - 1
off = T + 3
row = 1 << off
col1, col2 = [], []
for t in range(T):
    col1.append((row >> (off + 1)) & 1)
    col2.append((row >> (off + 2)) & 1)
    left = (row << 1) & mask
    right = row >> 1
    row = left ^ (row | right)
col1 = "".join(map(str, col1))
col2 = "".join(map(str, col2))
motif = "111010011"
occ = [t for t in range(T - 9 + 1) if col1.startswith(motif, t)]
def blocks(t, reps):
    res = []
    for b in range(reps):
        seg = col2[t + 9 * b: t + 9 * b + 9]
        res.append("C0" if seg == "000010001" else ("C1" if seg == "010010001" else "other"))
    return res
single = [blocks(t, 1)[0] for t in occ]
out["single_seed"] = {
    "A_occurrences": len(occ),
    "A_with_C0": single.count("C0"),
    "A_with_C1": single.count("C1"),
    "A2_occurrences": sum(1 for t in range(T - 18 + 1) if col1.startswith(motif * 2, t)),
    "A3_occurrences": sum(1 for t in range(T - 27 + 1) if col1.startswith(motif * 3, t)),
    "A4_occurrences": sum(1 for t in range(T - 36 + 1) if col1.startswith(motif * 4, t)),
}
json.dump(out, open(os.path.join(work, "c_checks.json"), "w"), indent=1)
print("C counters finished")
