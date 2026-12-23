"""Compare all reproduced outputs with the paper's reported values and results/ reference files.
Called by verify.sh as: python3 check_results.py ROOT WORK Z1 Z2 QUICK"""
import sys, os, re, json

root, work, z1, z2, quick = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
checks = []

def check(name, got, expected):
    ok = got == expected
    checks.append(ok)
    print(("  PASS  " if ok else "  FAIL  ") + name + ": got " + repr(got) + ("" if ok else ", expected " + repr(expected)))

def read(p):
    try:
        return open(p, encoding="utf-8").read()
    except OSError:
        return ""

C = json.load(open(os.path.join(work, "c_checks.json")))
print("== Primary solver (src/conesolver.c, src/tracedp.c, src/genrule30.c) ==")
check("sanity: unconstrained L=12 count = 2^12", C["primary_sanity_L12_unconstrained"], 4096)
check("L=36, all 36 constraints: solutions", C["primary_L36_full"], 0)
check("L=35, first 35 constraints: solutions", C["primary_L35_first35"], 1169408)
check("L=36, first 35 constraints, r(35) free: solutions", C["primary_L36_r35_free"], 2338816)
check("drop {27, 29..34}: solutions", C["primary_drop_27_29to34"], 0)
check("drop {27..34}: solutions", C["primary_drop_27to34"], 28311552)
sd = {int(k): v for k, v in C["primary_single_drop_counts"].items()}
check("backbone (single removal restores solutions)", C["primary_backbone"], [10, 19, 28, 35])
check("single-drop solution counts for t=10,19,28,35", [sd[t] for t in (10, 19, 28, 35)], [51658752, 2265088, 28311552, 2338816])
check("driver 1110 compatible-trace counts L=4..24 step 4", [C["tracedp_1110"][str(L)] for L in (4, 8, 12, 16, 20, 24)], [4, 6, 13, 20, 33, 44])
ss = C["single_seed"]
check("single-seed: occurrences of A=111010011 in a(t), t<16384", ss["A_occurrences"], 37)
check("single-seed: of those, accompanied by C0 / by C1", [ss["A_with_C0"], ss["A_with_C1"]], [1, 1])
check("single-seed: occurrences of A^2, A^3, A^4", [ss["A2_occurrences"], ss["A3_occurrences"], ss["A4_occurrences"]], [0, 0, 0])

print("== Independent verification suite: C counter (audit/partc_indep.c) ==")
check("L=36, all 36 constraints: solutions", C["indep_L36_full"], 0)
check("L=35, first 35 constraints: solutions", C["indep_L35_first35"], 1169408)
check("L=35: r(35) histogram [r35=0, r35=1]", C["indep_L35_r35_hist"], [1169408, 0])
check("L=35: forced cells (j>=2)", C["indep_L35_forced_cells"], 428)
check("L=36, r(35) free: solutions", C["indep_L36_r35_free"], 2338816)
check("L=36, r(35) free: r(35) histogram [r35=0, r35=1]", C["indep_L36free_r35_hist"], [2338816, 0])
check("forced map L=35 identical to results/forced35.txt",
      read(os.path.join(work, "forced35_out.txt")) == read(os.path.join(root, "results", "forced35.txt")), True)
check("forced map L=36 (r(35) free) identical to results/forced36free.txt",
      read(os.path.join(work, "forced36free_out.txt")) == read(os.path.join(root, "results", "forced36free.txt")), True)

print("== Independent verification suite: Z3 (audit/z3speed.py) ==")
Z = read(os.path.join(work, "z3speed", "z3speed_out.txt"))
check("z3speed.py exit code", z1, 0)
check("backbone (single removal -> SAT)", re.findall(r"backbone \(single removal -> SAT\): (.*)", Z), ["[10, 19, 28, 35]"])
check("size 4 UNSAT supersets of backbone", re.findall(r"size 4 unsat supersets of backbone: (.*)", Z), ["[]"])
check("size 5 UNSAT supersets of backbone", re.findall(r"size 5 unsat supersets of backbone: (.*)", Z), ["[]"])
m = re.search(r"checked (\d+) of 496, unsat (\[.*\]) time", Z)
check("size-6 supersets checked / UNSAT size-6 cores", [m.group(1), m.group(2)] if m else None,
      ["496", "[[8, 10, 19, 25, 28, 35], [8, 10, 19, 26, 28, 35]]"])
check("both size-6 cores UNSAT and minimal", len(re.findall(r"UNSAT True minimal True", Z)), 2)
m = re.search(r"size7 UNSAT supersets: (\d+) of (\d+) ; size-7 MUS: (\d+) (\[\[.*\]\])", Z)
if m:
    mus7 = json.loads(m.group(4))
    check("size-7 backbone supersets: UNSAT / checked", [int(m.group(1)), int(m.group(2))], [75, 4960])
    check("size-7 MUSes: count", int(m.group(3)), 16)
else:
    mus7 = None
    check("size-7 enumeration line present", False, True)
famA = [sorted([7, 10, 17, 19, k, 28, 35]) for k in (25, 26, 27, 29)]
famB = sorted(sorted([8, 10, 19, 28, 35, mm, k]) for mm in (16, 17, 18, 20, 22, 24) for k in (27, 29))
check("size-7 MUSes = Family A (4) + Family B (12)", sorted(mus7) if mus7 else None, sorted(famA + famB))
check("UNSAT subsets of size<=4 anywhere", re.findall(r"UNSAT subsets size<=4 anywhere: (.*)", Z), ["[]"])
if quick == "1":
    print("  SKIP  exhaustive size-5 brute force (QUICK=1)")
else:
    check("UNSAT subsets of size 5 anywhere", re.findall(r"UNSAT subsets size 5 anywhere: (\[.*?\]) checked", Z), ["[]"])
if quick == "1":
    print("  SKIP  drop {27,29..34} checks in z3speed.py (printed after the size-5 brute force; QUICK=1)")
else:
    check("drop {27,29..34} UNSAT / drop also 28 UNSAT",
      re.findall(r"archive reduction drop\{27,29\.\.34\} unsat: (\w+)\s+drop also 28 unsat: (\w+)", Z), [("True", "False")])
    check("first 35 constraints UNSAT? / full 36 UNSAT?", re.findall(r"first35 unsat\? (\w+)\s+full36 unsat\? (\w+)", Z), [("False", "True")])
ref = read(os.path.join(root, "results", "mus_z3_results.txt"))
strip = lambda s: [re.sub(r"(time |\s)\d+\.\d+s?$", "", l).rstrip() for l in s.splitlines()]
zl, rl = strip(Z), strip(ref)
check("z3speed.py output matches results/mus_z3_results.txt (timings ignored)", zl[:len(rl)] == rl and len(rl) > 0, True)

print("== Independent verification suite: Z3 + C existence (audit/mus_indep.py) ==")
M = read(os.path.join(work, "mus_indep", "mus_indep_out.txt"))
check("mus_indep.py exit code", z2, 0)
check("full36 count / first35 count / backbone", re.findall(r"full36 (\d+) first35 (\d+) backbone (\[.*\])", M), [("0", "1169408", "[10, 19, 28, 35]")])
check("single-drop Z3 vs DFS consistent", re.findall(r"single-drop z3 vs DFS consistent: (\w+)", M), ["True"])
for k, exp in (("4", "0 []"), ("5", "0 []"), ("6", "2 [[8, 10, 19, 25, 28, 35], [8, 10, 19, 26, 28, 35]]")):
    check("size " + k + " UNSAT supersets of backbone", re.findall(r"size " + k + " UNSAT supersets of backbone: (.*)", M), [exp])
check("both size-6 cores minimal", len(re.findall(r"minimal: True", M)), 2)
check("UNSAT subsets of size<=3 (any)", re.findall(r"UNSAT subsets of size<=3 \(any, brute z3\): (.*)", M), ["[]"])
check("drop {27,29..34} count / drop also 28 count (existence)",
      re.findall(r"drop \{27,29\.\.34\}: count (\d+)\s+drop also 28: count (\d+)", M), [("0", "1")])

print()
n_fail = checks.count(False)
if n_fail == 0:
    print("OVERALL: PASS (" + str(len(checks)) + "/" + str(len(checks)) + " checks passed)")
    sys.exit(0)
print("OVERALL: FAIL (" + str(n_fail) + " of " + str(len(checks)) + " checks failed)")
sys.exit(1)
