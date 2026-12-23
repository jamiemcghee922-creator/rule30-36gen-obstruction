#!/usr/bin/env bash
# One-command reproduction and verification of the results in
# paper/Rule30_36Gen_Obstruction_White_Paper.md
#
# Usage:  ./verify.sh            full check (about 15 minutes; dominated by the exhaustive
#                                Z3 brute force over all 376,992 subsets of size 5 in audit/z3speed.py)
#         QUICK=1 ./verify.sh    same checks, but stops audit/z3speed.py before that size-5 brute force
#
# Requires: bash, gcc, python3, and the Python package z3-solver (pip install z3-solver).
# All binaries and logs go to a temporary directory that is removed on exit.

set -u
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/rule30-verify.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
START=$(date +%s)
QUICK="${QUICK:-0}"

fail_setup() { echo "SETUP ERROR: $*" >&2; exit 2; }
command -v gcc >/dev/null 2>&1 || fail_setup "gcc not found"
command -v python3 >/dev/null 2>&1 || fail_setup "python3 not found"
python3 -c "import z3" >/dev/null 2>&1 || fail_setup "Python package z3-solver not found (install with: pip install z3-solver)"

echo "== Compiling C programs into a temporary directory =="
for p in src/conesolver src/tracedp src/genrule30 src/bm audit/partc_indep; do
  gcc -O2 -o "$WORK/$(basename "$p")" "$ROOT/$p.c" || fail_setup "compilation failed: $p.c"
done
echo "compiled: conesolver tracedp genrule30 bm partc_indep"

echo "== Running independent Z3 enumerators (audit/z3speed.py, audit/mus_indep.py) in the background =="
mkdir -p "$WORK/z3speed" "$WORK/mus_indep"
if [ "$QUICK" = "1" ]; then Z3SPEED_SRC="$WORK/z3speed_quick.py"
  # QUICK mode: stop z3speed.py just before its exhaustive size-5 brute force (all earlier checks still run)
  awk '/^# size 5 brute force/{exit} {print}' "$ROOT/audit/z3speed.py" > "$Z3SPEED_SRC"
else Z3SPEED_SRC="$ROOT/audit/z3speed.py"; fi
( cd "$WORK/z3speed" && python3 "$Z3SPEED_SRC" > z3speed_out.txt 2>&1 ) &
P1=$!
( cd "$WORK/mus_indep" && PARTC_INDEP="$WORK/partc_indep" python3 "$ROOT/audit/mus_indep.py" > mus_indep_out.txt 2>&1 ) &
P2=$!

echo "== Running primary (src/) and independent (audit/) C counters =="
python3 "$ROOT/tools/c_checks.py" "$ROOT" "$WORK" || fail_setup "C counter run failed"

echo "== Waiting for Z3 enumerators =="
wait $P1; Z1=$?
wait $P2; Z2=$?

python3 "$ROOT/tools/check_results.py" "$ROOT" "$WORK" "$Z1" "$Z2" "$QUICK"
RC=$?
END=$(date +%s)
echo "Total runtime: $((END-START)) s"
exit $RC
