# The 36-Generation Hidden-Boundary Obstruction in Rule 30

**Author:** Jamie McGhee · **Date:** December 2026

This repository accompanies the white paper
[*The 36-Generation Hidden-Boundary Obstruction in Elementary Cellular Automaton Rule 30: Exact Solution Counts, Space-Time Forcing, and Exhaustive Minimal Unsatisfiable Cores*](paper/Rule30_36Gen_Obstruction_White_Paper.md)
([PDF](paper/Rule30_36Gen_Obstruction_White_Paper.pdf)).

It is a **reproducible computational case study** of one concrete periodic-driver obstruction in Wolfram's elementary cellular automaton Rule 30, under unrestricted bi-infinite initial configurations. The right half-plane is driven at column $j = 1$ by the 9-bit word $A = 111010011$ repeated four times, and the hidden boundary $r(t) = x(t, 2)$ is required to follow the 9-bit word $C_0 = 000010001$. One, two and three repetitions are realizable, but four repetitions ($L = 36$) are impossible. The repository contains the primary solvers, an independent verification suite, and reference outputs, and `./verify.sh` reproduces and checks every core result.

**Scope.** The paper does not resolve Wolfram's Rule 30 Prize Problem 1, which remains open. The general phenomenon it illustrates, namely strip histories that are feasible on every short window but globally impossible, is already known in general form (see the Related Work section of the paper). The contribution here is the fully dissected finite instance.

## Key verified results

| Result | Value |
|---|---|
| Solutions for all 36 constraints $(A^4, C_0^4)$ | **0** |
| Solutions for the first 35 constraints, $L = 35$ | **1,169,408** |
| Solutions for the first 35 constraints, $L = 36$ with $r(35)$ free | **2,338,816**, all with $r(35) = 0$ |
| Forced hidden cells ($t \in [0,35]$, $j \in [2,36]$) given the first 35 constraints | **428** (421 on rows $t = 0 \dots 34$, plus 7 on row $t = 35$) |
| Forcing mechanism | $t = 22 \to 23 \to 30$ wall/diagonal: a solid run of 1s across $j = 1 \dots 12$ at $t = 22$ collapses to 0s at $t = 23$, launching a forced-1 diagonal that locks $r(35) = 0$ |
| Necessary backbone | $\{10, 19, 28, 35\}$ |
| Single-drop solution counts ($t = 10, 19, 28, 35$) | 51,658,752; 2,265,088; 28,311,552; 2,338,816 |
| Minimum MUS size | **6** |
| Unique minimum cores | $\{8, 10, 19, 25, 28, 35\}$ and $\{8, 10, 19, 26, 28, 35\}$ |
| MUSes of size 7 | **16**, in Family A (4 cores) and Family B (12 cores) |
| Local single-cell unit propagation | Does not derive $r(35) = 0$ or a contradiction (100, 29, 33 and 13 cells deduced, no conflict) |

All counts were obtained by exhaustive enumeration and confirmed by two independently written implementations (bit-parallel C depth-first search counters and Z3 SAT encodings).

## Repository layout

```
.
├── README.md
├── LICENSE                 MIT (code); paper/ under CC BY 4.0
├── verify.sh               one-command reproduction and verification
├── paper/
│   ├── Rule30_36Gen_Obstruction_White_Paper.md
│   └── Rule30_36Gen_Obstruction_White_Paper.pdf
├── src/                    primary solvers
│   ├── conesolver.c        bit-parallel DFS finite-cone counter
│   ├── tracedp.c           diagonal DP count of distinct compatible boundary traces
│   ├── genrule30.c         single-seed Rule 30 generator
│   ├── bm.c                Berlekamp–Massey linear-complexity helper
│   └── run_stage2.py       primary suite: forced-cell map, unit-propagation closure, Z3 MUS enumeration
├── audit/                  independent verification suite
│   ├── partc_indep.c       independent bit-parallel DFS counter and forced-cell mapper
│   ├── z3speed.py          independent Z3 backbone and MUS enumeration (sizes 4–7)
│   └── mus_indep.py        independent Z3 encoding cross-checked against the C counter
├── tools/                  helper scripts used by verify.sh
│   ├── c_checks.py
│   └── check_results.py
└── results/                reference outputs
    ├── muses.json          deletion-order MUS sample (includes size-8 and size-9 cores)
    ├── mus_z3_results.txt  independent Z3 enumeration log
    ├── forced35.txt        forced-cell map, first 35 constraints, L = 35
    └── forced36free.txt    forced-cell map, first 35 constraints, L = 36 with r(35) free
```

## Prerequisites

- `gcc`
- `python3` (3.8 or later)
- the Python package `z3-solver` (developed with version 5.5.0): `pip install z3-solver`
- `bash`

`src/run_stage2.py` additionally needs `numpy` and `scipy`, but `verify.sh` does not run it.

## Quickstart

```bash
./verify.sh
```

`verify.sh` compiles the C programs into a temporary directory (removed on exit), runs the primary counters and the independent verification suite, compares every core result with the values reported in the paper and with the reference files in `results/`, and prints a PASS/FAIL line for each check followed by an overall summary. It exits with status 0 only if every check passes.

The full run takes about 15 minutes on a typical laptop, mostly because `audit/z3speed.py` exhaustively tests all 376,992 subsets of size 5. To skip only that brute force:

```bash
QUICK=1 ./verify.sh
```

To run the primary suite in full (writes `src/stage2_results.json` and builds into `build/`):

```bash
python3 src/run_stage2.py
```

## Citation

```bibtex
@misc{mcghee2026rule30obstruction,
  author = {Jamie McGhee},
  title  = {The 36-Generation Hidden-Boundary Obstruction in Elementary Cellular Automaton Rule 30: Exact Solution Counts, Space-Time Forcing, and Exhaustive Minimal Unsatisfiable Cores},
  year   = {2026},
  month  = dec,
  note   = {Reproducible computational case study}
}
```

## License

- Source code (`src/`, `audit/`, `tools/`, `verify.sh`): [MIT License](LICENSE).
- White paper (`paper/`): [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).

Copyright (c) 2026 Jamie McGhee.
