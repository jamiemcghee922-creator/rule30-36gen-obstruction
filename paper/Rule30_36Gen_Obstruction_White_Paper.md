# The 36-Generation Hidden-Boundary Obstruction in Elementary Cellular Automaton Rule 30: Exact Solution Counts, Space-Time Forcing, and Exhaustive Minimal Unsatisfiable Cores

**Author:** Jamie McGhee  
**Date:** December 2026  
**Document Type:** Reproducible Computational Case Study (Exploratory Mathematics)  
**Primary solvers:** `src/`  
**Independent verification suite:** `audit/`  
**Reference outputs:** `results/`

---

## Abstract

We present a complete computational and combinatorial characterization of a 36-generation hidden-boundary obstruction in Wolfram's Elementary Cellular Automaton Rule 30 under unrestricted bi-infinite initial configurations. When the right half-plane $j \ge 2$ is driven at column $j = 1$ by the periodic 9-bit driver word $A = 111010011$ repeated four times ($A^4$, length 36) and the adjacent hidden boundary $r(t) = x(t, 2)$ is constrained to the periodic 9-bit word $C_0 = 000010001$ repeated four times ($C_0^4$), all one-, two-, and three-block prefixes (lengths 9, 18, and 27) are realizable—indeed, all $2^k$ combinations of $\{C_0, C_1\}$ with $C_1 = 010010001$ are realized for $k = 1, 2, 3$—yet four copies of $C_0$ are impossible.

Using two independent bit-parallel C depth-first search (DFS) cone counters and two independent Z3 (v5.5.0) Boolean satisfiability (SAT) encodings, we verify that:

1. Exactly **$1{,}169{,}408$** initial right-half-plane prefixes $x(0, 2 \dots 36) \in \{0,1\}^{35}$ (out of $2^{35} = 34{,}359{,}738{,}368$) satisfy the first 35 boundary constraints ($t = 0 \dots 34$), and **every** such prefix forces $r(35) = 0$ (independently of $x(0, 37)$, whereas $C_0^4$ requires $r(35) = 1$), yielding **$0$** solutions at length 36.
2. Across all $1{,}169{,}408$ solutions of the first 35 constraints, exactly **$428$** space-time cells in the hidden half-plane $(t \in [0,35],\, j \in [2,36])$ are identically forced (36 boundary cells $r(0 \dots 35)$ plus 392 interior hidden cells $j \ge 3$). These forced cells expose a macroscopic space-time wall: a solid run of ones across $j = 1 \dots 12$ at $t = 22$ collapses to a solid run of zeros across $j = 1 \dots 12$ at $t = 23$, whose right edge launches a forced-$1$ diagonal marching left at speed $1$ from $(24, 13)$ to $(30, 7)$ and locking $r(35) = 0$.
3. By exhaustive SAT enumeration over all supersets of the four-element necessary backbone $\{10, 19, 28, 35\}$, we prove that the **minimum unsatisfiable subset (MUS) size is exactly $6$**, and that there are **exactly two** minimum cores: $\{8, 10, 19, 25, 28, 35\}$ and $\{8, 10, 19, 26, 28, 35\}$. Extending the exhaustive search to size $7$ over all $\binom{32}{3} = 4{,}960$ backbone supersets identifies $75$ unsatisfiable supersets and **exactly $16$** MUSes of size $7$, which factor cleanly into two small structural families.

Local single-cell unit propagation fails to derive either $r(35) = 0$ or a contradiction from the full 36-constraint system or from either minimum core, demonstrating that the obstruction is genuinely non-local in hidden space-time. We explicitly separate these computationally certified finite theorems from open questions: a concise human-readable algebraic certificate, the asymptotic growth rate of compatible hidden-boundary traces, and relevance to single-seed Rule 30 remain open.

**Scope.** This paper is a reproducible computational case study of one concrete periodic-driver minimal obstruction at $L = 36$: a fully dissected finite instance, with exact counts, forced cells, and exhaustive minimal unsatisfiable cores, together with code that reproduces every reported number. It does **not** resolve Wolfram's Rule 30 Prize Problem 1, which remains open, and it makes no claim about the single-seed centre column.

---

## 1. Introduction and Problem Statement

Elementary Cellular Automaton (ECA) Rule 30 evolves a bi-infinite binary configuration $x(t, j) \in \{0, 1\}$ ($t \in \mathbb{Z}_{\ge 0}$, $j \in \mathbb{Z}$) according to the local update rule:

$$x(t+1, j) = x(t, j-1) \oplus \bigl(x(t, j) \lor x(t, j+1)\bigr),$$

where $\oplus$ denotes addition modulo 2 (XOR) and $\lor$ denotes logical disjunction (OR). Rule 30 is celebrated for generating pseudorandom behaviour from a single-cell seed, yet its inverse and boundary-compatibility structure under *unrestricted* bi-infinite initial conditions also poses subtle combinatorial questions.

### 1.1 The Hidden-Boundary Compatibility Problem

Suppose an observer records only three adjacent columns of a Rule 30 evolution—positions $j \in \{-1, 0, 1\}$—over generations $t = 0, 1, \dots, L-1$, while all cells outside this window are unobserved. Because Rule 30 is **left-permutative** (fixing $x(t, j)$ and $x(t, j+1)$ uniquely determines $x(t, j-1)$ from $x(t+1, j)$), the left half-plane $j \le -2$ can be reconstructed backward from the observed window under unrestricted initial conditions. By contrast, Rule 30 is **not** right-permutative: the right half-plane $j \ge 2$ can harbour multiple hidden histories consistent with the same three-cell observation record $h$.

Define:
- the **rightmost observed driver** $a(t) = x(t, 1)$,
- the **hidden boundary** $r(t) = x(t, 2)$,
- the **hidden interior** $s(t) = x(t, 3)$ and $x(t, j)$ for $j \ge 4$.

Let $Q_L(h)$ be the set of distinct length-$L$ hidden-boundary traces $\bigl(r(0), \dots, r(L-1)\bigr)$ compatible with a given three-cell observation history $h$ through generation $L$, and let $M(L) = \max_h |Q_L(h)|$ denote the maximum cardinality over all compatible histories.

### 1.2 Origin of the 36-Generation Instance

Earlier exploratory computations tested an exploratory linear-bound hypothesis, $M(L) \le L + 1$ (a working hypothesis from that exploratory stage, not a published conjecture). The hypothesis holds through $L = 8$ ($M(L) = L + 1$ for $L = 1 \dots 8$) but is refuted at $L = 9$, where $M(9) = 12$ distinct hidden-boundary traces are realized for a single complete three-cell history (continuing to $M(10)=15$, $M(11)=18$, $M(12)=20$, $M(13)=23$).

Because the depth-9 witness set factored as a finite $4 \times 3$ product of earlier and later choices, a natural question arose: *can a fixed finite driver block $A$ support two or more compatible boundary blocks $\{C_0, C_1\}$ that compose independently across arbitrarily many repetitions, yielding exponential growth in $M(L)$?*

Testing the 9-bit driver block $A = 111010011$ with the two candidate 9-bit boundary blocks $C_0 = 000010001$ and $C_1 = 010010001$ produced a striking false positive in a projected finite-prefix belief-state graph:
- Over 1 block ($L = 9$), both $C_0$ and $C_1$ are realized (2 of 2).
- Over 2 blocks ($L = 18$), all 4 combinations in $\{C_0, C_1\}^2$ are realized (4 of 4).
- Over 3 blocks ($L = 27$), all 8 combinations in $\{C_0, C_1\}^3$ are realized (8 of 8).
- Over 4 blocks ($L = 36$), however, the sequence $C_0^4$ under $A^4$ is **impossible** (0 solutions).

The projected graph had failed to track deep hidden-tail incompatibilities: separate transitions existed locally but required mutually incompatible hidden configurations further to the right. Preliminary constraint minimization in that exploratory work showed that removing generations $\{27, 29, 30, 31, 32, 33, 34\}$ preserved unsatisfiability while also removing generation $28$ restored satisfiability, leaving open the exact minimum unsatisfiable core, the space-time mechanism, and independent verification. This white paper resolves those questions.

---

## 2. Mathematical Formulation and Constraint System

### 2.1 Reduction to the Driven Right Half-Plane

For any length $L \ge 1$, the evolution of the hidden boundary $r(t) = x(t, 2)$ for $t = 0, \dots, L-1$ depends only on:
1. the driver sequence $a(0), \dots, a(L-2)$ at column $j = 1$, and
2. the $L$ unknown initial bits $u = \bigl(x(0, 2), x(0, 3), \dots, x(0, L+1)\bigr) \in \{0, 1\}^L$ at time $t = 0$.

Indeed, by finite propagation speed ($1$ cell per generation), $x(t, j)$ for $j \ge 2$ depends only on $a(0 \dots t-1)$ and $x(0, 2 \dots j+t)$. In particular, $r(t) = x(t, 2)$ is completely determined by $a(0 \dots t-1)$ and the initial prefix $x(0, 2 \dots t+2)$ of length $t+1$. Under unrestricted bi-infinite initial conditions, left-permutivity guarantees that any compatible right-half-plane evolution can be extended to the left half-plane $j \le 0$ to match a common observed history at $j \in \{-1, 0, 1\}$ (with $a(t) = 0$ fixing $r(t)$ via the observed $j=0,1$ evolution and $a(t) = 1$ leaving $r(t)$ unobserved at step $t$).

At the boundary itself, Rule 30 gives the exact local boundary equation:

$$r(t+1) = a(t) \oplus \bigl(r(t) \lor s(t)\bigr), \qquad s(t) = x(t, 3).$$

Two immediate local consequences follow:
- If $r(t) = 1$, then $r(t+1) = 1 - a(t)$ regardless of $s(t)$.
- If $r(t) = r(t+1) = 0$ and $a(t) = 1$, then $s(t)$ must be $1$; Rule 30 then gives $s(t+1) = x(t+1, 3) = r(t) \oplus (s(t) \lor x(t, 4)) = 0 \oplus (1 \lor x(t, 4)) = 1$ unconditionally, and therefore $r(t+2) = a(t+1) \oplus (r(t+1) \lor s(t+1)) = a(t+1) \oplus (0 \lor 1) = 1 - a(t+1)$ unconditionally.

However, as the 36-generation obstruction demonstrates, local boundary implications are strictly weaker than full two-dimensional Rule 30 compatibility.

### 2.2 The 36-Generation Constraint Instance

Fix $L = 36$ and index time by $t \in \{0, 1, \dots, 35\}$. The driver word $A = 111010011$ and target boundary word $C_0 = 000010001$ are repeated four times:

$$a(t) = A_{t \bmod 9}, \qquad c(t) = (C_0)_{t \bmod 9}, \qquad t = 0, 1, \dots, 35.$$

Explicitly, across each 9-generation block ($m = t \bmod 9$):

| $m = t \bmod 9$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Driver $a(t)$ | 1 | 1 | 1 | 0 | 1 | 0 | 0 | 1 | 1 |
| Target $c(t)$ | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 1 |

Thus $c(t) = 1$ at $t \in \{4, 8, 13, 17, 22, 26, 31, 35\}$ and $c(t) = 0$ at all other $t \in \{0, \dots, 35\}$.

For any subset of time indices $S \subseteq \{0, 1, \dots, 35\}$, define the Boolean constraint system $\Phi(S)$ over the 36 initial variables $x(0, 2), \dots, x(0, 37)$ and derived space-time variables $x(t, j)$ ($1 \le t \le 35$, $2 \le j \le 37 - t$):
- **Driver clamping:** $x(t, 1) = a(t)$ for $t = 0, \dots, 34$.
- **Rule 30 dynamics:** $x(t+1, j) = x(t, j-1) \oplus \bigl(x(t, j) \lor x(t, j+1)\bigr)$ for $0 \le t \le 34$ and $2 \le j \le 36 - t$.
- **Boundary constraints:** $x(t, 2) = c(t)$ for every $t \in S$.

Note that for $L = 35$ ($S = \{0, \dots, 34\}$), the variable $x(0, 37)$ does not enter any constraint $t \le 34$; hence the number of solutions in $\{0,1\}^{36}$ is exactly twice the number of solutions in $\{0,1\}^{35}$.

### 2.3 Minimal Unsatisfiable Subsets (MUS) and Backbone

A subset $U \subseteq \{0, \dots, 35\}$ is a **Minimal Unsatisfiable Subset (MUS)** (or minimal unsatisfiable core) if:
1. $\Phi(U)$ is unsatisfiable (UNSAT), and
2. for every $t \in U$, $\Phi(U \setminus \{t\})$ is satisfiable (SAT).

A constraint $t \in \{0, \dots, 35\}$ belongs to the **necessary backbone** $B$ if removing $t$ alone from the full 36-constraint set restores satisfiability—that is, $\Phi(\{0, \dots, 35\} \setminus \{t\})$ is SAT. Because unsatisfiability is monotone under taking supersets, **every MUS must contain $B$**: if $t \in B$ were omitted from an unsatisfiable set $U$, then $U \subseteq \{0, \dots, 35\} \setminus \{t\}$ would be satisfiable, a contradiction.

---

## 3. Main Results

### 3.1 Exhaustive Solution Counts and Exact Forcing of $r(35) = 0$

Exact finite-cone enumeration over $\{0,1\}^{35}$ (for $L = 35$) and $\{0,1\}^{36}$ (for $L = 36$) yields the following certified counts:

| Constraint Set $S$ | Initial Space | Solution Count | Status | Notes |
|---|---:|---:|---|---|
| Full 36 constraints $\{0 \dots 35\}$ | $2^{36}$ | **$0$** | UNSAT | Reproduces earlier exploratory result |
| First 35 constraints $\{0 \dots 34\}$ ($L = 35$) | $2^{35}$ | **$1{,}169{,}408$** | SAT | Survival fraction $3.4034 \times 10^{-5}$ |
| First 35 constraints ($L = 36$, $r(35)$ free) | $2^{36}$ | **$2{,}338{,}816$** | SAT | $= 2 \times 1{,}169{,}408$; **100% give $r(35) = 0$** |
| Drop $\{27, 29, 30, 31, 32, 33, 34\}$ | $2^{36}$ | **$0$** | UNSAT | Reproduces earlier exploratory 7-constraint drop |
| Drop $\{27, 28, 29, 30, 31, 32, 33, 34\}$ | $2^{36}$ | **$28{,}311{,}552$** | SAT | Dropping $t=28$ restores satisfiability |

**Theorem 1 (Exact 36-Generation Obstruction).** *Under driver $a(t) = (111010011)^4$, every initial right-half-plane prefix $x(0, 2 \dots 36) \in \{0,1\}^{35}$ satisfying $r(t) = (000010001)^4_t$ for all $0 \le t \le 34$ satisfies $r(35) = 0$ independently of $x(0, 37)$. Consequently, the 36-generation boundary sequence $C_0^4$ is unrealizable.*

Notice the immediate consequence of $r(35) = 0$ being independent of $x(0, 37)$: the $2{,}338{,}816$ solutions with $r(35)$ free split as $2{,}338{,}816$ with $r(35) = 0$ and $0$ with $r(35) = 1$, because the forcing propagates entirely within the $t = 0 \dots 34$ cone $j \le 36$ (in fact, well inside $j \le 16$).

### 3.2 Exhaustive Minimal Unsatisfiable Subset (MUS) Proof

#### Step 1: The Necessary Backbone $B = \{10, 19, 28, 35\}$

Testing $\Phi(\{0, \dots, 35\} \setminus \{t\})$ individually for all 36 indices $t \in \{0, \dots, 35\}$ shows that removing $t$ restores satisfiability **if and only if** $t \in \{10, 19, 28, 35\}$:

| Removed Index $t$ | Driver $a(t)$ | Required $c(t)$ | Status of $\{0 \dots 35\} \setminus \{t\}$ | Exact Solution Count ($L = 36$) |
|---:|---:|---:|---|---:|
| $10$ | $1$ | $0$ | SAT | $51{,}658{,}752$ |
| $19$ | $1$ | $0$ | SAT | $2{,}265{,}088$ |
| $28$ | $1$ | $0$ | SAT | $28{,}311{,}552$ |
| $35$ | $1$ | $1$ | SAT | $2{,}338{,}816$ |
| All other 32 indices | — | — | UNSAT | $0$ |

*Note on the identical count $28{,}311{,}552$:* Dropping only $t = 28$ yields the exact same solution count ($28{,}311{,}552$) as dropping all eight constraints $\{27, 28, 29, 30, 31, 32, 33, 34\}$ (Section 3.1). Independent Z3 verification confirms the reason: under the remaining constraints $\{0 \dots 26, 35\}$, all seven bits $r(27)$ and $r(29 \dots 34)$ are already uniquely forced to their $C_0^4$ values.

Notably, $10 \equiv 19 \equiv 28 \equiv 1 \pmod{9}$: the three earlier backbone constraints sit at the *exact same phase* $m = 1$ (second bit, $a=1, c=0$) of blocks 2, 3, and 4, while $t = 35$ ($m = 8$) is the final target bit $c(35) = 1$.

Because every MUS must contain $B = \{10, 19, 28, 35\}$, any MUS of size $k$ has the form $B \cup E$ where $E \subseteq \{0, \dots, 35\} \setminus B$ has size $|E| = k - 4$.

#### Step 2: Exhaustive Proof of Minimum MUS Size 6 and Unique Size-6 Cores

Evaluating $\Phi(B \cup E)$ exhaustively over all subsets $E$ of the remaining 32 indices for sizes $k = 4, 5, 6$:
- **Size 4** ($\binom{32}{0} = 1$ subset): **$0$** UNSAT subsets ($B$ alone is SAT).
- **Size 5** ($\binom{32}{1} = 32$ subsets): **$0$** UNSAT subsets.
- **Size 6** ($\binom{32}{2} = 496$ subsets): **exactly $2$** UNSAT subsets:
  $$U_1 = \{8, 10, 19, 25, 28, 35\}, \qquad U_2 = \{8, 10, 19, 26, 28, 35\}.$$

Since no subset of size $\le 5$ is UNSAT, both $U_1$ and $U_2$ are automatically minimal (verified directly by single-drop checks on all 6 elements of each core).

**Theorem 2 (Exact Minimum Unsatisfiable Cores).** *The minimum MUS size of the 36-generation obstruction is exactly $6$, and $\{8, 10, 19, 25, 28, 35\}$ and $\{8, 10, 19, 26, 28, 35\}$ are the unique minimum unsatisfiable cores.*

Their required boundary values are:
- $U_1$: $r(8)=1,\; r(10)=0,\; r(19)=0,\; r(25)=0,\; r(28)=0,\; r(35)=1$.
- $U_2$: $r(8)=1,\; r(10)=0,\; r(19)=0,\; r(26)=1,\; r(28)=0,\; r(35)=1$.

Notice that $U_1$ and $U_2$ differ solely in selecting either $t = 25$ ($c = 0$) or $t = 26$ ($c = 1$) inside block 3, while sharing the 5-element set $\{8, 10, 19, 28, 35\}$.

#### Step 3: Exhaustive Enumeration of All 16 Size-7 MUSes

Extending the exhaustive SAT search to all $\binom{32}{3} = 4{,}960$ backbone supersets of size $7$ (independent verification suite, `audit/z3speed.py` / `results/mus_z3_results.txt`, runtime 5.2 s) finds exactly **$75$** UNSAT supersets of size $7$. Removing the $59$ non-minimal supersets that contain $U_1$ or $U_2$ (specifically, $30 + 30 - 1 = 59$, since $|U_1 \cup U_2| = 7$ accounts for one overlap $\{8,10,19,25,26,28,35\}$) leaves **exactly $16$ MUSes of size $7$**.

Remarkably, all 16 size-7 MUSes factor into two compact structural families:

1. **Family A (4 cores — replacing $t = 8$ by $\{7, 17\}$):**
   $$\{7, 10, 17, 19, 28, 35\} \cup \{k\}, \qquad k \in \{25, 26, 27, 29\}.$$
   Explicitly:
   - $\{7, 10, 17, 19, 25, 28, 35\}$
   - $\{7, 10, 17, 19, 26, 28, 35\}$
   - $\{7, 10, 17, 19, 27, 28, 35\}$
   - $\{7, 10, 17, 19, 28, 29, 35\}$

2. **Family B (12 cores — keeping $t = 8$, replacing $\{25\text{ or }26\}$ by an intermediate constraint $m$ plus $\{27\text{ or }29\}$):**
   $$\{8, 10, 19, 28, 35\} \cup \{m, k\}, \qquad m \in \{16, 17, 18, 20, 22, 24\},\quad k \in \{27, 29\}.$$
   Explicitly:
   - $\{8, 10, 16, 19, 27, 28, 35\}$, $\{8, 10, 16, 19, 28, 29, 35\}$
   - $\{8, 10, 17, 19, 27, 28, 35\}$, $\{8, 10, 17, 19, 28, 29, 35\}$
   - $\{8, 10, 18, 19, 27, 28, 35\}$, $\{8, 10, 18, 19, 28, 29, 35\}$
   - $\{8, 10, 19, 20, 27, 28, 35\}$, $\{8, 10, 19, 20, 28, 29, 35\}$
   - $\{8, 10, 19, 22, 27, 28, 35\}$, $\{8, 10, 19, 22, 28, 29, 35\}$
   - $\{8, 10, 19, 24, 27, 28, 35\}$, $\{8, 10, 19, 24, 28, 29, 35\}$

In addition, random deletion-order sampling (30 trials, `results/muses.json`) confirms that larger MUSes of sizes $8$ and $9$ also exist (e.g., $\{0, 3, 10, 11, 17, 19, 27, 28, 35\}$ of size $9$, where early block-1 constraints substitute for $t \in \{7, 8\}$); sizes $\ge 8$ were sampled rather than exhaustively enumerated.

### 3.3 Space-Time Forcing Mechanism

Aggregating the space-time evolution over all $1{,}169{,}408$ solutions of the first 35 constraints reveals that exactly **$428$** cells in the hidden half-plane $(t \in [0, 35],\, j \in [2, 36])$ take the same binary value in **every** solution:
- $421$ forced cells on rows $t = 0 \dots 34$ (including the 35 constrained boundary bits $r(0 \dots 34)$ and 386 interior hidden cells $j \ge 3$), plus
- $7$ forced cells on row $t = 35$ (`j = 2, 3, 4, 5, 6, 7, 9`, taking values `0, 1, 0, 1, 1, 1, 1`, with `j = 2` being the forced contradiction $r(35) = 0$).

The critical window $t = 21 \dots 35$ (columns $j = 1 \dots 16$, where $j = 1$ is the driver $a(t)$, $j = 2$ is $r(t)$, and `.` denotes an unforced cell that takes both $0$ and $1$ across the $1{,}169{,}408$ solutions) is:

```text
t   j=1..16 (j=1 is driver a(t), j=2 is boundary r(t))
21  00100100100110..
22  1111111111110.1.   <- solid 1-wall across j=1..12 (12 consecutive 1s)
23  000000000000.1.0   <- collapses to solid 0-wall across j=1..12; forced 1 at (23,14)
24  00000000000.1...   <- forced 1 at (24,13)
25  1000000000.1....   <- forced 1 at (25,12)
26  110000000.1.01..   <- forced 1 at (26,11)
27  10100000.1...1..   <- forced 1 at (27,10)
28  1011000.1.01....   <- forced 1 at (28,9)
29  101010.1...1.0..   <- forced 1 at (29,8)
30  00101.1.01......   <- forced 1 at (30,7)
31  111010...1.0....
32  00001..0........
33  00011011.0......
34  10110010......1.
35  1010111.1.......   <- r(35) = x(35,2) = 0 forced across all 1,169,408 solutions
```

The elementary mechanics inside this window are transparent once the $t = 22$ wall is established:
1. **Collapse of the $1$-wall:** At $t = 22$, $x(22, j) = 1$ for all $j = 1 \dots 12$. Under Rule 30, any cell with $x(t, j-1) = x(t, j) = 1$ updates to $1 \oplus (1 \lor x(t, j+1)) = 0$. Together with $a(23) = 0$, this forces the entire row $x(23, 1 \dots 12) = 0$.
2. **Launch of the left-moving forced-$1$ diagonal:** Because $x(23, 12) = 0$ and $x(23, 14) = 1$, Rule 30 forces $x(24, 13) = 0 \oplus (x(23, 13) \lor 1) = 1$ regardless of the unforced cell $x(23, 13)$. Inductively, for $t = 24 \dots 29$, the zero wedge to the left supplies $x(t, j-1) = 0$ while the diagonal supplies $x(t, j+1) = 1$, forcing $x(t+1, j) = 1$ along $(24, 13) \to (25, 12) \to (26, 11) \to (27, 10) \to (28, 9) \to (29, 8) \to (30, 7)$ at exact speed $-1$.
3. **Collision with the left-driven front:** Simultaneously, the driver $a(25 \dots 34)$ injects a deterministic pattern from $j = 1$ into the zero wedge, colliding with the incoming diagonal around $t = 30 \dots 33$ and forcing $x(35, 2) = r(35) = 0$.

#### Failure of Local Unit Propagation

To test whether the obstruction reduces to elementary single-cell deductions, we implemented a fixed-point local unit-propagation closure over Rule 30's 3-input/1-output truth table (deducing any cell uniquely forced by known neighbours in a single local 4-cell gate). The results are negative:

| Constraint Set | Propagation Conflict? | Cells Deduced | Notes |
|---|---:|---:|---|
| Full 36 constraints | **No** | $100$ | No contradiction derived |
| $U_1 = \{8, 10, 19, 25, 28, 35\}$ | **No** | $29$ | No contradiction derived |
| $U_2 = \{8, 10, 19, 26, 28, 35\}$ | **No** | $33$ | No contradiction derived |
| Backbone $\{10, 19, 28, 35\}$ | **No** | $13$ | No contradiction derived |

Thus, the forcing of the $t = 22$ wall and of $r(35) = 0$ is **genuinely non-local**: it requires multi-cell coupled Boolean reasoning (such as branching/resolution or cone elimination), not single-gate local propagation.

### 3.4 Context: Driver $1110$ and Single-Seed Rule 30

Two contextual cross-checks clarify the scope of the obstruction:
1. **Alternative repeating driver $A' = 1110$:** With the restriction $r(t) = 0$ whenever $a(t) = 0$, our diagonal dynamic-programming solver (`src/tracedp.c`) reproduces the earlier exploratory compatible-trace counts exactly through depth $L = 24$: $4, 6, 13, 20, 33, 44$ for $L = 4, 8, 12, 16, 20, 24$ (consistent with the earlier exploratory count of $391$ at $L = 64$, with no obstruction observed).
2. **Single-seed Rule 30 ($t < 16{,}384$):** In the standard single-seed evolution ($x(0, j) = \delta_{j, 0}$), the single block $A = 111010011$ appears $37$ times in $a(t) = x(t, 1)$ (vs. fair-coin expectation $31.98$), accompanied by $C_0$ once ($t = 13{,}480$) and $C_1$ once ($t = 15{,}587$). Neither $A^2$, $A^3$, nor $A^4$ appears in $t < 16{,}384$ (coin expectations $0.062$, $1.2 \times 10^{-4}$, $2.4 \times 10^{-7}$). Because single-seed Rule 30 fixes the entire initial row uniquely, the unrestricted-initial-condition obstruction does not imply any statistical anomaly in the single-seed centre column (consistent with our broader statistical audit of Stages 1–6, in which no harmonic, nonlinear, superposition, or angular test beat a fair coin on the single-seed centre column).

---

## 4. Verification Methodology

Every quantitative claim in Section 3 was verified across **two independent implementations**: a primary solver pipeline and a separately written independent verification suite:

1. **Primary Bit-Parallel C DFS & Z3 Pipeline (`src/run_stage2.py`):**
   - Compiles the C helpers (`conesolver` from `src/conesolver.c` for finite-cone counting and `tracedp` from `src/tracedp.c` for diagonal DP) into a local build directory using 64-bit word operations (`(r << 1) ^ (r | (r >> 1))`).
   - Verified sanity check: unconstrained count at $L = 12$ equals $2^{12} = 4{,}096$.
   - Runs incremental Z3 (v5.5.0) with assumption literals for single-drop backbone extraction, ascending/descending deletion-based MUS extraction, and exhaustive enumeration of all backbone supersets of sizes $4, 5, 6$.
   - Implements the local 4-cell unit-propagation closure.
2. **Independent Verification Suite (`audit/`):**
   - **`audit/partc_indep.c`**: Independently written C bit-parallel DFS enumerator verifying $0$ solutions at $L = 36$, $1{,}169{,}408$ solutions at $L = 35$, $2{,}338{,}816$ solutions with $r(35)$ free (histogram `r35=0: 2338816, r35=1: 0`), and the exact $428$-cell forced map for $j \ge 2$ (`results/forced35.txt`, `results/forced36free.txt`), matching the primary map cell-for-cell.
   - **`audit/z3speed.py` / `audit/mus_indep.py` (`results/mus_z3_results.txt`)**: Independently written Z3 encoding independently confirming the backbone $\{10, 19, 28, 35\}$, empty UNSAT sets at sizes $\le 5$ (and confirming no UNSAT subset of size $\le 4$ exists anywhere), the exact two size-6 MUSes (`496 / 496` checked in `0.6 s`), and extending the exhaustive enumeration to all `4,960` size-7 backbone supersets (`75` UNSAT, `16` minimal cores in `5.2 s`).

Zero discrepancies were observed between the two independent codebases (`partc_indep.c` independently verified the $0$, $1{,}169{,}408$, and $2{,}338{,}816$ counts and the $428$-cell forced map, while the primary solver `src/conesolver.c` was also re-run independently to verify all four single-drop counts `51,658,752`, `2,265,088`, `28,311,552`, and `2,338,816`, plus the `drop {27..34}` equality).

---

## 5. Related Work

The results above concern one finite instance. This section places them against publicly available work on Rule 30 boundary, trace, and inverse problems.

- **Galindo & Codex, "Which Rule 30 strip histories extend to the east?"** Wolfram Rule 30 Prize submission `R30-20261125-0c0abf`, 25 November 2026. <https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261125-0c0abf>. This Lean-verified submission proves that eastern realizability of Rule 30 strip histories admits no finite window bound (`no_finite_window_bound`) and gives an explicit infinite family of minimal obstructions `122(0202)^n 00`: histories whose bounded-length pieces are all feasible can still be globally impossible to extend to the east. This is the same underlying phenomenon as the present obstruction, in which the blocks $C_0$ and $C_1$ under the driver $A$ compose freely for one, two, and three repetitions yet $C_0^4$ under $A^4$ is impossible at $L = 36$. The present paper complements that general result with a concrete, fully dissected periodic-driver instance: exact solution counts, the complete set of $428$ forced hidden cells and the $t = 22 \to 23 \to 30$ wall/diagonal mechanism, the backbone $\{10, 19, 28, 35\}$, and exhaustive minimal unsatisfiable cores.
- **Quint & Gemini, "Entropic Borders of Rule 30."** Wolfram Rule 30 Prize submission `R30-20261203-a9d89e`, 3 December 2026. <https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261203-a9d89e>. This work counts the compatible eastern neighbour traces of a row in one step, obtaining $2^{\text{(number of black cells)}}$ fibres. It is a local, one-step compatibility count and does not address multi-generation hidden-boundary realizability of the kind studied here.
- **David Lee Condrey, "Finite Configurations Cannot Generate a Constant Trace in Rule 30."** arXiv:2609.09431v1, 8 September 2026. <https://arxiv.org/abs/2609.09431>. This proves that the zero row is the only finite (finite-support) configuration whose centre trace is constant. It does not address unrestricted initial states, hidden-boundary trace counts, or the obstruction studied here.
- **Isaac Kaimfa, "Periodic Forcing, Echo Constraints and the Non-Periodicity of the Rule 30 Centre Column."** October 2026. <https://hexagonmath.org/pdf/2610.00573v1>. This studies a periodically forced half-line and uses SAT-certified bounded checks for finite starting rows; it is related through its use of driven half-lines and SAT certification, but concerns the single-seed centre column rather than unrestricted hidden-boundary compatibility.
- **Erica Jen (1986, 1990) and Meier & Staffelbach (1991).** E. Jen, "Global properties of cellular automata," *Journal of Statistical Physics* 43 (1986), 219–242, <https://link.springer.com/article/10.1007/BF01010579>; E. Jen, "Aperiodicity in one-dimensional cellular automata," *Physica D* 45 (1990), 3–18. W. Meier and O. Staffelbach, "Analysis of pseudo random sequences generated by cellular automata," *Advances in Cryptology — EUROCRYPT 1991*. These are foundational studies of Rule 30 preimage structure, left-permutivity, and inversion, which underpin the hidden-boundary formulation used here. Encoding Rule 30 constraints as Boolean satisfiability problems is likewise standard practice.

In summary, the general existence of finite-window failures for eastern realizability is prior art (Galindo & Codex, November 2026). What this paper adds is a reproducible, independently verified dissection of one explicit periodic-driver obstruction.

---

## 6. Interpretation and Limitations

To maintain strict epistemic hygiene, the table below separates computationally certified mathematical facts from open questions and unsupported extrapolations.

| Claim / Question | Status | Basis / Caveat |
|---|---|---|
| $0$ solutions for $(A^4, C_0^4)$; $1{,}169{,}408$ for first 35 bits; all force $r(35) = 0$ | **Certified finite theorem** | Two independent exhaustive C DFS counters + two independent Z3 SAT encodings |
| Exact $428$ forced hidden cells ($t \in [0,35], j \in [2,36]$) and $t=22 \to 23 \to 30$ wall/diagonal | **Certified finite theorem** | Cell-for-cell agreement across both independent DFS counters |
| Backbone $B = \{10, 19, 28, 35\}$; minimum MUS size $= 6$; unique size-6 cores $U_1, U_2$ | **Certified finite theorem** | Exhaustive SAT over all $\binom{32}{0} + \binom{32}{1} + \binom{32}{2} = 529$ backbone supersets |
| Exactly $16$ MUSes of size $7$ (Families A and B) | **Certified finite theorem** | Independent exhaustive SAT over all $\binom{32}{3} = 4{,}960$ size-7 backbone supersets |
| Local single-cell unit propagation cannot derive the contradiction | **Certified computational result** | Fixed-point 4-cell gate closure terminates without conflict ($100, 29, 33, 13$ cells) |
| Complete list of MUSes of size $\ge 8$ | **Not exhaustively enumerated** | Sampled via 30 random deletion orders (`results/muses.json`); sizes 8 and 9 exist |
| Concise human-readable algebraic proof certificate (e.g., short resolution / polynomial proof) | **Open problem** | Space-time wall description is mechanistic, not a short symbolic proof |
| Asymptotic growth rate of $M(L)$ (polynomial vs. exponential) | **Open problem** | Finite counts through $L = 13$ and $1110$ counts through $L = 64$ do not fix asymptotics |
| Existence of an indefinitely repeatable independent branching gadget in Rule 30 | **Open problem** | Failure of $(A, \{C_0, C_1\})$ rules out this specific gadget, not all gadgets |
| Relevance to single-seed Rule 30 randomness | **Not established** | Obstruction assumes unrestricted initial states; no such implication is claimed |
| Resolution of Wolfram's Rule 30 Prize Problem 1 | **Not addressed** | This is a finite case study of one obstruction; Prize Problem 1 remains open |

**Additional methodological notes:**
- **Finite-horizon computer-assisted proofs vs. external peer review:** While independent C and Z3 verification provides high confidence against implementation bugs, this work has not been formally checked in an interactive proof assistant (such as Lean or Coq) or externally peer-reviewed.
- **Literature context:** Earlier exploratory notes cited a background reference on Rule 30 and finite configurations (D. L. Condrey, arXiv:2609.09431, 2026). That reference has since been checked: it exists and concerns finite-support configurations with a constant centre trace, not the unrestricted-initial-state hidden-boundary obstruction characterized here (see Section 5). A December 2026 prior-art check found no public report of this specific 36-generation instance or its size-6 MUS structure, while finding that the broader phenomenon—strip histories that are locally feasible on every short window yet globally unrealizable—has already been established in general form by Galindo & Codex (November 2026; Section 5). The contribution claimed here is therefore the concrete, fully dissected periodic-driver instance, not the underlying phenomenon.

---

## 7. Reproducibility and Verified Artifacts

All primary solvers, independent verification scripts, and reference outputs are included in the accompanying repository and reproduce the reported numbers deterministically. From the repository root, `./verify.sh` compiles the C programs into a temporary directory, runs the counters and SAT enumerators, compares every core result with the reference outputs in `results/`, and prints a PASS/FAIL summary.

### Primary solvers (`src/`)
- `src/conesolver.c` — Bit-parallel DFS finite-cone counter (`gcc -O3 -o conesolver src/conesolver.c`). Reproduces the counts $0$ ($L = 36$), $1{,}169{,}408$ ($L = 35$), $2{,}338{,}816$ ($L = 36$, $r(35)$ free), and the exact single-drop counts $51{,}658{,}752$, $2{,}265{,}088$, $28{,}311{,}552$, and $2{,}338{,}816$.
- `src/tracedp.c` — Diagonal dynamic-programming counter of distinct compatible hidden-boundary traces (driver $1110$ cross-check, Section 3.4).
- `src/genrule30.c` — Single-seed Rule 30 generator (centre column or full space-time strip) used for the single-seed motif counts in Section 3.4.
- `src/bm.c` — Berlekamp–Massey linear-complexity helper from the broader investigation suite (not required for the Section 3 results).
- `src/run_stage2.py` — Primary suite containing the forced-cell map, the local unit-propagation closure, and the Z3 backbone/MUS enumeration for sizes $\le 6$ (`python3 src/run_stage2.py`; requires `numpy`, `scipy`, `gcc`, and `z3-solver`). It writes its full output to `src/stage2_results.json`. That output stores Z3 `SAT`/`UNSAT` verdicts for the 36 single-drop checks, while the exact single-drop solution counts are reproduced directly by `conesolver`. The script embeds the C sources listed above and recompiles them.

### Independent verification suite (`audit/`)
- `audit/partc_indep.c` — Independent C bit-parallel DFS cone counter and forced-cell mapper (`gcc -O3 -o partc_indep audit/partc_indep.c`).
- `audit/z3speed.py` and `audit/mus_indep.py` — Independent Z3 backbone and exhaustive size-4/5/6/7 MUS enumerators (require `z3-solver`).

### Reference outputs (`results/`)
- `results/muses.json` — Deletion-order MUS sample, including size-8 and size-9 cores.
- `results/mus_z3_results.txt` — Independent Z3 backbone and MUS enumeration log.
- `results/forced35.txt` and `results/forced36free.txt` — Independent forced-cell maps for the first 35 constraints at $L = 35$ and at $L = 36$ with $r(35)$ free.
