# Programs

Build everything with `make`; binaries go in `bin/`. Parameter order is always `b12 b13 b14 b23 b24 b34 P2 P3 P4` (code: `b01 b02 b03 b12 b13 b23 P1 P2 P3`, bus 0 = slack).

## Core

| Program | Purpose | Usage |
|---|---|---|
| `check` | Count and list real solutions by damped Newton from an n³ grid | `bin/check <9 params> [grid=24]` |
| `certify/certify.py` | Rigorous Krawczyk certification | `python3 certify/certify.py certificates/<name>` |
| `lib/hc.h` | Total-degree homotopy (64 paths) | library |
| `lib/ph.h` | Parameter homotopy (20 paths); `ph_init`, `ph_solve` | library |

## Experiments (in the order they were used; see METHODS.md)

| Program | What it does | Example |
|---|---|---|
| `search` | Random sampling plus ghost-score hill-climb (step 2) | `bin/search 2000 0 1` |
| `hctest` | Validates total-degree homotopy against Newton counter | `bin/hctest` |
| `phtest` | Validates parameter homotopy against Newton counter | `bin/phtest` |
| `climb` | Lexicographic (count, nearest defect) climb; found the 18s | `bin/climb <seed> <restarts> <steps> <zeroP>` |
| `robust` | Conditioning climb keeping 18 real (zero injection) | `bin/robust <6 b's>` |
| `xstruct` | Classifies non-flat solutions as PSD / hyperbolic / complex X | `bin/xstruct` |
| `climb2` | Targeted climb from 18-examples (reads `starts18.txt` in cwd) | `bin/climb2 <zeroP> <steps>` |
| `perturb`, `perturb2` | Perturbations of equal-magnitude degenerate networks | `bin/perturb` |
| `xdeg` | Tests the torus Morse identity and the hyperbolic degree vs sign pattern | `bin/xdeg 3000` |
| `xdeg2` | Group-sum refinement and the Descartes test | `bin/xdeg2 20000` |
| `ex210` | Rechecks Baillieul–Byrnes Example 2.10 | `bin/ex210` |
| `opt20` | Total-defect minimisation with degeneracy penalty; found 20 | `bin/opt20 <seed> <zeroP> <restarts> <evals>` |
| `robust20` | Conditioning climb keeping 20 real | `bin/robust20 <9 params> <iters>` |
| `family` | Real counts along the analytic family b = 1 + εβ, P = ε^{3/2}q | `bin/family` |
| `p0near` | Real counts near the degenerate point with P = 0 | `bin/p0near` |

## Analytic scripts (`analytic/`, Python)

| Script | What it does |
|---|---|
| `derive.py` | Symbolic local models at the three crossings; Hessians at all flat points |
| `models.py` | Model coefficients as functions of (β, q); complex/real critical points via a quintic |
| `verify_models.py` | Exact rational verification (Sturm, gcds, resultant) for the theorem's parameters |
| `predict_and_certify.py` | Predicted vs actual solutions along the family; writes the family certificates |

The run that found 20 was `bin/opt20 22 0 250 2500` (restart 148). Its log is `results/search_logs/o20b_P.txt`. The parameter homotopy's random start system is seeded, but path tracking can differ slightly across compilers and CPUs. Reproduce from the logged parameters rather than relying on identical search trajectories.

## Search logs

| File | Run |
|---|---|
| `run0.txt`, `runP.txt` | `climb`, zero / free injections |
| `c2_0.txt`, `c2_P.txt` | `climb2` (partial; stopped) |
| `o20_0.txt`, `o20_P.txt` | `opt20` without degeneracy penalty (stopped early) |
| `o20b_0.txt`, `o20b_P.txt` | `opt20` with penalty; `o20b_P.txt` contains the 20 |
