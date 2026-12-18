# Benchmark: power-flow cases with certified complete solution sets

Seven small lossless networks whose real solutions are **all known and certified** (Krawczyk interval arithmetic, see `../certificates`). For the complete 4-bus cases with 20 solutions, these are all solutions of any kind. A solver that misses one has therefore failed unambiguously.

## Cases (`cases/`)

| Case | Buses | Lines | Certified real solutions | Notes |
|---|---|---|---|---|
| `pf4_all20_injections` | 4 | 6 | 20 (all 20 complex) | inductive lines, small injections |
| `pf4_family_eps1e-3` | 4 | 6 | 20 (all) | analytic family, near a degenerate point (hard) |
| `pf4_family_eps3e-3` | 4 | 6 | 20 (all) | analytic family |
| `pf4_18_zero_injection_inductive` | 4 | 6 | 18 of 20 | zero injection |
| `pf4_18_zero_injection_mixed` | 4 | 6 | 18 of 20 | zero injection, some negative (capacitive) lines |
| `pf4_diamond_all16` | 4 | 5 | 16 (all 16 complex) | one line removed |
| `pf5_46` | 5 | 10 | 46 of 70 | best known 5-bus count |

Each case comes in three files:
- `<name>.m`: a MATPOWER case (baseMVA 100);
- `<name>.json`: a pandapower network (`pandapower.from_json`);
- `<name>_solutions.csv`: the certified angles in degrees, buses 2..n, with bus 1 the slack at 0.

**Model.** A line with susceptance b becomes a branch with r = 0, x = 1/b p.u., no charging. Bus 1 is the slack. All other buses are PV with |V| = 1, P_gen = 100·P MW and unbounded Q. `build_cases.py` regenerates everything from the certificates. It also checks that pandapower, started at each certified solution, stays there: drift is at most 9e-16 rad in every case.

## Newton–Raphson stress test (`stress_nr.py`, pandapower 3.5.6)

Each case was run from a flat start, a DC start, and 1,000 random starting angles. A converged run is matched to the nearest certified solution within min(1e-3, 0.4 × the minimum solution spacing) rad. The solver stops at a residual of about 1e-8, so ill-conditioned solutions are located only to about 1e-4 rad.

| Case | Converged | Found / certified | Random starts until all found | Hits on rarest solution | Converged runs on stable solutions | Flat start reaches |
|---|---|---|---|---|---|---|
| pf4_all20_injections | 100% | 20/20 | 164 | 5 | 9.5% | the stable solution |
| pf4_family_eps1e-3 | 99.4% | 20/20 | 455 | 3 | 10.1% | the stable solution |
| pf4_family_eps3e-3 | 99.9% | 20/20 | 309 | 2 | 9.7% | the stable solution |
| pf4_18_zero_injection_inductive | 100% | 18/18 | 172 | 4 | 12.3% | the stable solution |
| pf4_18_zero_injection_mixed | 100% | 18/18 | 101 | 16 | 13.5% | an unstable solution (index 1) |
| pf4_diamond_all16 | 100% | 16/16 | 44 | 29 | 11.4% | an unstable solution (index 2) |
| pf5_46 | 99.9% | 46/46 | 822 | 1 | 6.7% | an unstable solution (index 3) |

What the table shows:
- **No converged run ever landed outside the certified sets** (7,000 runs).
- **Basins are very uneven.** The rarest solutions are reached by 0.1–0.5% of random starts, so random-restart Newton–Raphson needs hundreds of starts to find everything. Without a certificate there is no way to know when to stop.
- **The flat start can land on an unstable solution.** With negative (capacitive) lines, the flat start converges to an unstable operating point (Morse index 1–3) without warning.

## Warm starts from the local models (`results/model_warm_starts.json`)

For the analytic-family cases, the local models of `docs/ANALYTIC_PROOF.md` predict every solution: the 5 isolated points plus θ* + √ε(Xv₁ + Yv₂) at each crossing. Newton–Raphson started from those **20 predictions found all 20 solutions in exactly 20 runs**, at both ε = 1e-3 and 3e-3. Random restarts needed 455 and 309 runs.

## Software issues found

- **pandapower Iwamoto crash.** `algorithm="iwamoto_nr"` crashes from random starting angles on these lossless all-PV cases with `IndexError` in `pandapower/pf/iwamoto_multiplier.py` (`roots([g3, g2, g1, g0])[2]`). The cubic whose roots set the step size loses its leading coefficients, so NumPy returns fewer than three roots. Flat and DC starts sometimes work. This deserves an upstream bug report after we confirm the exact cause.
- **Unclear error for unsupported option.** `fdbx` and `gs` do not accept per-bus starting angles (`init_va_degree` arrays) and fail with an unrelated `ValueError` rather than a clear "unsupported" message.

## Reproduce

```bash
pip install pandapower
python3 benchmark/build_cases.py                           # writes cases/ and validates them
python3 benchmark/stress_nr.py nr 1000 benchmark/results/nr.json
```
