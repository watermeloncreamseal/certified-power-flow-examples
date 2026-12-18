# Certified examples: real solutions of small lossless power-flow networks
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25388106.svg)](https://doi.org/10.5281/zenodo.25388106)

Certified computational examples about how many **real solutions** the lossless power-flow equations can have on small, fully connected networks, together with the code that found and checked them.

> **Status.** This is an AI-assisted exploratory project. It has **not been peer reviewed**, and the claims below have not been checked by an independent expert. The numerical examples come with certificates that anyone can re-run in under a second; please treat everything else as provisional. Corrections are very welcome (open an issue).

## What is here

- **A 4-bus network whose 20 power-flow solutions are all real** (`certificates/20_positive_injections`). 20 is the maximum possible number of complex solutions for this network (Baillieul and Byrnes, 1982), so every solution is real. As far as we could find, no such example had been published; Baillieul and Byrnes asked whether one exists (their Question 5.1), and Lindberg et al. (2020) listed the question as open.
- **4-bus networks with zero power injections and 18 real solutions** (`certificates/18_positive`, `certificates/18_mixed_signs`). Molzahn, Niemerg, Mehta and Hauenstein (2016) conjectured at most 16 in this setting. Lindberg et al. (2020) mention observing 18 numerically, without parameters.
- **A 4-bus network with one line removed whose 16 solutions are all real** (`certificates/16_diamond_K4_minus_edge`).
- **A proposed analytic family** with 20 real solutions for all sufficiently small values of a parameter, with a written proof ([`docs/ANALYTIC_PROOF.md`](docs/ANALYTIC_PROOF.md)). The proof's finite checks are done in exact arithmetic, but the argument itself has not been reviewed by a person.
- **A small benchmark** for power-flow solvers built from these networks ([`benchmark/`](benchmark/README.md)), and a 5-bus example with 46 of 70 solutions real ([`five_bus/`](five_bus/README.md)).

## How this was made

The research, code and writing in this repository were produced by **Claude, an AI model made by Anthropic**, in an extended conversation with the repository owner, who chose the problem, asked the questions and directed the work. The owner is a student, not a specialist in this area.

What that means for trusting the results:
- **Certificates.** Each numerical example has a Krawczyk interval-arithmetic certificate (`certify/certify.py`). These are mathematical proofs that the listed solutions exist and are distinct, and they don't depend on trusting the AI or the search code: re-run them with `./scripts/verify_all.sh`.
- **Proof.** The analytic proof's exact checks can be re-run (`analytic/verify_models.py`), but the reasoning connecting them has only been checked numerically, not by an expert or a proof assistant.
- **Literature.** Novelty statements come from a literature search done in December 2026 and may be incomplete.

[`docs/METHODS.md`](docs/METHODS.md) describes the process step by step, including dead ends and mistakes that were caught and corrected.

## The problem

Take a lossless network of four buses, all PV buses with unit voltage magnitude, every pair connected by a line. Use bus 1 as the slack (θ₁ = 0). The steady-state (power-flow) equations are

```
P_i = Σ_{j≠i} b_ij sin(θ_i − θ_j),     i = 2, 3, 4
```

Here b_ij are the line susceptances and P_i the active power injections. These are also the equilibrium equations of the swing equations and of the Kuramoto oscillator model with general coupling.

Only **real** solutions θ ∈ T³ are physical operating points. Writing x_k = e^{iθ_k} turns the system into polynomial equations. For generic parameters it has exactly **20 complex solutions** (Baillieul & Byrnes 1982, Thm 4.1; C(2n−2, n−1) for n buses). The natural questions are how many of these can be real, and whether all 20 can be.

| Year | Who | Status |
|---|---|---|
| 1982 | Baillieul & Byrnes | Complex bound 20; *open question* whether all can be real (Question 5.1) |
| 2016 | Molzahn, Niemerg, Mehta, Hauenstein | Example with 16; *conjecture*: at most 16 real |
| 2020 | Lindberg, Zachariah, Boston, Lesieutre | Observed 18 numerically (no parameters, uncertified); "open whether the bound is tight for any n ≥ 4" |
| this repository | | Certified 18 with zero injection; certified 20 (all real); a proposed analytic family (unreviewed) |

## The examples

Parameters use the paper convention: bus 1 is the slack, parameter order `b12 b13 b14 b23 b24 b34 | P2 P3 P4`, and all values are exact decimals.

| Certificate | b12 | b13 | b14 | b23 | b24 | b34 | P2 | P3 | P4 | Real solutions | Morse indices (0,1,2,3) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `20_positive_injections` | 1.0609 | 1.0233 | 1.0195 | 0.9803 | 0.9783 | 0.9377 | 0.0041 | 0.00155 | 0.00019 | **20 / 20** | (1, 4, 9, 6) |
| `20_family_eps_1e-3` | 1.0005 | 1.00052 | 1.00051 | 0.99951 | 0.99952 | 0.9995 | 4.743e-6 | 4.743e-6 | 4.743e-6 | **20 / 20** | member of the analytic family |
| `16_diamond_K4_minus_edge` | −1.53691405 | −1.53282174 | 0.772864226 | 1.37647724 | −0.780922743 | 0 (no line) | 0.157692837 | 0.05388344 | 0.0028489205 | **16 / 16** | 4-bus network with one line removed: all solutions real |
| `18_positive` | 0.777616405 | 0.114595488 | 0.716203034 | 1.93681258 | 1.15274052 | 1.30203197 | 0 | 0 | 0 | **18 / 20** | (1, 7, 8, 2) |
| `18_mixed_signs` | −1.394369 | 1.454769 | 0.939567 | −1.203718 | 0.168509 | 0.839067 | 0 | 0 | 0 | **18 / 20** | (1, 7, 8, 2) |

Each example has exactly one stable operating point (Morse index 0).

Some properties of the 20-solution example are worth knowing:
- **It's fragile.** It lives in a thin region of parameter space next to the degenerate point where all b_ij are equal and P = 0, where the solution set contains curves. Rounding further (b23 = 0.980) gives 18. Setting P = 0 gives 12.
- **The injections are essential.** With zero injections, no search found more than 18. Whether 20 is possible with P = 0 is open.

## The proposed analytic family

Let β = (β12, β13, β14, β23, β24, β34) = (1/2, 13/25, 51/100, −49/100, −12/25, −1/2) and q = (q2, q3, q4) = (3/20, 3/20, 3/20). Put b_ij = 1 + εβ_ij and P_i = ε^{3/2} q_i. The claim is that there is ε₀ > 0 such that for all 0 < ε < ε₀ the network has **20 distinct nondegenerate real solutions**, so all of its solutions are real. The proof below has not been reviewed.

Outline of the proof:
- At b ≡ 1, P = 0 the solution set is 5 isolated nondegenerate flat points plus three circles. The circles cross pairwise at three further flat points.
- After the scaling θ = θ* + √ε(Xv₁ + Yv₂), the equations near each crossing reduce to the critical points of an explicit model M = −½X²Y² + aX² + bXY + cY² − l₁X − l₂Y.
- For the chosen parameters, each of the three models has 5 real nondegenerate critical points. This is verified exactly in rational arithmetic.
- The implicit function theorem gives 5 + 3·5 = 20 real solutions.

Numerically ε₀ ≥ 0.003, and members at ε = 10⁻³ and 3·10⁻³ are certified. Full proof: [`docs/ANALYTIC_PROOF.md`](docs/ANALYTIC_PROOF.md).

## Benchmark for power-flow solvers

`benchmark/` packages the certified networks as MATPOWER and pandapower cases with their complete certified solution sets.

| Finding | Detail |
|---|---|
| Random-restart Newton–Raphson needs 44 to 822 starts to find every solution | The rarest solutions are hit by only 0.1–0.5% of starts |
| The flat start can converge to an unstable solution | Happens in networks with capacitive lines, with no warning |
| Starting from the local-model predictions finds all 20 solutions in 20 runs | The analytic family needs 309–455 random starts for the same result |
| pandapower's Iwamoto solver crashes on these cases | An `IndexError` in its step-size routine |

See [`benchmark/README.md`](benchmark/README.md).

## Verifying

Requirements: Python 3 with `mpmath` (plus `sympy` and `numpy` for the analytic scripts), and `gcc` and `make` for the C tools.

```bash
pip install -r requirements.txt
./scripts/verify_all.sh          # re-runs every certificate
make                             # builds the C solvers into bin/
./bin/check 1.0609 1.0233 1.0195 0.9803 0.9783 0.9377 0.0041 0.00155 0.00019 40
```

**What the certificate proves.** `certify/certify.py` reads the parameters as exact decimals and encloses them in intervals. For each approximate solution m it runs a **Krawczyk interval-Newton test** at 50 significant digits:

```
K(X) = m − Y f(m) + (I − Y J(X))(X − m),   X = m ± r,   Y ≈ J(m)⁻¹
```

If K(X) ⊂ int X, the box X contains exactly one solution. The script then checks that the boxes are pairwise disjoint on the torus. "k CERTIFIED boxes, disjoint" is therefore a proof of at least k distinct real solutions. For the 20-solution example, the upper bound of 20 makes this exact.

**Certifying new parameters:**

```bash
./scripts/make_certificate.sh my_example b12 b13 b14 b23 b24 b34 P2 P3 P4
```

## Repository layout

```
certify/certify.py          rigorous Krawczyk certification (Python + mpmath)
certificates/<name>/        params.txt, approx_solutions.txt, certificate_output.txt
src/check.c                 real-solution counter: damped Newton from a grid on T^3
src/lib/pf4.h               model, Jacobian, Newton-grid counter
src/lib/hc.h                total-degree homotopy continuation (64 paths) in C
src/lib/ph.h                parameter homotopy (20 paths) — the main fast solver
src/experiments/            every search/analysis program used (see docs/EXPERIMENTS.md)
benchmark/                  MATPOWER/pandapower test cases, Newton–Raphson stress test, warm-start test
analytic/                   symbolic derivation, exact model verification, predictions (analytic proof)
results/search_logs/        raw output of the main searches
docs/ANALYTIC_PROOF.md      theorem and proof: an explicit family with 20 real solutions for all small eps
docs/METHODS.md             the research process, step by step, and how each result changed it
docs/NEXT_STEPS.md          open questions and directions
docs/EXPERIMENTS.md         what each program does and how to run it
```

## Notes and caveats

- **Novelty.** A literature search (December 2026) found no published 4-bus example with 20 real solutions, nor a certified one with 18. If you know of one, please open an issue.
- **Index conventions.** The code uses 0-based buses with bus 0 as the slack. That's the same parameter order as above: `b01 b02 b03 b12 b13 b23` corresponds to `b12 b13 b14 b23 b24 b34`.
- **Gauge equivalence.** Flipping θ_k → θ_k + π multiplies the signs of all lines at bus k. It maps solutions one-to-one and leaves the injections unchanged. A network whose sign pattern has no "frustrated" triangle (one with an odd number of negative lines) is therefore equivalent to an all-positive one. That's how the positive examples were obtained from the search output.
- **A possible error in the 1982 paper.** Its Example 2.10 appears to state Morse indices for the 8 "flat" solutions that disagree with direct computation. We get (1, 4, 2, 1) for both signs of ε, and our solvers find 10 real solutions, not "14 or 18" (`src/experiments/ex210.c`).

## References

- J. Baillieul, C. I. Byrnes, *Geometric critical point analysis of lossless power system models*, IEEE Trans. Circuits Syst. 29(11):724–737, 1982. doi:10.1109/TCS.1982.1085093
- D. K. Molzahn, M. Niemerg, D. Mehta, J. D. Hauenstein, *Investigating the maximum number of real solutions to the power flow equations: analysis of lossless four-bus systems*, arXiv:1603.05908, 2016.
- J. Lindberg, A. Zachariah, N. Boston, B. Lesieutre, *The distribution of the number of real solutions to the power flow equations*, arXiv:2010.03069, 2020.
- O. Coss, J. D. Hauenstein, H. Hong, D. K. Molzahn, *Locating and counting equilibria of the Kuramoto model with rank-one coupling*, arXiv:1705.06568, 2017.

## License and citation

MIT (see `LICENSE`). If you use these examples, please cite the repository (see `CITATION.cff`) and the original papers above.
