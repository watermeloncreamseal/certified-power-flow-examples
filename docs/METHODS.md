# Research process

This is a chronological account of how the results were found. It covers which method was used at each stage, what it showed, and how that changed the next step. Dead ends are included, because several of them shaped the final approach.

## 0. Choosing the problem

We started from a short list of open problems in power-systems mathematics. The 4-bus real-solution question was chosen because it is *finite*: three angles and nine parameters. A counterexample can be certified rigorously, and a proof is at least conceivable.

## 1. Reproduce the known result

**Method.** A real-solution counter in C (`src/lib/pf4.h`, `src/check.c`). It runs damped Newton from an n³ grid of starting points on the torus T³, keeps converged points with residual below 1e-9, and de-duplicates them modulo 2π.

**Result.** At the 2016 paper's parameters it finds exactly 16 real solutions (8 "flat" + 8 others) in about 27 ms.

**Effect.** Gave a trusted baseline. The paper turned out to prove ≤16 only when one susceptance is (near) zero, so the general conjecture was open.

## 2. First search: random sampling plus a "ghost" score

**Method.** Random parameters (normal and log-uniform magnitudes, random signs, with or without injections), then hill-climbing. The score rewarded near-misses: local minima of ‖f‖² that are not zeros signal a complex pair close to becoming real.

**Result.** The detector never fired with zero injections. In that case the equations are a gradient system (f = ∇E), and ‖∇E‖² has essentially no false local minima. The near-misses were invisible exactly where the high counts live.

**Effect.** We needed the *complex* solutions themselves, not just the real ones.

## 3. Build a fast complete solver

**Method.**
1. **Total-degree homotopy continuation** in C (`hc.h`), with variables x_k = e^{iθ_k} and y_k = 1/x_k. That gives 6 quadratic equations, 64 paths and the gamma trick. Validated against the Newton counter: 300/300 agreement, and all 20 solutions found in 299/300 cases. It was too slow, though (44 ms), because 44 paths diverge.
2. **Parameter homotopy** (`ph.h`): solve once at random complex parameters, then track only the 20 solutions along a straight line to each target. Validated 500/500, with all 20 tracked every time, in about 1.3 ms per solve.

**Effect.** Every non-real solution now has a measurable "defect": its distance from the real torus, max |log|x_k||. That gives a usable signal for "how close is this pair to becoming real".

## 4. Lexicographic climbing finds 18

**Method.** From many random restarts, hill-climb on the pair (number of real solutions R, defect of the nearest non-real solution), comparing first by R. One run kept injections at zero; the other let them vary.

**Result.** With zero injections, R = 18 appeared. With injections free, the maximum was 16.

**Verification, before believing it:**
- The independent Newton counter also gave 18. But the smallest Jacobian determinant was 7e-5: one pair sat next to a flat solution (a pitchfork bifurcation).
- A conditioning climb pushed the parameters away from the bifurcation while keeping 18, improving conditioning 50×.
- **Krawczyk interval certification** at 50 digits proved all 18 (`certify/certify.py`).
- A literature check found that Lindberg et al. (2020) had *seen* 18 numerically, without parameters or a certificate. So we reported "first explicit certified counterexample", not "first sighting".

## 5. Understanding the structure

**Method.** With zero injections, u_k = e^{iθ_k} satisfies (B − Λ)u = 0 for a real diagonal Λ. Non-flat solutions correspond to rank-2 points X_ij = cos(θ_i − θ_j) of the 4×4 elliptope. Each of the 6 non-flat solution pairs is one of three kinds:
- **trigonometric** (real; X is PSD),
- **hyperbolic** (θ = iφ plus π-shifts; X is real with signature (1,1)),
- **complex** (X is complex).

**Result.** In 3,000 random networks there were never more than 4 trigonometric pairs. At 18 solutions, the sixth pair is forced to be hyperbolic. A single hyperbolic pair can only turn trigonometric through a pitchfork at a flat solution. That explained why the 18-region hugs a bifurcation.

**Mistake.** We initially concluded that 20 "looks impossible". This overlooked a second route to 20: two hyperbolic pairs can merge into a complex pair, which can later land on the torus at a fold.

## 6. Targeted attempts at 20 (all failed)

- **Climb from the 18-examples** to shrink the hyperbolic pair's defect: it barely moved (2.69 → 2.34).
- **Perturbing degenerate points.** The all-equal network has curves of real solutions (Lindberg et al.). Random perturbations of it, and of equal-magnitude networks in every frustration class, gave at most 16.

## 7. Proof attempts

- **Morse identity on T³.** The signed count of critical points of E(θ) = −Σ b_ij cos(θ_i − θ_j) is χ(T³) = 0. Verified in 3,000/3,000 cases. It's exact, but by itself it can't forbid 20.
- **Degree at infinity of each hyperbolic sector**, Σ c_ij cosh(φ_i − φ_j). We hoped it depended only on sign patterns. It does for 46 of 64 patterns. A refinement using the signs of all 25 group-sum weights still fails in about 3% of cases. Critical points escape to infinity along curved walls, so the route needs a much finer analysis.
- **Descartes' rule on the sextic.** All six roots in the "real" interval forces alternating signs. So this route needs a symmetric function of the roots whose sign is forced, which is the real content of a proof.

Along the way, continued search output contained an 18 whose signs have no frustrated triangle. It is therefore equivalent to an all-positive (inductive) network. This corrected an earlier claim that the 18s required non-physical signs.

## 8. Reading Baillieul & Byrnes (1982)

- The "14" cited in the literature is the maximum within *one specific one-parameter family* (their Example 2.12), not a general bound. Our solver reproduces all four of its parameter regimes.
- Their tools are Morse theory (lower bounds and parity) and intersection theory (the complex count). Nothing in the paper bounds real solutions from above.
- Their Question 5.2 conjectures that every Morse-index distribution consistent with the symmetric Morse inequalities can be realised. For n = 4 that includes distributions summing to 20. **The authors expected 20 to be attainable.**
- Their Example 2.10 is wrong as printed (see README).
- **Parity rule.** Combining their Prop. 2.7 with χ(T³) = 0 gives a ≡ F_even (mod 2) and a ≥ |4 − F_even|, where a is the number of real non-flat pairs and F_even the number of flat solutions with even index. F_even ∈ {0, 8} would force 16 or 20, but it only took values 2–6 in 20,000 samples.

**Effect.** This changed the plan from "prove 20 is impossible" to "run one better-designed search for 20 first".

## 9. The search that found 20

**Method.**
- **Objective: total defect** D = Σ over all 20 solutions of the distance from the real torus. D = 0 exactly when all 20 are real. D is continuous through folds and pitchforks, so the optimiser can follow either route to 20.
- **Optimiser:** a (1+6) evolution strategy with step-size adaptation, 2,500 evaluations per restart, 250 restarts per run, one run with zero injections and one with injections free.
- **First run: a trap.** Some restarts minimised D by drifting to the degenerate all-equal point, where non-real solutions approach a curve of real ones without ever becoming isolated real solutions.
- **Fix:** a penalty when two solutions that are *not* fold partners (z and 1/z̄) come within 0.08 of each other (log coordinates). Genuine folds, where partners collide, stay unpenalised.

**Result.** One restart out of 250 with injections free reached D = 0: 20 real solutions. Zero injections still topped out at 18.

**Verification.**
- The Newton counter independently found 20.
- Krawczyk certified all 20.
- The signs are unfrustrated, so the gauge flip to all-positive lines was certified directly.
- Conditioning plateaus around 1.7e-6: a thin region near the degenerate point.
- Rounding to 4–5 significant figures still certifies 20. Rounding further drops it to 18.

## 10. From one example to a theorem

**Method.** Local analysis at the degenerate point b ≡ 1, P = 0:
- **The degenerate set.** Five isolated nondegenerate flat points, plus three straight-line circles that cross pairwise at three flat points (kernel dimension 2, transverse eigenvalue −3).
- **Scaling.** b = 1 + εβ, P = ε^{3/2}q, θ = θ* + √ε(Xv₁ + Yv₂) + ε^{3/2}Zw. Parity (both energies are even about flat points) makes the scaled equations regular at ε = 0. The leading-order equations are the critical points of an explicit two-variable model at each crossing.

**First checks.**
- The certified 20-example's three models had 5 + 5 + 5 real critical points, so it was in this regime all along.
- The models showed the mechanism: a cubic u(b − u)² = l₁l₂ with u = XY, plus two critical points escaping along the circles.
- They also showed why zero injection fails: the cubic degenerates, and the diagonal coefficients flip sign between the two crossings of each circle.

**A false start.** I first claimed the two escaping critical points are always real. Tabulating the model showed this needs the diagonal coefficients to be small relative to the linear terms. Small integer parameters never satisfy that, and a first hand design had diagonals 50× too large.

**Final design.** β = (B/2 + r, B/2 + s, B/2 + t, −B/2 + t, −B/2 + s, −B/2 + r) makes all cross terms equal to B, with diagonals equal to the differences of r, s and t. With B = 1, (r, s, t) = (0, 0.02, 0.01) and q = 0.15:
- each model has 5 real nondegenerate critical points, verified exactly (Sturm count, gcds and a resultant in rational arithmetic);
- both solvers confirm 20 real solutions for all ε ≤ 0.003;
- the predictions converge to the true solutions;
- members at ε = 10⁻³ and 3·10⁻³ are certified.

The local theory also reproduces the zero-injection statistics near the degenerate point (10/12/14 in ratio 1 : 3 : 1).

## Lessons

1. **Pick objectives that are continuous across bifurcations.** Lexicographic "count first" scores stall exactly where the count changes.
2. **Validate solvers against each other before trusting a count.** Use independent methods, then interval certification.
3. **Degenerate points both help and hurt.** They trap naive optimisers, but small perturbations of them are where extreme real counts live. That's the classic Sturmfels/Sottile principle for maximally real systems.
4. **Turn examples into mechanisms.** Analysing where the certified example sits relative to the degenerate set turned one numerical certificate into a theorem, and explained the role of the injections.
5. **Read the original source.** The secondary literature had turned a one-family example into a "bound of 14", and nobody had flagged that the originators expected the bound to be reached.
