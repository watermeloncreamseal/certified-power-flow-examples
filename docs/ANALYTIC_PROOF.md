# An analytic family with all 20 solutions real (proposed, unreviewed)

> **Status.** This proof was written by an AI model (Claude, Anthropic) and has been checked numerically at every step, with its finite checks done in exact arithmetic. It has **not** been reviewed by a human expert or checked in a proof assistant. See "Not yet done" at the end.

This note proves that a one-parameter family of lossless 4-bus networks has 20 distinct real power-flow solutions for every sufficiently small parameter value. Since the number of isolated complex solutions is at most 20, *all* of them are real. The certified example in `certificates/20_positive_injections` belongs to the same asymptotic regime: its local models below each have 5 real critical points.

Notation follows the code. Bus 0 is the slack (θ₀ = 0), and the unknowns are θ = (θ₁, θ₂, θ₃) ∈ T³. In the paper's labels, bus k here is bus k+1. The equations are f(θ) = ∇E(θ) = 0 with

```
E(θ) = − Σ_{i<j} b_ij cos(θ_i − θ_j) − Σ_{i=1}^{3} P_i θ_i .
```

## Theorem

Let

```
β = (β01, β02, β03, β12, β13, β23) = (1/2, 13/25, 51/100, −49/100, −12/25, −1/2),
q = (q1, q2, q3) = (3/20, 3/20, 3/20),
```

and for ε > 0 put b_ij = 1 + ε β_ij and P_i = ε^{3/2} q_i.

**Then there is ε₀ > 0 such that for every 0 < ε < ε₀ the power-flow equations have 20 distinct, nondegenerate real solutions.** All isolated complex solutions are therefore real.

All b_ij are positive (inductive lines) and the injections are small. In the paper's labels: b12 = 1 + ε/2, b13 = 1 + 13ε/25, b14 = 1 + 51ε/100, b23 = 1 − 49ε/100, b24 = 1 − 12ε/25, b34 = 1 − ε/2, and P2 = P3 = P4 = (3/20) ε^{3/2}.

Numerically, ε₀ ≥ 0.003: both solvers find 20 for ε ∈ {3·10⁻³, …, 10⁻⁴}. The members ε = 10⁻³ and ε = 3·10⁻³ are certified by interval arithmetic (`certificates/20_family_eps_1e-3`, `20_family_eps_3e-3`).

The proof gives a more general statement (Theorem′ below). It holds for **any** (β, q) for which the three local models M_A, M_B, M_C each have five real nondegenerate critical points.

## Step 1: the degenerate point b ≡ 1, P = 0

Write u_k = e^{iθ_k} and S = Σ_k u_k. Since Σ_j sin(θ_i − θ_j) = Im(u_i S̄), the equations say u_i S̄ ∈ ℝ for every i.

- **If S ≠ 0**, every u_i is a real multiple of S, so θ is *flat* (all θ_i ∈ {0, π}). For a flat point with signs σ_i = cos θ_i (σ₀ = 1) we need Σσ_i ≠ 0. That leaves 5 flat points: (0,0,0), (π,π,π) and the three points with one π.
- **If S = 0**, four unit vectors sum to zero, so they form two antipodal pairs. (If u₀ + u₁ = 0 this is immediate. Otherwise {u₀, u₁} and {−u₂, −u₃} are the two unit vectors with the same non-zero sum, hence equal as sets.) With θ₀ = 0 this gives three circles, one for each partner k of bus 0:

```
C1 = {(π, φ, φ+π)},   C2 = {(φ, π, φ+π)},   C3 = {(φ, φ+π, π)},     φ ∈ ℝ/2πℤ.
```

They are straight lines in θ-coordinates, with directions v⁽¹⁾ = (0,1,1), v⁽²⁾ = (1,0,1) and v⁽³⁾ = (1,1,0). Each pair of circles meets in exactly one point, which is one of the flat points with two π's:

| crossing | θ* | circles |
|---|---|---|
| A | (π, 0, π) | C1, C3 |
| B | (π, π, 0) | C1, C2 |
| C | (0, π, π) | C2, C3 |

**Hessians (exact, `analytic/derive.py`):**
- At the 5 isolated flat points the eigenvalues are {1,4,4}, {−1,2,2} and {(−3±√17)/2, 2} (three times). None is zero, so all 5 are nondegenerate.
- At each crossing the eigenvalues are {−3, 0, 0}. The kernel is spanned by the two circle directions, and λ = −3 belongs to an eigenvector w orthogonal to the kernel.

## Step 2: the 5 isolated flat points persist

f depends analytically on (θ, b, P), and the five flat points are nondegenerate zeros at (b, P) = (1, 0). By the implicit function theorem each continues to a unique nondegenerate real zero for (b, P) near (1, 0). That holds in particular along the family, for small ε.

## Step 3: the local model at a crossing

Fix a crossing θ* with circle directions v₁, v₂ (in the order of the table) and transverse eigenvector w. Set s = √ε, so that b = 1 + s²β and P = s³q. Introduce scaled coordinates (X, Y, Z):

```
θ = θ* + s (X v₁ + Y v₂) + s³ Z w.
```

**Parity.** At a flat point θ_i* − θ_j* ∈ {0, π}, so cos(θ_i* − θ_j* + h) = σ_iσ_j cos h. Both E₀ = −Σ cos(θ_i − θ_j) and E₁ = −Σ β_ij cos(θ_i − θ_j) are therefore *even* about θ*, and their gradients are odd. Write h = s(Xv₁ + Yv₂) + s³Zw. Then:

- ∇E₀(θ* + h) = H₀h + T₃(h) + O(|h|⁵), where T₃ = ∇E₀⁽⁴⁾ is the gradient of the quartic Taylor term;
- v·H₀h = 0 for v ∈ ker H₀, and w·H₀h = λ s³ Z (taking |w| = 1);
- T₃(h) = s³ T₃(Xv₁ + Yv₂) + O(s⁵);
- ε∇E₁(θ* + h) = s³ H₁(Xv₁ + Yv₂) + O(s⁵), where H₁ is the Hessian of E₁ at θ*;
- the injection term contributes −s³ q.

Hence G(X, Y, Z, s) := s⁻³ (v₁·f, v₂·f, w·f) extends real-analytically to s = 0, with

```
G(X, Y, Z, 0) = ( ∂_X M, ∂_Y M, λZ + r(X, Y) ),
M(X, Y) = E₀⁽⁴⁾(Xv₁ + Yv₂) + E₁⁽²⁾(Xv₁ + Yv₂) − q·(Xv₁ + Yv₂).
```

Here r is a polynomial whose form doesn't matter. The quartic E₀⁽⁴⁾ vanishes, with its gradient, along both axes, because the circles are critical lines. A direct computation gives **E₀⁽⁴⁾ = −½X²Y²** at every crossing. Writing d = β, the explicit models (`analytic/derive.py`) are

```
M(X,Y) = −½ X²Y² + a X² + b XY + c Y² − l₁ X − l₂ Y,

      a                        b           c                          (l₁, l₂)
A:  ½(d02−d03−d12+d13)       d02−d13     ½(−d01+d02+d13−d23)        (q2+q3, q1+q2)
B:  ½(−d02+d03+d12−d13)      d03−d12     ½(−d01+d03+d12−d23)        (q2+q3, q1+q3)
C:  ½(d01−d03−d12+d23)       d01−d23     ½(d01−d02−d13+d23)         (q1+q3, q1+q2)
```

**Persistence.** Let (X₀, Y₀) be a nondegenerate critical point of M, and set Z₀ = −r(X₀, Y₀)/λ. The Jacobian of G(·, 0) at (X₀, Y₀, Z₀) is block lower-triangular with diagonal blocks Hess M(X₀, Y₀) and λ = −3, so it is invertible. By the implicit function theorem there is a real-analytic branch (X(s), Y(s), Z(s)) of zeros of G for |s| < s₀. It gives zeros

```
θ(s) = θ* + s(X(s)v₁ + Y(s)v₂) + s³Z(s)w
```

of f with b = 1 + s²β and P = s³q. Each is nondegenerate for s ≠ 0, because D_{(X,Y,Z)}G = s⁻³ · B · D_θf · diag(s, s, s³), where B is the invertible matrix with rows v₁, v₂, w.

## Step 4: the explicit parameters

For the β, q of the theorem, `analytic/verify_models.py` checks in **exact rational arithmetic** that each of M_A, M_B, M_C has exactly five distinct real critical points, all nondegenerate. The method:

1. Eliminate x through x = (l₁ − b y)/(2a − y²).
2. The y-coordinates are then the roots of a quintic R. A Sturm count shows R has 5 distinct real roots.
3. gcd(R, 2a − y²) = 1 and gcd(2a − y², l₁ − by) = 1, so the elimination misses no critical point.
4. Resultant(R, Hess) ≠ 0, so every critical point is nondegenerate.

The 15 critical points (two of each five lie far out, near (±15, ±0.07) or (0.07–0.14, ±7.4 to ±15)):

| crossing | (a, b, c), (l₁, l₂) | critical points (X, Y) |
|---|---|---|
| A | (1/100, 1, 1/50), (3/10, 3/10) | (−1.173, −1.103), (14.935, 0.066), (0.321, 0.328), (0.787, 0.840), (0.130, 7.369) |
| B | (−1/100, 1, 1/100), (3/10, 3/10) | (−1.213, −1.042), (−14.931, −0.068), (0.331, 0.346), (0.747, 0.831), (0.066, 14.934) |
| C | (−1/100, 1, −1/50), (3/10, 3/10) | (−0.141, −7.357), (−1.061, −1.168), (−14.932, −0.068), (0.360, 0.352), (0.775, 0.742) |

## Step 5: counting

For 0 < s < min(s₀ over all branches), Steps 2–4 give 5 + 3 × 5 = 20 real nondegenerate zeros. They are pairwise distinct for small s:
- the branches from different crossings and from the isolated flat points have distinct limits at s = 0;
- within one crossing, (θ(s) − θ*)/s → X₀v₁ + Y₀v₂, which are distinct.

**Upper bound.** In x_k = e^{iθ_k} ∈ ℂ*, the equations become the Laurent system Σ_j b_ij (x_i/x_j − x_j/x_i) = 2i P_i. By Bernstein's theorem its number of isolated solutions in (ℂ*)³ is at most the mixed volume of its Newton polytopes. For the complete 4-node network that mixed volume is C(6,3) = 20 (Baillieul & Byrnes 1982, Thm 4.1; Chen & Mehta, adjacency-polytope bound). Every nondegenerate real solution is an isolated solution on the unit torus. Hence the system has exactly 20 isolated complex solutions, all real. ∎

**Theorem′ (general form).** If (β, q) is such that each of M_A, M_B, M_C has five real nondegenerate critical points, then b = 1 + εβ, P = ε^{3/2}q has 20 real solutions for all small ε > 0. The proof is identical.

## Why this works, and why injections are needed

- **Mechanism.** Ignore the small diagonal terms (a = c = 0) and normalise b = 1. Substituting u = XY turns the critical equations into X(1 − u) = l₂, Y(1 − u) = l₁, so u solves the **cubic u(1 − u)² = l₁l₂**. It has three simple real roots iff 0 < l₁l₂ < 4/27. Small non-zero diagonals add two more critical points, which escape along the two circles to X ≈ l₁/(2a) and Y ≈ l₂/(2c). These are real for *either* sign of a and c. That's 3 + 2 = 5 real critical points per crossing. Equivalently, along each circle the reduced equation (a sin φ = injection sum) has two roots, near the two crossings on that circle.
- **Zero injection.** With P = 0 the cubic degenerates (u(1 − u)² = 0). The local models with l = 0 then give totals 10, 12 or 14 in ratio ≈ 1 : 3 : 1, and the full equations near the degenerate point give the same distribution (21 : 59 : 20 % in 3,000 samples). So near the degenerate point, zero injection gives at most 14. A related sign obstruction: each circle's diagonal coefficient appears with opposite signs at its two crossings.
- **Other injection scalings.** If P ≪ ε^{3/2}, the injections vanish from the local models (back to the P = 0 case). If P ≫ ε^{3/2}, the linear terms dominate and each crossing behaves like X²Y² + linear, which has only one real critical point. **The scaling P ∝ ε^{3/2} is exactly the balance at which all 20 can be real.** The certified example is consistent with this: with deviations about 0.04 and injections about 0.004, its three local models have 5, 5 and 5 real critical points (`analytic/models.py`).

## Reproduce

```bash
python3 analytic/derive.py              # degenerate set, Hessians, symbolic local models
python3 analytic/verify_models.py       # exact verification of Step 4
make && ./bin/family                    # counts along the family (homotopy and Newton grid)
python3 analytic/predict_and_certify.py # predicted vs actual solutions; writes certificate folders
./scripts/verify_all.sh                 # includes the certified family members
```

`predict_and_certify.py` also shows the predicted positions θ* + √ε(Xv₁ + Yv₂) converging to the true solutions. The maximum error drops from 1.9·10⁻² at ε = 10⁻³ to 1.7·10⁻⁵ at ε = 10⁻⁵, which is a relative error of 0.5% of the √ε scale.

## Not yet done

- **No explicit ε₀.** The theorem holds "for sufficiently small ε". Numerically 20 real solutions were found at every tested ε ≤ 0.003, and two members are certified, but no bound on ε₀ has been proved. That would need explicit estimates of the remainder terms in Step 3.
- **The upper bound of 20 is cited, not recomputed.** It relies on Bernstein's theorem with the mixed volume C(6,3) = 20, as computed by Chen and Mehta (adjacency polytope).
- **The "mechanism" is not a lemma.** The two-scale picture (the cubic u(1−u)² = l₁l₂ plus two escaping critical points) is supported numerically but not proved in general. The theorem only uses the exact check for one explicit (β, q).
- **The zero-injection statement is numerical.** "At most 14 near the degenerate point with P = 0" is an observation (local models and full equations agree), not a proof.
- **Not independently reviewed.** The proof has been checked numerically at every step, but nobody else has checked it.
