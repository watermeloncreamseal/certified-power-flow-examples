# Five buses (work in progress)

Complete 5-bus lossless network. Generic complex solution count C(8,4) = 70.
**Question:** can all 70 be real?

**Best so far: 46 real solutions**, certified (`certificates/46_real`; run `python3 certify_n.py certificates/46_real`).
For comparison, Lindberg et al. (2020) report at most 22 + 16 = 38 for zero injection.

| Approach | Best |
|---|---|
| Random networks | 32 |
| Near equal susceptances (pentagon-surface regime, P ~ eps) | 36 |
| Certified 4-bus 20-network + weakly attached 5th bus | 40 |
| Near rank-one b = w w^T, w = (1,1,1,1,2), P ~ eps^{3/2}, optimised | 46 |
| Global total-defect optimisation (with degeneracy penalty) | 46 |

## Sparse 5-bus networks (stepping stones)

| Network | Complex solutions | Best real found |
|---|---|---|
| K5 minus one line | 62 | 42 |
| K5 minus two lines at one bus | 52 | 44 |
| K5 with a pendant bus | 40 | 40 (trivial: 4-bus 20 × 2) |

For comparison, the 4-bus network minus one line reaches 16/16 easily.

## Structure found

- **Equal susceptances, P = 0.** 16 isolated nondegenerate flat points, plus the smooth genus-4 surface Σ u_k = 0 (pentagon space). It is the global maximum of E0 = (5 − |S|²)/2 and is normally nondegenerate. For b = 1 + εβ, P = εq, the real solutions are the 16 flats plus the real zeros of a 1-form on the surface (54 complex). Rank-one directions of β are constant on the surface, which leaves about 8 effective parameters. Observed: 14 to 20 real zeros.
- **Rank-one b = w w^T, w = (1,1,1,1,2).** 12 isolated flats, plus a weighted-pentagon surface with 4 cone points where the weights balance. Near the degenerate point, the 70 split as 12 (flats) + 4 × 7 (cones) + 30 (smooth part). The best case has 12 + 4 × 5 + 14 = 46. **The bottleneck is the smooth part:** 30 critical points of a low-complexity function on the surface.

## Code

`src/pfn.h` holds the generic n-bus Newton-grid counter and the parameter homotopy (NB = 5: 256-path start, 70 tracked paths, about 9 ms per solve). `certify_n.py` is the n-bus Krawczyk certifier. The other programs are the experiments above. Build any of them with `gcc -O3 -march=native -o X src/X.c -lm`.

## Why textbook patchworking doesn't apply directly (literature review, Dec 2026)

Viro/Sturmfels patchworking with regular unimodular triangulations of the symmetric edge (adjacency) polytope is the standard way to build all-real sparse systems. The toric deformations of Chen and Davis apply exactly this to Kuramoto/power-flow equations. But patchworking produces solutions in (ℝ*)ⁿ, while physical solutions lie on the unit torus |x_k| = 1. In a toric degeneration, solutions run off to |x| ~ t^w, away from the torus, except those whose tropical point is the origin. In our equations, real-coordinate solutions are the hyperbolic ones (θ = iφ). The analogue for the torus is to degenerate at the origin and resolve it with local models, which is the method that worked for 4 buses. For 5 buses this calls for a degenerate network whose degenerate set is made of curves. Rank-one networks always give (n−3)-dimensional surfaces.
