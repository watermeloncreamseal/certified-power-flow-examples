# Where to go next

## Pinned long-term goal: applications

Use the extreme-real-solution networks in practice, mainly to test and improve power-flow solution algorithms:
- **Benchmark suite** for "find all solutions" methods (homotopy continuation, holomorphic embedding, Gröbner bases, interval methods, SDP-based multiple-solution methods). Every complex solution is real and certified, so a missed solution is unambiguous. The thin 20-region near a degenerate point is a deliberately hard case.
- **Stress tests** for continuation-based methods that claim to find all solutions. Molzahn et al. (2013) found a counterexample to such a claim, and these networks give systematic candidates.
- **Worst-case instances** for methods that locate low-voltage and unstable solutions in stability and voltage-collapse analysis.
- **Theory feeding algorithms.** The local models near degenerate points predict where solutions sit (θ* + √ε(Xv₁ + Yv₂)). That could give start systems or warm starts with far fewer paths.

## Open items from the work so far

- **No explicit ε₀** for the analytic family (only numerical: 20 real at every tested ε ≤ 0.003).
- **The upper bound of 20 is cited** (Bernstein + Chen–Mehta mixed volume), not recomputed here.
- **The two-scale lemma** behind the local models is not proved in general.
- **Zero injection: maximum 18 is open globally**, and the maximum of 14 near the degenerate point is only observed.
- **Novelty is based on a literature search** (December 2026), not on confirmation from experts.
- **Nothing has been independently reviewed.**

## 1. Zero injections: is the maximum 18?

With P = 0 the 8 flat solutions are always present and non-flat solutions pair up as ±θ. So the real count is 8 + 2a, where a ≤ 6 is the number of real pairs. Extensive search (about 600 optimisation runs plus about 50,000 random samples) never found a = 6.

**Prove it:** derive the sextic whose roots are the 6 non-flat X-values symbolically, and find a symmetric function of the roots whose sign is forced. The trig/hyperbolic/complex classification and the flat-index parity rule give extra structure.

**Or disprove it:** a certified 20 with P = 0 would also be new.

## 2. Analytic family: done (`docs/ANALYTIC_PROOF.md`); possible extensions

- **An explicit ε₀.** Replace "for sufficiently small ε" with an explicit ε₀ by bounding the remainder terms (Kantorovich- or Krawczyk-type estimates uniform in ε). Numerically ε₀ ≥ 0.003.
- **Describe the full region.** Find all (β, q) for which the three local models are 5-real. The two-scale lemma (cubic condition 0 < l₁l₂ < 4b³/27 plus small non-zero diagonals) could be proved in general.
- **Zero injection near the degenerate point.** Prove that the l = 0 local models never give more than 9 real critical points across the three crossings (observed maximum 14 in total).

## 3. Five buses and beyond: is C(2n−2, n−1) always attainable?

The degenerate-point mechanism is the natural route. For K5 with all b_ij = 1 and P = 0, the solutions with Σu_k = 0 form 2-dimensional families (five unit vectors summing to zero), not just circles. A local analysis at their singular strata, with a suitable injection scaling, might produce all 70.

For n = 5 the complex bound is 70. The same pipeline applies: a parameter homotopy with 70 paths, the total-defect objective with the degeneracy penalty, and starts near degenerate points such as equal-susceptance networks and cycle-like subnetworks. A certified 70 would suggest Baillieul and Byrnes' bound is always attainable, against the prevailing empirical belief. If that holds, the long-run goal is a general construction for all n.

## 4. Morse-index distributions (Baillieul–Byrnes Question 5.2)

Which index distributions (c0, c1, c2, c3) occur for n = 4? The 20-example realises (1, 4, 9, 6). Enumerate all distributions allowed by the symmetric Morse inequalities and search for each one with an index-targeting objective. A complete n = 4 classification looks within reach. Related: can a 4-bus network have multiple stable operating points together with many real solutions?

## 5. Variations of the model

*Done:* the 4-bus network with one line removed ("diamond", 16 complex solutions) can have all 16 real (`certificates/16_diamond_K4_minus_edge`). Other 4-bus topologies are trivial (pendant buses) or covered by Lindberg et al. (cycles).


- **Sparser topologies.** Baillieul and Byrnes give complex counts 6, 12 and 16 for K4 minus one or two edges (their Fig. 2). Can those counts be all real? This links to the topology-dependent bounds problem (Molzahn–Mehta–Niemerg).
- **Losses** (non-zero conductances). Baillieul (1984) argues that losses restrict real solutions. How many real solutions survive?
- **PQ buses, non-unit voltages, reactive power.** These give larger systems with different structure.
- **Robustness.** How large is the 20-region? What fraction of parameter space has 18 or more? This matters if extreme counts are to have engineering meaning.

## 6. Write-up and outreach

- A short note: "All twenty power-flow solutions of a four-bus network can be real", with the certified examples, the 18-at-zero-injection result, and the Example 2.10 correction.
- Contact the authors of the 2016 and 2020 papers (Molzahn, Hauenstein, Lindberg, Lesieutre). They may have related unpublished data or interest in n = 5.
- Archive the repository (for example on Zenodo) to get a DOI for the certificates.
