# Arithmetic ablation for two-bank retrieval

**The combined test excluded 55 of 280 wrapped settings.** This measures a change in admissibility decisions under a specific mathematical model. No network calls or hardware timings enter this count. In the separate unwrapped control, enabling modular logic changed **0 of 56** decisions.

Run `python -B ablate_arithmetic.py` from this folder. The script needs only Python's standard library. It recreates [1,344 rows of decisions](results/arithmetic_ablation.csv), one per setting and arm. The fixed grid is a deterministic sensitivity study. The counts have no sampling interpretation.

The wrapped sweep uses the one-copy bound, equation (14.6) in [Feng §14.4](https://arxiv.org/html/2612.21913v1#S14.SS4). Stronger tests can change the count. The [new fixed-point experiment](SCREENING.md) compares it with two applicable conventional rank bounds on separate settings.

## What changed

| Full-table target | Settings | Off | Geometry | Arithmetic | Joint |
|---|---:|---:|---:|---:|---:|
| Raw, exact | 8 | 0 | 5 | 0 | 5 |
| Raw, positive error budget | 48 | 0 | 26 | 0 | 26 |
| Wrapped, exact | 40 | 0 | 0 | 0 | 25 |
| Wrapped, positive error budget | 240 | 0 | 0 | 0 | 30 |

Entries count exclusions. Zero means no setting was ruled out by that arm. An abstention or inconclusive test never establishes feasibility. The CSV records the rule and binary decision changes. Blank fields denote unused quantities.

- **Off** uses a conventional restricted-rank bound on unwrapped scores. At these widths the bound is zero in every case. A separate small-width positive control exercises the rank calculation.
- **Geometry** adds a rectangle price gap and the unwrapped correlation inequality. This switch describes the code path. The proof of the correlation inequality itself uses ATG, so the label does not isolate the historical origin of its mathematics. The raw rank and correlation tests both abstain for unknown modular lifts.
- **Arithmetic** computes the grid, divisibility and error fractions when wrapping is enabled. Without a positive geometric gap those fractions alone cannot justify any exclusion here. No other modular tests were benchmarked.
- **Joint** supplies the geometric gap to the two-error inequality on wrapped scores. For raw scores it runs exactly the geometry arm. The dependence of the wrapped rule on both inputs is built into this design. A nonzero change against abstention cannot identify a runtime interaction.

## Problem and assumptions

The desired score at query `(i,j)` and address `(k,l)` is one if `i=k` and `j=l`, zero otherwise. Each field has d labels. The entire pre-decoding table X must be the sum of a rank-at-most-m matrix under partition ij|kl and a rank-at-most-v matrix under il|jk. The test addresses relative Frobenius error on **all d⁴ scores**, irrespective of the probability of each query. A direct third pairing, nonlinear gate, sampled loss or top-1 metric would change the problem.

The sweep sets m = v = d = 2ⁿ with n in (4, 12, 20, 21, 24, 32, 48, 64). Error thresholds are 0, 0.004, 0.01, 0.02, 0.1, 0.3 and 0.5. Wrapped scores use the five grids below. Their cells are symbolic, with no dense table allocation.

| Fractional bits b | Modulus bits q | Positive thresholds excluded out of 48 |
|---:|---:|---:|
| 0 | 8 | 11 |
| 1 | 7 | 6 |
| 1 | 31 | 9 |
| 4 | 12 | 4 |
| 8 | 8 | 0 |

For the square placement, [Feng §14.4, equations 14.5–14.6](https://arxiv.org/html/2612.21913v1#S14.SS4) gives a finite construction. Each of the two target labels connects opposite corners. Gathering at the center has zero excess price. After charging the two-way selector, the price deficit divided by the semiperimeter is at least

    λ = n [√2 − (1 + √3)/2] − 1.

The code uses explicit wire lengths and treats λ ≤ 0 as inconclusive. With no wrap, [ATG Theorem 8.3](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2198-L2214) and orthogonal projection give the lower bound `sqrt(1 − 2^(−λ))` for a positive gap. At 24 bits this is 0.32064. Allowing arbitrary modular lifts invalidates this direct comparison.

For wrapping, require X on a grid of step 2⁻ᵇ and decoded output X + G with every entry of G divisible by 2ᵠ. The residual is Y − X − G. Given threshold ε, compute α = log₂(1 + 3ε), β = b/(b + q), θ = 1 − α − β. For θ > 0 the necessary condition from [ATG Theorem 8.1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1909) is

    θ λ ≤ H₂(θ, α, β),     H₂(p) = −Σ pᵢ log₂ pᵢ.

The ratio H₂/θ increases with α, so a violation at ε also excludes smaller errors. Exact recovery forces X = Y − G to be integral, allowing effective b = 0 for the proof on each nominal grid. Hence the 25 exact exclusions reflect only five distinct excluded field sizes. For positive budgets the nominal b is retained. At 32 bits, ε = 0.01, b = 1 and q = 31, the violation margin is 0.049056. Either increasing ε to 0.02 or reducing q to 7 removes this exclusion. The calculation uses finite inequalities conditional on the preprint's planar results and numerical guards of 10⁻¹⁰, without formal interval verification.

## Sanity check and boundary

`materialized_check()` enumerates all 16 cells for d = m = v = 2. Two rank-one terms in the first partition cover i = k = 0 and two in the other cover i = k = 1. Each also tests j = l. The four matching scores 9.06 round to 9.0625 on a 1/16 grid and become 1.0625 modulo 8. Exact rational arithmetic confirms a relative error of 1/16 with both corrections nonzero. The joint test correctly leaves this feasible case open.

Ordinary floating-point inference has no demonstrated decomposition of this form. The sweep tests constraints on a synthetic score table. It supplies no hardware mapping, learned-model speedup, or comparison against every possible conventional certificate.
