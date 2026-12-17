# Can arithmetic screening rule out additional fixed-point designs?

**Yes, for this symbolic retrieval problem.** On 1,224 reserved settings, two conventional rank tests excluded 392. Adding the arithmetic rectangle test excluded another 38, or 4.57% of the 832 remaining settings. All 38 had full normalized rank cap. No extra setting was excluded for field lengths of 14 bits or less on this panel. The first additional exclusion required 18 bits per field, where a dense four-index table would have 2⁷² entries.

This supplement follows the [earlier arithmetic sweep](ARITHMETIC.md). Its denominator, widths and comparator differ from the previous 55/280 count. The [design](SCREEN_PROTOCOL.md) fixes two size panels, nine width pairs and seventeen precision and tolerance settings. The reserved panel uses eight field lengths absent from the previous sweep. No parameters were fitted. The panels are deterministic sensitivity checks and have no interpretation as random samples from a population of models.

| Panel | Error | Settings | Rank tests | ATG alone | Union | Added by ATG |
|---|---|---:|---:|---:|---:|---:|
| Reference | Exact | 72 | 24 | 33 | 36 | 12 |
| Reference | Positive | 1,152 | 366 | 157 | 379 | 13 |
| Reserved | Exact | 72 | 24 | 38 | 40 | 16 |
| Reserved | Positive | 1,152 | 368 | 181 | 390 | 22 |

The rank tests also contributed 211 exclusions missed by ATG alone on the reserved panel. Of the 22 extra positive-error exclusions, 15 used integer scores and seven allowed one fractional bit with q = 31. For example, with n = 30, m = v = d, b = 1 and tolerance 1/128, the conventional cap is one. At q = 31 the arithmetic inequality fails by about 0.00648. At q = 7 it leaves the candidate open.

## Decision contract

Use d = 2ⁿ and target Yᵢⱼₖₗ = [i=k][j=l]. The entire raw table X is a sum of a rank-at-most-m matrix in ij|kl order and a rank-at-most-v matrix in il|jk order. Require X on the grid 2⁻ᵇℤ, a correction G in 2ᑫℤ entrywise, and residual L = Y − X − G satisfying ‖L‖F ≤ ε d, where q ≥ 1 and 0 ≤ ε < 1. This permits arbitrary lifts. It requires a verified factorization of the final pre-lift scores. Intermediate rounding or clipping can invalidate it. The neural models in the main experiment lack this contract.

**Common rank cap.** Restrict i,k to the same r-element subset of the field. The target becomes an identity matrix of size rd. The first bank contributes rank at most m and the second at most vr². A uniformly random restriction retains each entry with probability at most r/d, so some restriction has squared residual at most ε²rd. Swapping j and l interchanges the banks. Minimize (m + vr²)/(rd) over integer r from 1 to d and both orientations, capped at one. At m ≥ v the displayed orientation is smaller for every r. Convexity reduces the search to the clamped integers surrounding √(m/v).

1. **Determinant test.** The finite matrix inequality used in [Feng §14.2, proof of Proposition 14.1](https://arxiv.org/html/2612.21913v1#S14.SS2) requires normalized rank at least (1 − ε²)(q − log₂(1+ε))/(q+b) on a restriction with the stated error bound. We use that finite estimate directly. It needs no tensor geometry.
2. **Grid support test.** On the same restriction, Y − G is integral and equals the identity modulo two. Its determinant is odd, hence it has rank rd over the reals. Every nonzero entry of L has magnitude at least 2⁻ᵇ. Thus rank(L) ≤ number of nonzero entries ≤ ε²rd 4ᵇ. By rank subadditivity, X has normalized rank at least max(0, 1 − ε²4ᵇ). This argument never reduces a fractional matrix modulo two.
3. **Joint arithmetic and geometric test.** Exclude if either rank floor exceeds the cap. On survivors use [arithmetic.py](arithmetic.py) to compare the normalized rectangle deficit with the error and divisibility terms of [ATG Theorem 8.1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910). The construction and assumptions are in [the audit](AUDIT.md). The additional decisions are relative to these two rank tests only. No exclusion establishes that a less restricted system would fail. A survivor has no guarantee of feasibility.

These tests are conditional on the cited preprint results. Comparisons use a 10⁻¹⁰ guard. A separate 55-digit calculation of the rectangle gap and inequality agreed with the floating-point decisions at every setting. It uses half-angle identities in place of the wire construction. This is a consistency check, with no formal interval proof.

**Controls.** The optimized cap matched exhaustive minimization in 5,120 small cases. All 544 constructively feasible controls across both panels stayed open. Each nonzero target entry can be represented by one product in either bank, so total width d² suffices. Six explicit tensors at d = 2 and 4 exercised exact and nonzero error. Each kept target entry used a pre-lift score 1 + 2ᑫ and wrapped to one. Dropping selected entries produced the known error.

## CPU cost

| Method | Median µs per proposal [95%] | Added µs per additional exclusion [95%] |
|---|---:|---:|
| Rank tests | 0.73 [0.66, 0.75] | — |
| Rank tests plus rectangle | 14.58 [13.84, 14.79] | 445.25 [424.12, 455.21] |
| Same, caching rectangle by n, m, v | 2.61 [2.54, 2.67] | 60.47 [58.43, 61.66] |

These are Python filter costs on one Windows host. Each round processes the 1,224 reserved cases in a common randomized order. The order of the three methods is randomized separately. A new cache is filled inside each timed sweep, where 17 settings share each width pair at a given n. A stream of distinct widths could receive far less benefit. The experiment includes three warm-ups and 25 paired measured rounds. Intervals use 4,000 bootstrap resamples of whole rounds, conditional on the fixed designs. The final column takes the median of paired sweep time differences divided by 38.

At this reuse rate, downstream work avoided per extra exclusion would need to average more than about **60 µs** to offset the measured added screening time. This is a break-even estimate. The experiment measured no downstream work, trained inference latency, GPU speedup or deployment savings. The large tables are mathematical objects represented by dimensions alone.

## Reproduce

Run from the study folder with Python 3.11 or later. Only the standard library and the included arithmetic and geometry modules are needed. Use a fresh directory to preserve the packaged timings.

~~~sh
python -B screening.py --out screening_rerun
~~~

[All 2,448 decisions](results/screening/decisions.csv) · [Raw timing rounds](results/screening/timings.csv) · [Summary, environment and protocol digest](results/screening/summary.json) · [Script](screening.py)
