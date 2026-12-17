# Review record and corrections

**Status** — Internal AI-assisted technical checks are complete. Human peer review and outside replication remain open. The [mathematical reviewer](review_math.md) and [methods reviewer](review_methods.md) were separate AI sessions working on the earlier frozen study. They did not assess the new screening experiment. The reports are retained with their original findings. Neither report certifies the preprint proofs.

## Changes following the reviews

- **Numerical guard.** Subtracting almost equal prices produced a spurious gap near 8 × 10⁻¹⁵ for a width outside the measured grid. Taking a square root amplified it to an unsupported error floor. The public [retrieval test](arithmetic.py) now compares the gap with −log₂(1−ε²) using a 10⁻¹⁰ margin before accepting a real-score exclusion. It suppresses floors from gaps at or below that margin. The [regression test](test_screening.py) includes a 120-digit calculation of the reported counterexample. Floating-point margins remain heuristic safeguards.
- **Exact recovery.** For ε=0 the integral target and divisible correction imply X=Y−G is integral. The public retrieval API now retains the nominal b in the output while using effective_b=0 for this case, consistent with the original sweep. This fixes 12 missed API exclusions. All 1,344 archived ablation flags are unchanged. The earlier historical certificate.py remains a separate reference implementation.
- **What the neural comparison tested.** The planner always passes an absent specification to its arithmetic check and records an abstention. The call is observational. Its return value cannot change the neural path. The results now explicitly state the dependency, the batch-one negative control and the inconclusive batch-64 comparison in the reuse replication. Setup numbers are reconstructed using shared measurements. Rounding in the main ablation table was refreshed from the CSV.
- **External validity.** The neural trial files contain stream-level errors and accuracy counts, not per-image logits. Replication used the same machine and traces. See the methods review for a sensitivity check using blocks of consecutive timing rounds. These studies have no independent preregistration or peer-reviewed status.

## What the full-table bound leaves open

With d channels in each bank, the first bank can test equality of i and k and the second equality of j and l. Their half-weighted sum gives one at the target, one half for a single match, and zero elsewhere. One fractional bit suffices. Every row has the correct unique maximum. There are 2(d−1) partial matches per row, so the relative Frobenius error is √((d−1)/2). High retrieval accuracy can coexist with large table error. The [tests](test_screening.py) enumerate this example for three small d.

## Post-review sensitivity to actual tensor powers

We also evaluated [Feng, Lemma 14.3b, equation (14.7)](https://arxiv.org/html/2612.21913v1#S14.SS4) for k from 1 through 4 on the zero-excess rectangle. This transformation concerns powers of the table and its corrections. None of the neural requests are interpreted as powers.

For each k replace ε by εᵏ, b by kb and the normalized lower gap λ by λ−log₂ k. The factor in front of the adjusted gap is q/(kb+q)−log₂(1+3εᵏ). Check the entropy inequality only for a positive factor and positive adjusted gap. The same monotonicity argument as in [the audit](AUDIT.md) permits testing a tolerance. Calculations use 90-digit decimal arithmetic and the same decision margin.

| Panel | One-copy exclusions | Excluded by at least one k ≤ 4 | New beyond both rank tests and k=1 |
|---|---:|---:|---:|
| Earlier wrapped sweep | 55 | 56 | Rank tests outside this sweep |
| New reference panel | 190 | 218 | 0 |
| New reserved panel | 219 | 254 | 0 |

At n=48, m=v=2⁴⁸, b=0, q=8 and ε=0.1 the k=2 margin is about 0.04539. This adds one exclusion to the earlier wrapped sweep. On the new panels all additional power exclusions were already caught by the conventional tests. The reserved combined count stays 430. No optimality is claimed over larger k. Run `python -B check_powers.py` for the [recorded sensitivity calculations](power_sensitivity.json).

## Requests for reviewers

Please open an issue with a concrete setting, derivation or reproducible measurement.

1. Does the finite restriction argument in [SCREENING.md](SCREENING.md) correctly retain both the grid and the divisible lift? Is there a stronger elementary comparator that resolves some of the 38 remaining cases?
2. Can any model with practical dimensions supply the required full-table contract? A counterexample to applicability is valuable.
3. Does freezing the same four-mode model on another GPU reproduce the order, latency and cache results? Please include the device, environment, trace hashes and raw paired timings.
