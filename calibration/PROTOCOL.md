# Exploratory experiment plan

This plan precedes GPU panel timing. The width formulas and the original symbolic panel have already been inspected. The tight error budget deliberately probes the regime where support is informative. This is a follow-up to the [earlier release](https://github.com/KC19842/atg-inference-study/tree/f39deb72cd69c24c06befc5058064626f2ae44f6). No independent preregistration is claimed.

**Question.** Can stricter necessary conditions reduce the time to build a table of measured GPU costs for candidate score widths? Each method must profile every distinct kernel shape remaining after its screen. A stricter filter returns a smaller table. This experiment times qualifying widths for later investigation. It cannot establish that a feasible full model exists, or accelerate execution at a fixed width.

## Contract

The target is Y[i,j,k,l]=[i=k][j=l]. X is the sum of two real matrices of rank capped by m in ij|kl and v in il|jk. X lies on a 2^(-b) grid. The only decoding correction is a multiple of 2^q per entry. Total Frobenius error is at most εd. The geometric tests are conditional on the December 11 arithmetic tensor geometry preprint. Missing or incompatible contracts are outside the experiment.

## Algebra

Recheck both earlier fixed-point panels, including rank, the earlier one-copy calculation and the direct tensor power sensitivity through four copies. Compare the weighted square support test with those controls. Include a new deterministic sweep over powers of two, multiple grid precisions, widths and tolerances. Include clean exact examples, explicit small examples with nonzero errors, high-precision decision checks, and settings where conventional rank should suffice.

## GPU panels

Use d=2^19 and 2^21, b=1, q=7. Vary K=m+v from 0.5d to 3d in steps of 0.25d. For each K use m/K in {1/4,3/8,1/2} and v=K−m. Compare ε=1/1024, ε=1/128 and the joint request for both. Every panel starts with an empty timing table. A repeated mode prepopulates that table before the clock. Deduplicate across all splits and tolerances by actual packed width K. Never profile a width eliminated by every request.

For fixed j,l, one block of scores uses packed features [A(i,j),C(i,l)] and [B(k,l),D(j,k)]. Time one 32×8 tile for every surviving K using one exact signed INT8 matrix product, INT32 accumulation and low eight bits. Bound feature magnitudes by 8. Check the result against CPU integer reference entries and verify wrapping. Only feature tiles are resident. No dense address or feature tables, feature generation or training enter the timing. Input buffers are reused by shape across conditions. This is a calibration microbenchmark with randomized feature values. These values are not put forward as a solution to retrieval.

- R includes conventional restricted-rank determinant and grid-support tests plus an unequal-width boundary condition.
- F adds the earlier Feng screen for k=1 through 4.
- S adds the proposed square support calculation to F. F/S is the primary timing comparison. Also report R/S.
- C replays the exact S width list without solving the screening problem. It measures the cost of the selected schedule alone. It is an oracle and cannot independently make safe decisions.

Compare paired wall times in two runs with seeds 18337 and 41047. Randomize panel, arm and width order, with common width priority within each paired block. Use three warm-up blocks and 21 timed blocks per panel. Include selector, scheduling, kernel launches, device synchronization and recording the profile. Measure the CPU-only cache-hit control separately. Report the median paired speed ratio and a 95% percentile interval from 4,000 paired block resamples. No time extrapolation from skipped shapes. Include calibrated widths, kernel counts, the sum of K and exact operation counts, accuracy checks, setup exclusions, environment and raw data.

Primary negative controls are the looser budget, reuse across tolerances and a fully populated profile table. Interpret setup and hot-cache costs separately. All timings condition on one device and this deliberately selected workload.
