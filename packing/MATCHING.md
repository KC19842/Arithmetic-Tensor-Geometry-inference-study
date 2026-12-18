# Can the learned score reduce verification work?

**The V5 score reduces the number of candidates at a cost in recall. On this CPU, scoring and filtering cost more than verifying every cached pair directly.** This is a conventional input filter. The separate ATG screen operates on execution plans.

## Which decisions survive?

We replayed [V5](../scores/README.md) without changing its model, signed 26-bit scores, validation or test streams. The 27-bit input codes gave the best V5 matching accuracy. Results below pool 131,072 queries from seeds 121 and 306. Half are ordered matches by the ground-truth labels. Both streams draw from the same 10,000 MNIST test images. The figures describe this sample.

| Filter | Retained | False positives | False negatives | True recall | Missed positives of cached MLP |
|---|---:|---:|---:|---:|---:|
| V5 score ≥ 9,612 | 62,750 | 4,605 | 7,391 | 88.72% | 5,235 |
| Score ≥ 672 | 87,263 | 22,444 | 717 | 98.91% | 363 |
| Score ≥ −960 | 99,377 | 33,891 | 50 | 99.92% | 29 |
| Cached MLP, both positions agree | 61,104 | 137 | 4,569 | 93.03% | 0 |
| Cached MLP, either position agrees | 97,269 | 31,829 | 96 | 99.85% | 0 |

False positives and negatives use ground truth. The final column measures a different loss, relative to preserving all 61,104 positive decisions of the cached top-1 comparator. Requiring either position to agree always preserves both-position agreements. The two cheap controls make sense when predicted digits are already available. We did not time the either-position variant.

The original accuracy-maximizing cutoff reproduces **90.85%** accuracy versus **96.41%** for comparing both MLP predictions. Used as a screen, the latter retains fewer queries and misses fewer true matches. The two lower score cutoffs are the largest inclusive thresholds retaining at least 99% and 100% of true matches on the original 32,768 validation queries (seed 911). Both fall short of their targets on test. At cutoff −960, the filter saves 31,695 verifications but loses 50 real matches. Randomly keeping the same number would recover only 75.82% of true matches in expectation.

## What does exact verification cost?

An exact decision on this labeled task can compare both **known ground-truth digits** in order. This oracle proxy removes all retained false positives, but cannot recover a discarded true match. Ground-truth labels generally require an external source at deployment. The other verifier exactly compares **cached predicted digits**. It reproduces a fallible classifier decision. At cutoff −960 the combined classifier pipeline has 136 false positives and 4,597 false negatives against truth, giving 96.39% accuracy.

Median CPU time in microseconds per 65,536 queries, starting from image indices and cached codes, labels and predictions, uses the same NumPy backend for each path.

| Cutoff | Score and gate | Verify retained labels only | Gate then verify labels | Gate then verify predictions |
|---|---:|---:|---:|---:|
| 9,612 | 6,824 | 163 | 8,433 | 8,175 |
| 672 | 7,018 | 220 | 8,279 | 8,227 |
| −960 | 7,082 | 268 | 8,277 | 8,302 |
| Direct on all queries | — | — | 330 | 319 |

Verification alone starts from compacted candidate IDs. The full pipeline includes code gathering, V5 score lookup, thresholding, compaction, verification, and scattering into a complete decision mask. The measured paths exclude image encoding and model fitting. No CPU measurement here predicts a GPU speedup.

If each verified candidate required an additional fixed serial cost, the estimated break-even at cutoff −960 would be about **501 ns per candidate** for label verification. This is the median of paired pipeline time minus direct time divided by the number discarded, in nanoseconds. It assumes the same marginal cost in both paths. Actual expensive verification was not measured. Any use would also have to tolerate the observed misses.

## Evidence and reproduction

The [script](matching.py) checks the frozen V5 results, including swaps and substitutions at all three code lengths. [Validation](matching/validation.csv), [held-out diagnostics](matching/quality.csv) and [conventional controls](matching/controls.csv) give per-seed counts. In the diagnostics, `filter` is the keep decision, `then_labels` and `then_top` include verification, and `direct_top` checks all queries. Each row identifies the reference for the confusion matrix.

The [raw timings](matching/raw.csv) contain 21 randomized trial blocks per stream after three warmups, with the same inputs paired across 17 paths. [Summary intervals](matching/timing.csv) use 4,000 paired bootstrap resamples within each seed and give the 2.5th and 97.5th percentiles for the median pipeline-to-direct ratio. They reflect short-run variation on this [CPU environment](matching/environment.csv).

From the repository root, run `python -B packing/matching.py --verify` with NumPy to regenerate decisions, trial order and paired aggregates offline. Omit `--verify` to rerun measurements into `packing/rerun/matching`.
