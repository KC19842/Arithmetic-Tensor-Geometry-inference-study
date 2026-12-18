# Conventional sampling study

This design was written after reading V6 and before evaluating the new rule. It is a retrospective analysis of existing V6 timing data with a separate synthetic check of sampling quality. It uses no arithmetic or geometric planner.

V6 chose between packed and triangular representations of the same symmetric four-bit data. Preserve its lag of 37, first two columns, 256 comparisons, 16-hit cutoff and small-input fallback. Test the hypothesis that spreading the sample across rows reduces sensitivity to a misleading prefix. Take one start from each of 256 equal-width ranges, jittered by a fixed seed. Compare with the original prefix, unjittered midpoints, a sample without replacement, an exhaustive lag scan and fixed choices.

Primary statistic on new synthetic cases is mean absolute error in the lag match proportion. Secondary statistics include agreement with the full lag decision, worst error and deliberately concentrated samples. Neither statistic establishes which layout is fastest. Use 32 seeds at two sizes. Include constant and independent data, blocks at both ends, changing mixtures, independent row anchors, periodic data and a stream constructed to fool the jittered rule. Keep adversarial results separate.

For V6, check all input and output hashes. Compare the held-out device medians in its adaptive and symmetric panels. Report slowdown against the best of packed, triangular and blocked, losses above 5%, and relative changes from the prefix. Show setup-inclusive estimates for 1, 10, 100 and 1,000 batches with one layout decision and conversion. Preserve a separate all-plans control including byte storage. Time the CPU selectors with cached index arrays separately. Use 3 warmups, 15 trials, randomized call order and multiple calls per trial. Exclude construction of the input and record setup of the index lists separately. Treat all timing comparisons as descriptive. No end-to-end GPU measurements or claims.

Keep the V6 selector unchanged regardless of the outcome.
