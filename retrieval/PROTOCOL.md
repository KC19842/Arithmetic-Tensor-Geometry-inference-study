# Structured retrieval test plan

This is a local exploratory follow-up to the [published calibration experiment](https://github.com/KC19842/atg-inference-study/tree/d0428410e146eaabc6dd124a58ade5364b7a722d). The construction and the likely direction of its effects were known before measurement. There is no independent preregistration.

## Primary question

Does the geometry remove additional candidates once the competing optimizer knows the actual family of score functions? Use the earlier tight and loose width panels at 19 and 21 bits, augmented with widths near a constructive limit. Compare restricted rank, the prior rectangle test, the new support test with integer verification and the elementary collision count. Do not time a duplicate ATG arm if it makes the same decision. Screen widths once per contract. No mathematical selector runs inside inference.

## Construction and checks

Evaluate the two-bank sum on high-bit block keys, with low bits implementing the two-label alternating identity. Multiply both contributions by −127 and decode modulo 128. The grid permits half units, although these scores use integers. Compare an injective key assignment with the most folds allowed by the proposed bound. Check every tuple at d = 4, 8 and 16 by explicit dense factors and independently by sparse keys. Test extra folds one beyond budget, unequal widths, arbitrary small partitions and cancellation. Test large fields against an independent integer reference, including all sixteen low-bit patterns for high tuples at the collision boundary.

## Working inference pipeline

Use the frozen MLP and verified MNIST test archive from v1. Each query compares two ordered pairs of seven-digit handwritten identifiers. Each decoded decimal string is reduced modulo 2²¹. Only the final equality head has the mathematical contract. There are 28 images per query. Use the tight 1/1024 error limit, exact and maximum-fold constructions, and direct equality and simplified folded controls. Both implementations of a given function must agree exactly. Measure head correctness on predicted identifiers separately from task accuracy against the source digit labels.

Use two seeds (30491 and 71707), 64 queries per batch and eight batches per stream. Compare repeated identical batches, 50% retained rows, independently rendered semantically related strings, independent identifiers and deliberately colliding unequal pairs. Include the adversarial stress separately. Its distribution intentionally concentrates on the rare affected keys. Use a full cache of single-image predictions as a separate conventional comparison. Verify the cached class predictions against the online path. Record setup separately and report any disagreement.

Randomize stream and arm order with paired conditions. Run three warm-up rounds and 21 measured rounds per seed and stream with common resident input indices. Measure synchronized host wall time and CUDA events. Include gathering, online MLP or cache lookup, digit assembly, score computation and result storage. Exclude disk I/O, input creation, GPU initialization, compilation and graph capture. Report paired medians and descriptive 95% intervals from 4,000 whole-block bootstrap samples. Check the measured implementation using archived predictions and integer references. No extrapolation to other devices, general neural models or production traffic.
