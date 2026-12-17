# Does the screening result transfer to a working retrieval model?

**17 December 2026 · Local exploratory experiment · RTX 4060 Laptop GPU**

A trained digit classifier now feeds a working 21-bit equality test with the two-bank structure required by the earlier mathematics. For this particular model a direct count of channel collisions fully determines feasible widths. **ATG removed zero additional candidates** once the planner used that count. Direct equality was at least as accurate as every alternative. The clear timing benefit came from reusing cached digit predictions on an immutable image collection.

There was also a consequential failure of the approximation. It satisfied the global error budget exactly and agreed with exact retrieval on four streams. On the targeted collision stream it accepted **731 of 1,024 unequal inputs** after digit recognition. The exact head rejected all 1,024.

[Three-query demo](demo.py) · [Capacity proof](COLLISIONS.md) · [Protocol](PROTOCOL.md) · [Raw timings](results/device/trials.csv) · [CPU replay](verify.py) · [Previous calibration study](https://github.com/KC19842/atg-inference-study/tree/d0428410e146eaabc6dd124a58ade5364b7a722d/calibration)

![Task accuracy under targeted channel collisions and paired online timing ratios](results/overview.svg)

## What the experiment tests

Each query compares two ordered pairs of seven-digit handwritten numbers. A [frozen MLP from the first study](https://github.com/KC19842/atg-inference-study/blob/f39deb72cd69c24c06befc5058064626f2ae44f6/atg_gpu/weights/mlp.npz) predicts 28 digits. Each decimal string is converted to an integer modulo 2²¹. The head returns whether both corresponding numbers agree. On the catalog of 10,000 test images the MLP classified 9,822 correctly. No retraining was performed. Sequences of digits are synthetic.

The final head maps high-bit pairs to sparse channel IDs. Each of the two banks contributes at most one product per query. The low bits set its sign or gate. Multiplication by −127 and centered reduction modulo 128 implement an allowed modular correction. The scores are integers on the permitted half-unit grid. [The proof](COLLISIONS.md) covers every 21-bit field tuple, including inputs absent from the image collection. It makes no claim that the neural encoder, the input stream, or a batch is itself a tensor power.

Four CUDA implementations use the same encoder and digit assembly code. The exact two-bank head and direct equality implement the same function. The approximate head merges selected channel pairs, called folds, and has its own matched direct implementation. Both implementations in each pair returned identical decisions and identifiers in all recorded trials. Conventional caching is a separate factor in every arm. The [source](head.cu) uses sparse IDs and never allocates the dense four-index table.

## Attribution and the width gap

For d = 2ⁿ labels, let N = d²/4. The exact model needs N channels in each bank. For the particular family of maps tested here, the minimum per-bank capacity with relative Frobenius error ε < 1 is exactly

    W = N − floor(ε² d² / 8).

Every channel collision forces an error on a known group of score entries. Each merge in the construction introduces exactly eight false positives. That makes the collision count both necessary and attainable. When n = 21 and ε = 1/1024 the mathematical minimum is **1,099,511,103,488 channels per bank**. The implementation only computes the active keys. A trillion logical channels do not require a trillion operations or stored weights. They also lie far beyond the largest total packed width 6,291,456 in the earlier calibration experiment.

| Earlier width panel | Candidates | Restricted rank | Rank plus earlier ATG | With new support bound | Collision test alone | Extra over collision test |
|---|---:|---:|---:|---:|---:|---:|
| 19 bits, 1/1024 | 33 | 7 | 7 | 14 | 33 | 0 |
| 21 bits, 1/1024 | 33 | 7 | 7 | 19 | 33 | 0 |
| 19 bits, 1/128 | 33 | 7 | 7 | 7 | 33 | 0 |
| 21 bits, 1/128 | 33 | 7 | 7 | 7 | 33 | 0 |

Counts are exclusions of individual splits. Each panel also has 16 candidate pairs drawn from {W−1, W, W+1, N} in each bank. The collision test ruled out seven per panel and the construction realizes the other nine with padding. The earlier screens ruled out zero near this boundary. Across all 196 proposals, adding the [general bound](THEORY.md) to the family-specific rule changed no decision. There is no separate ATG execution arm to time.

The prior calibration result concerned searching a broader class of possible factorizations by profiling synthetic dense tiles. The new result explains why its roughly 30% saving cannot be applied to this model. The capacity proof depends on the sparse feature restrictions. It leaves the broader search open.

[All width tests](results/decisions.csv) · [Dense checks and thresholds](results/checks.json) · [Computation](audit.py)

## Quality under input changes

Each stream contributes 512 query positions per seed, before any timing repetitions. Some positions are intentionally duplicated. Accuracy is against the original handwritten identifiers. The following table pools the two seeds for reporting counts only.

| Stream | Construction | Exact correct | Folded correct | Decisions changed |
|---|---|---:|---:|---:|
| Identical | Repeat a balanced batch eight times | 1,024 | 1,024 | 0 |
| Partial | Keep half the rows across batches | 1,024 | 1,024 | 0 |
| Related | Sample handwriting independently for related numbers | 833 | 833 | 0 |
| Independent | Draw all four identifiers independently | 1,024 | 1,024 | 0 |
| Targeted | Force unequal identifiers into the merged channels | 1,024 | 293 | **731** |

Matching digits in the first two streams reuse the same handwriting, so shared recognition errors often cancel. The independent stream had no true matches. Its accuracy alone says little about recall. Independently drawn handwriting produced 191 false negatives in the related stream. All of those mistakes were common to both heads.

The folded construction uses r = 524,288 merges per bank. Its global squared error is 8r = 4,194,304, exactly the allowed budget. Every error is a false positive. Only two possible second-field values are vulnerable when the other corresponding fields meet the collision rule. Under independent uniform input the probability is 2⁻⁶². At ideal field values **all 1,024 targeted queries fail**. On actual handwriting the encoder moved some inputs out of this set. The resulting false-match counts were 366 and 365 out of 512. These conditional stress results are not estimates of natural frequency.

For a concrete example, (0, 2097150) and (1048576, 2097150) are unequal. The approximate rule declares a match. The exact rule rejects it. A system requiring exact matching should retain direct equality. The width reduction here is only about 0.000048% and produced no consistent runtime gain.

[Quality per seed](results/device/quality.csv) · [Archived per-image predictions and class labels](results/device/classes.npz)

## GPU measurements

Below are median paired wall-time ratios for the exact two-bank implementation divided by direct equality, with the trained model evaluated online. A value below 1 favors the two-bank implementation. Brackets show descriptive 95% intervals.

| Stream | Seed 30491 | Seed 71707 |
|---|---:|---:|
| Identical | 1.010 [1.002, 1.024] | 1.003 [0.992, 1.010] |
| Partial | 1.005 [0.994, 1.014] | 1.003 [0.995, 1.014] |
| Related | 1.001 [0.991, 1.030] | 0.991 [0.975, 1.005] |
| Independent | 1.008 [0.995, 1.021] | 1.000 [0.984, 1.009] |
| Targeted | 1.000 [0.983, 1.015] | 1.005 [0.998, 1.016] |

Direct equality took 1.212–1.354 ms per 512-query stream across the ten online cells. With a complete catalog cache, it took 0.068–0.099 ms. Paired online/cached ratios ranged from 12.83 to 18.17. The warmed full-cache build median was 0.659 ms. The device-resident class cache uses 80,000 bytes for 10,000 signed 64-bit predictions. With a known image ID each lookup hits by design. Unseen images would need classification. This speed ratio depends on the fixed catalog and excludes cache construction and graph capture.

We recorded 1,680 timed streams, or 860,160 query executions including repeated trials and arms. There were 5,120 query positions before timing repetitions and arm replication. Each stream contained eight batches of 64. CUDA graphs included resident image gathering and MLP inference or cached class lookup, digit assembly, the head and result storage. The wall clock included CUDA event recording and device synchronization. Data loading, graph capture, input preparation and CPU output verification were outside it. Graph capture durations are recorded individually. Peak PyTorch allocation across the full process was 60 MiB. No physical DRAM counter was collected.

There were three warm-ups and 21 paired trials for each stream and seed. Stream and arm order were randomized. Each reported interval resamples 21 complete trial blocks 4,000 times, using the median paired ratio. The intervals are conditional on one device and the two fixed workloads per stream, with no multiple-comparison adjustment. Head comparisons measure the whole pipeline, so small kernel differences can be masked by the encoder.

[Wall and CUDA timings plus throughput](results/device/summary.csv) · [Paired intervals](results/device/comparisons.csv) · [Cache setup](results/device/cache.csv) · [Graph capture](results/device/capture.csv) · [Environment](results/device/run.json)

## Verify and reproduce

From the extracted folder, run the CPU checks with Python and NumPy. The captured versions were Python 3.15.3 and NumPy 2.5.5. No network access, original images or GPU are required for replay.

~~~sh
python -B demo.py
python -B verify.py
~~~

The replay checks file hashes, all 225 combinations of channel partitions at d=4, 2,200,320 explicitly scored entries across every fold count at d=4,8,16, the 196 width decisions, query regeneration, schedule, stored output digests, quality counts, paired estimates and figure. During GPU measurement each kernel also passed 8,704 boundary and random query probes. The replay uses saved class predictions. Recomputing those predictions requires the images and a GPU.

For fresh execution, use Windows with CUDA PyTorch, NVRTC in the PyTorch library directory, an NVIDIA GPU supported by the compiler, and the two original MNIST test archives. The tested setup used PyTorch 2.15.0+cu132, CUDA 13.2 and driver 616.92 on an RTX 4060 Laptop GPU. Obtain the test files with the [earlier reproduction instructions](https://github.com/KC19842/atg-inference-study/blob/f39deb72cd69c24c06befc5058064626f2ae44f6/REPRODUCE.md). File hashes are checked before use. The weights are bundled and the images are excluded. Replace DATA_DIRECTORY with the folder containing the two gzip files.

~~~sh
python -B benchmark.py --data DATA_DIRECTORY --out fresh
python -B analyze.py fresh
~~~

The archive includes the test label vector and the model's per-image predictions for offline validation. The earlier general screens and their derivation are copied from the [calibration commit](https://github.com/KC19842/atg-inference-study/commit/d0428410e146eaabc6dd124a58ade5364b7a722d). The new proof and tests have had internal AI-assisted checks only. Independent human review and replication on another device remain open.

## Conclusion

**Category 1, conventional optimization only, for this model and measured inference pipeline.** The exact collision criterion dominates the general screens in this family. The observed speedup comes from class caching. The real value of the structural analysis here is the exact capacity limit and a reproducible failure case for the global error objective. Whether a more general feasible factorization at much smaller widths benefits from ATG remains unresolved.
