# Does a fixed sample miss a change in the best CUDA block size?

**Yes on the specified depth-8 mix.** On one RTX 4060 Laptop GPU, 128 threads beat 256 at 8,192 queries and 256 beat 128 at 131,072. The time ratio shifted by **11.60%** with a paired 95% interval of **10.18% to 12.90%**. This is a change in the relative cost of two schedules. It is not the speedup of a selector. The two input patterns behave differently.

![Ratio of device time for 128 threads to 256 as query count increases](figures/crossover.svg)

[Locked protocol](PROTOCOL.md) · [Source lock](lock.json) · [Ratios by size](results/engineering/sizes.csv) · [Per-seed effects](results/independent/seed_effects.csv) · [Primary summary](results/engineering/summary.json)

## What was measured

This is the exact integer lookup and score computation in [V6](../planning/MODEL.md), with its fixed learned tables and unmodified CUDA source. The response variable is time for a batch of queries. The experiment does not measure the throughput or accuracy of an entire neural network.

The design and source digests were frozen locally before data collection. The recorded lock time is 07:41:22 UTC on 19 December 2026. The first stage began at 07:41:33 UTC. The lock was checked at startup and is checked again during replay. It is a local record, without an external timestamping service or public preregistration.

* Generate one 131,072-row array for each seed, depth and pattern. Slice nested batches from it and separately repeat its first 2,048 rows. The periodic generator gives the same array both ways, recorded once as `both`. Depths 7, 8, 9, three patterns and five sizes give 75 distinct cases per seed. There are eight fitting seeds, four separate selector-validation seeds and 32 confirmation seeds. This gives 600, 300 and 2,400 cases.
* Compare the same ten packed schedules in randomized complete blocks. Include an eleventh byte reference outside the eligible menu. Each event times a graph of 32 launches and is divided by 32. Use three warm-ups, five selection blocks, then 15 separate evaluation blocks. Only validation adds five calibration blocks before evaluation to choose a conventional control. The code records choices before any evaluation. All ten plans appear in the shared measurement design. Each selector is restricted to its own allowed observations.
* Match full input, prefix, table, packed representation, reference, trace and output digests. Validation covers single launches, the first graph replay, all 851,400 measured graph replays including warm-ups, and transfer checks. The graph exposes its last write. The 31 overwritten intermediate writes are not individually observed. All 43,242,946,560 final graph output elements matched the independent signed-integer reference. The separate wall trial checked all 59,290,681,344 output elements. No recorded mismatch or timing exclusion occurred.
* Use the median of the 15 held-out event observations for each eligible schedule. Compute log ratios within cases, average within each independent seed and resample **whole seeds** 20,000 times. The intervals describe variation over these inputs on this session's hardware. The [second calculation](independent15.py) reads raw event arrays with decimal arithmetic and 50,000 additional seed resamples using a different generator. It reproduces the interaction and yields [1.1012, 1.1290].

## Primary test and controls

Define $R(n)$ as the geometric mean of the 128-thread median divided by the 256-thread median. The primary cohort is depth 8 with a fixed repeated 2,048-row block. The two families, pairs and repeat256, receive equal weight. The primary estimand is $I=R(131072)/R(8192)$. Its lower confidence limit must exceed 1.03. The two endpoint intervals must also sit on opposite sides of 1 to identify a crossover.

| Queries | $R(n)$ | Median 64, µs | Median 128, µs | Median 256, µs | Direct wins 64 / 128 / 256 |
|---:|---:|---:|---:|---:|---:|
| 8,192 | 0.9717 | 2.890 | 2.806 | 2.822 | 4 / 32 / 28 |
| 16,384 | 1.0338 | 3.303 | 3.467 | 3.346 | 33 / 0 / 32 |
| 32,768 | 1.0104 | 4.713 | 4.794 | 4.680 | 32 / 0 / 32 |
| 65,536 | 1.0722 | 7.361 | 7.449 | 6.915 | 0 / 0 / 64 |
| 131,072 | 1.0844 | 13.462 | 13.561 | 12.213 | 0 / 0 / 64 |

The time columns are separate medians across 64 cases. Ratios use paired observations, so dividing the displayed medians gives a different statistic. Ties credit each tied schedule. The tests compare time, not win counts. $I=1.11604$ [1.10184, 1.12897]. The two 97.5% endpoint intervals, adjusted for two comparisons, are [0.95918, 0.98642] and [1.08308, 1.08579]. Both prespecified tests pass. The [six simultaneous comparisons](results/engineering/endpoint.csv) also put 128 ahead of both other direct plans at the small endpoint and 256 ahead of both at the large endpoint. The interaction was positive for 31 of 32 seeds. Leaving out any one seed gave 1.1133 to 1.1209.

| Descriptive sensitivity | Small ratio | Large ratio | Change factor [95% interval] |
|---|---:|---:|---:|
| Depth 8, tiled pairs | 1.0218 | 1.1208 | 1.0969 [1.0809, 1.1101] |
| Depth 8, repeat256 | 0.9240 | 1.0492 | 1.1355 [1.1132, 1.1565] |
| Depth 8, nested target mix | 0.9374 | 1.1015 | 1.1750 [1.1630, 1.1862] |
| Depth 8, tiled uniform | 1.0250 | 1.1741 | 1.1454 [1.1418, 1.1492] |
| Depth 7, tiled target mix | 0.9636 | 0.9929 | 1.0304 [1.0218, 1.0379] |
| Depth 9, tiled target mix | 0.9194 | 1.0129 | 1.1017 [1.0909, 1.1126] |

[All effects and intervals](results/engineering/effects.csv) include separate tails, depths and patterns. Pairs already favor 256 at the smallest tiled endpoint. In the middle of the range, 64 frequently wins. These five sizes cannot identify a universal transition point. The same repeat256 observations enter nested and tiled summaries. The two summaries are correlated.

## Where the decisions come from

The [variability audit](results/engineering/variability.csv) groups the data by the 396 sampled prefixes across all phases. The intrinsic trace and both price columns are invariant across sizes. For all 33,000 rows the exact arithmetic score equals its Euclidean counterpart. The V6 objective sets the error corrections to zero here. Replacing the term by its Euclidean version reproduces every matched list and choice. This ends the comparison for a distinctive arithmetic effect. Adding or removing the common term is a **geometric ablation**.

The hardware score can change on the staged plans. The L1 proxy changes in all 396 groups on each staged plan, while the total hardware score changes in 220, 264 and 264 groups for `tile8`, `tile32` and `tile64`. All three direct plans have size-invariant scores. Neither pure price nor the combined no-probe policy changes schedule within a prefix group. The policy's fixed sample does not identify batch length.

**Selection without leakage.** The size rule uses 128 through 32,768 and 256 above it. The guard is the original V6 stride test. The fitted `hn` table uses depth and batch size. The fitted `period` table adds one Boolean testing repetition every 256 rows in the sample. Neither uses the nominal pattern or tail label. They are trained on the five selection blocks of fitting seeds only. Separate calibration data selected `period` for zero probes and `hn` for three. In `plus` the only ranking change is adding median-normalized price to that control's median-normalized prediction. A three-probe selector compares five selection times for each of three candidates, taking the minimum median in list order. The ten-way oracle is used only to score outcomes.

### Device time against the ten-plan oracle

Below, 1.000 is ideal. Brackets are paired-seed 95% intervals for the geometric mean ratio. Counts are within 5% out of 320. Worst is a single case ratio. The [full policy table](results/engineering/policies.csv) includes the corresponding case IDs, proportion intervals, choice counts, equal-rank weighting, Euclidean substitution, nested controls and all 2,400 cases.

| Zero probes | Time / oracle | Within 5% | Worst |
|---|---:|---:|---:|
| Fixed 64 | 1.0464 [1.0444, 1.0486] | 227 | 1.238 |
| Fixed 128 | 1.0566 [1.0545, 1.0588] | 165 | 1.206 |
| Fixed 256 | 1.0222 [1.0203, 1.0242] | 243 | 1.243 |
| Size rule | 1.0252 [1.0232, 1.0273] | 245 | 1.206 |
| Stride guard | 1.0222 [1.0203, 1.0242] | 243 | 1.243 |
| Hardware | 1.9878 [1.9576, 2.0182] | 41 | 4.121 |
| Depth and size | 1.0163 [1.0144, 1.0184] | 264 | 1.206 |
| Depth, size and periodicity | 1.0038 [1.0024, 1.0056] | 315 | 1.209 |
| Price | 1.0389 [1.0321, 1.0456] | 224 | 1.238 |
| Hardware plus price | 1.0389 [1.0321, 1.0456] | 224 | 1.238 |
| Fitted control plus price | 1.0038 [1.0024, 1.0056] | 315 | 1.209 |

| Three probes | Time / oracle | Within 5% | Worst |
|---|---:|---:|---:|
| Direct trio | 1.0043 [1.0026, 1.0062] | 309 | 1.206 |
| Stride guard | 1.0043 [1.0026, 1.0062] | 309 | 1.206 |
| Hardware | 1.0203 [1.0164, 1.0241] | 277 | 1.206 |
| Depth and size | 1.0050 [1.0031, 1.0071] | 311 | 1.229 |
| Depth, size and periodicity | 1.0032 [1.0017, 1.0049] | 313 | 1.201 |
| Price | 1.0066 [1.0042, 1.0094] | 307 | 1.299 |
| Hardware plus price | 1.0043 [1.0026, 1.0062] | 309 | 1.206 |
| Fitted control plus price | 1.0044 [1.0025, 1.0067] | 311 | 1.229 |

On the primary cases adding price changed **zero** fitted zero-probe selections. At three probes it changed 29, with a control-over-augmented ratio of 1.00057 [0.99957, 1.00160]. Across all 2,400 confirmation cases the zero-probe term changed 554 selections and worsened mean time from 1.00688 to 1.00923 times oracle. The paired control-over-augmented ratio was 0.99767 [0.99732, 0.99792]. At three probes the corresponding ratio was 1.00004 [0.99982, 1.00025]. No comparison supports a 3% incremental gain.

**Post-hoc limit for a size-blind policy.** For each of the 64 primary prefix groups choose, with hindsight, the single plan minimizing the product of the five time ratios. This individually optimized constant choice lower-bounds the observed geometric-mean cost of any deterministic rule that must use one schedule for all five sizes in a group. Its ratio is 1.010001. The size-aware fitted rule gives 1.003849, an advantage of about 0.61% against that hindsight comparison. This is an in-sample bound on this panel. It uses evaluation times solely to calculate the bound. [All prefix groups](results/independent/prefix.csv)

## What the device-only comparison omits

The [wall trial](results/engineering/wall_summary.csv) starts with prepared CPU arrays and a precompiled module. Each arm pays for buffer creation, table transfer, selection and graph setup. It then runs 64 serial batches including transfers in both directions and stream synchronization. The experiment uses three randomized orders per case and 19 arms for 18,240 actual invocations and 1,167,360 complete batches. The following values are medians of per-case median times. Medians of parts need not sum to the median total.

![Median wall time for fitted selectors before and after adding the price term](figures/setup.svg)

| Probes and method | Ranking, ms | Probing, ms | 64 batches, ms | Total, ms | Total / batch, µs |
|---|---:|---:|---:|---:|---:|
| 0 · fitted | 0.046 | 0.001 | 11.473 | 12.107 | 189.2 |
| 0 · add price | 63.541 | 0.001 | 11.490 | 77.030 | 1,203.6 |
| 3 · fitted | 0.022 | 11.963 | 11.276 | 23.609 | 368.9 |
| 3 · add price | 63.903 | 11.752 | 11.110 | 88.571 | 1,383.9 |

Paired geometric mean total time with price divided by time without it is **6.77×** [6.59, 6.97] at zero and **3.88×** [3.80, 3.97] at three probes. The CPU trace dominates this implementation. The gap cannot be ascribed to a mathematical lower bound on the cost of evaluating price. Adding one common depth-8 compilation charge of 315.136 ms reduces those ratios to 1.198 and 1.191. This sensitivity is not a cold-process benchmark. For comparison the zero-probe fitted versus fixed-256 wall ratio is 0.9968 [0.9805, 1.0135]. There is no clear end-to-end win over that simple choice.

| Primary queries | Input transfer, µs | Output transfer, µs | Standalone trace, ms | Allocation and initial setup, ms | Byte reference, µs | Ten-plan best, µs |
|---:|---:|---:|---:|---:|---:|---:|
| 8,192 | 29.648 | 26.192 | 49.43 | 0.501 | 3.487 | 2.705 |
| 16,384 | 38.896 | 27.008 | 48.33 | 0.629 | 5.474 | 3.232 |
| 32,768 | 60.016 | 26.784 | 48.34 | 0.709 | 9.739 | 4.615 |
| 65,536 | 101.168 | 36.064 | 47.88 | 0.709 | 17.617 | 6.915 |
| 131,072 | 189.008 | 56.592 | 47.95 | 0.884 | 32.849 | 12.213 |

These are separate medians from the device experiment. Transfer tests use pinned memory, five measurements after a warm-up. The first launch with synchronization took a median 116.95 µs over primary packed plans. Graph creation plus first replay took 1,336.15 µs. Confirmation module builds took 338.352, 312.475 and 405.678 ms for depths 7, 8 and 9. Recorded CUDA initialization took 100.745 ms for fitting, 0.136 ms for confirmation and 0.170 ms for the wall phase. The later phases reuse a process.

## Scope and reproducibility

Windows, NVIDIA GeForce RTX 4060 Laptop GPU, 24 multiprocessors, CUDA 13.2, driver 616.92, PyTorch 2.15.0+cu132, NumPy 2.5.5 and Python 3.15.3. AC power was observed throughout. The scheme ID was `381b4222-f694-41f0-9685-ff5bb260df2e`. The power limit was unavailable. No clock lock or power-setting changes were made. Confirmation 5th–95th percentiles were 2,520–2,535 MHz SM, 8,001–8,001 MHz memory, 19.1–62.2 W and 55–61 °C. During the wall phase the corresponding clocks varied much more, 450–2,535 and 810–8,001 MHz. These are sampled readings, not per-kernel energy measurements.

[Reproduce the study](README.md#reproduction) · [Standalone selector](selector.py) · [Independent arithmetic check](results/independent/summary.json) · [Post-hoc sensitivity to the joint error allowance](TRACES.md)

The source lock and complete cases support checking sequencing, hashes, numerical equality, selection, summary statistics and setup accounting. The raw records contain output hashes and successful-check counts, not a dump of every transient device buffer. Bootstrapping seeds cannot resolve driver effects, correlated machine load or hardware variation. The single machine, exact kernels, fixed tables and synthetic distributions limit generalization. Treat the selector as a small reproducible conventional example. Reciprocal CUDA development remains paused.
