# Can Arithmetic Tensor Geometry explain faster repeated inference?

**Category 2. ATG-inspired heuristic with no demonstrated incremental benefit.** On a trained four-mode classifier the geometric rule beat the default ordering under graph replay and caching. An ordinary intermediate-size rule selected exactly the same contractions. In both experiments the conventional rule also took less time to plan. The arithmetic eligibility check declined every neural case.

The practical result is to **use the conventional minimum-size rule for this architecture**, capture a graph when it will be reused, and enable exact response caching only when identical batches recur often enough to justify lookup and storage. The results apply to this small workload on one laptop GPU. They establish no increase in the GPU's design limits.

[Interactive scaling plots](results/dashboard.html) · [Mathematical audit](AUDIT.md) · [Arithmetic ablation](ARITHMETIC.md) · [Reproduction](REPRODUCE.md) · [Protocol](PROTOCOL.md)

## Which decision changed?

The four-mode linear block maps a reshaped input of size (4,7,4,7) to (5,9,3,5) before a nonlinear classification head. Separate bias-free maps on the four axes commute in exact arithmetic. The 24 orders change intermediate sizes and layouts. A CPU test compared all 24 with an explicit Kronecker matrix in double precision. All GPU variants were checked against the original FP32 logits.

For the line placement, the proposed geometric heuristic sums log₂ of three intermediate sizes. The conventional control sums those sizes. Swapping neighboring maps changes only one intermediate. Both rules prefer the smaller value there, so both sort by increasing output/input dimension ratio. The [exchange proof and inventory](AUDIT.md) establish why the agreement holds.

| Decision on one example | Order | Intermediate elements, summed | Mode MACs |
|---|---|---:|---:|
| Original | 0123 | 3,185 | 21,245 |
| Geometric line rule D | 3201 | 1,505 | 12,425 |
| Conventional size rule E | 3201 | 1,505 | 12,425 |
| Conventional minimum MACs M | 2310 | 1,548 | 11,772 |
| Axis placement P | 3210 | 1,520 | 12,080 |

D, E and D−R used the same executable path, weights, cache policy and output checks in **all 18 model × batch × seed combinations**. Arms had separate cache state and independent randomized timing slots. D and E had different CPU selectors. After selection their execution comparison is a negative control. Equal decisions are stronger evidence here than a latency interval containing one. These observations cannot exclude a benefit in a different model or placement.

**Earlier prototype.** The [retrospective matrix-chain analysis](LEGACY.md) replaced its wire ranking with temporary volume under the same constraints and search budget. Both selected the same final plan in 35 of 36 archived cases. In the sole differing FP16 case, the conventional choice took 50.50 µs versus 66.00 µs for the geometric choice. These archived measurements are separate from the neural benchmark.

The arithmetic switch in the neural experiment calls `arithmetic_gate(None)` and records its answer. The planner never uses that answer to choose a path. This measures only the overhead of checking eligibility. The [separate fixed-point study](SCREENING.md) uses a structured family where the screen can actually reject proposed widths.

## Primary comparison and ablations

Each column summarizes the four-mode classifier across 15 batch-size and workload cells. Ratios divide the first time by the second. A ratio above 1 favors the denominator. Brackets show paired 95% bootstrap intervals. Latency here includes host input through host output after setup.

| Comparison | Seed 43167 | Seed 81493 | What changes |
|---|---:|---:|---|
| **E / D** | **0.987 [0.958, 1.019]** | **0.9995 [0.975, 1.036]** | Minimum size versus geometric rule |
| A / B | 4.527 [4.244, 4.795] | 4.703 [4.266, 4.925] | Conventional package including empirical order search |
| A / C | 1.012 [0.955, 1.063] | 1.001 [0.953, 1.072] | Geometric ordering in eager mode, arithmetic abstains |
| A / D | 4.378 [4.144, 4.711] | 4.847 [4.460, 5.081] | Entire package |
| B / D | 0.992 [0.962, 1.019] | 1.008 [0.986, 1.043] | Calibrated versus geometric order |
| D−G / D | 1.095 [1.055, 1.124] | 1.109 [1.087, 1.135] | Native versus geometric order |
| D−G / E | 1.115 [1.083, 1.144] | 1.112 [1.082, 1.130] | Native versus minimum-size order |
| D−R / D | 0.997 [0.974, 1.032] | 1.015 [0.990, 1.050] | Remove arithmetic check during setup |
| M / D | 1.032 [1.007, 1.064] | 1.028 [1.004, 1.068] | Minimum MACs versus geometric order |
| D / P | 0.990 [0.963, 1.019] | 0.997 [0.969, 1.027] | Change placement |
| D−cache / D | 1.241 [1.204, 1.287] | 1.274 [1.235, 1.313] | Enable whole-batch cache |
| Graph / D | 1.463 [1.411, 1.516] | 1.477 [1.439, 1.533] | Original graph only versus full package |
| LRU / D | 2.658 [2.572, 2.859] | 2.717 [2.626, 2.964] | Whole-batch caching only versus full package |

![Batch scaling of the two selectors and the negative control](results/attribution.svg)

The native-reference interaction (D−G/D) ÷ (A/C) was 1.097 [1.019, 1.163] and 1.078 [1.017, 1.158]. This is consistent with contraction ordering mattering more when the graph is replayed and cached. The conventional rule reproduces that ordering. With B as reference the corresponding interaction was 0.973 [0.920, 1.043] and 0.994 [0.932, 1.074]. Neither isolates an ATG-specific interaction. See [all contrasts](results/aggregate.csv).

**Negative-control networks.** The original CNN and MLP had no movable mode maps. C and A used the same eager path. Their A/C ratios were 0.995 and 0.973 for the CNN, and 0.988 and 1.012 for the MLP. CNN folding at batch 16 on a miss reduced estimated FLOPs from 70,180,000 to 61,951,136 and dispatched operators from 22 to 12 including graph copies. This comes from conventional algebra and replay.

**Batch-size dependence.** The gain over native ordering was concentrated at 16 and 64 examples. With one example, D−G/D was 0.971 [0.895, 1.032] and 1.022 [0.994, 1.052]. The latency measurement for each timed stream is elapsed time divided by 16. Reported medians summarize these stream averages.

## Workload and cache effects

The same traces were used across models and configurations. The ratios below give equal weight to the nine model and batch combinations in each row, after setup.

| Input stream | Whole-batch hits | A / B, two seeds | D−cache / D, two seeds |
|---|---:|---:|---:|
| Same batch by value, separate copies | 15/16 | 12.02, 13.53 | 3.77, 4.12 |
| Eight different batches, each repeated once | 8/16 | 4.57, 4.34 | 1.39, 1.38 |
| Same digit-class sequence, different handwriting | 0/16 | 2.90, 2.69 | 0.81, 0.80 |
| Independent test draws with replacement | 0/16 | 2.55, 2.78 | 0.81, 0.81 |
| Distinct test images with pixel dither | 0/16 | 2.39, 2.85 | 0.82, 0.84 |

When no keys matched, bypassing the cache reduced latency by about 16–20%. Semantic similarity alone supplied no exact hits. The adversarial workload targets reuse and preserves the original task labels. It tests neither gradient attacks nor distributional robustness.

**Supplemental partial overlap.** A follow-up outside the primary analysis shifted each batch by half its length. All 16 batches were distinct. The shared half moved from the end of one batch to the start of the next. The hidden-state cache stored exact four-mode outputs on the GPU. The half-logit cache stored predictions on the host. Both hit on 15/32 halves, and both hit zero times on disjoint controls. Each split path had an uncached counterpart. The full conventional E retained whole-batch execution.

| Batch | Seed | Uncached split / hidden cache | Uncached halves / logit cache | Full E / hidden cache |
|---:|---:|---:|---:|---:|
| 16 | 43167 | 1.180 [1.176, 1.190] | 1.291 [1.263, 1.343] | 0.561 [0.550, 0.861] |
| 16 | 81493 | 1.203 [1.178, 1.277] | 1.293 [1.205, 1.345] | 0.586 [0.531, 0.664] |
| 64 | 43167 | 1.139 [1.120, 1.215] | 1.192 [1.165, 1.302] | 0.827 [0.812, 0.992] |
| 64 | 81493 | 1.262 [1.075, 1.407] | 1.218 [1.123, 1.257] | 0.847 [0.695, 0.982] |

Caching saved work once a batch was split. Splitting and rejoining were costly enough that the full conventional graph beat hidden reuse in all four comparisons. The supplementary paths record capture cost separately. Their complete setup costs were unavailable, so this table uses warmed timings only. [Additional 1,920 streams](results/reuse/trials.csv) · [Supplemental comparisons](results/reuse/comparisons.csv)

The [separate replication](results/replication/reuse/comparisons.csv) left the winner unresolved at batch 64. The E/Hidden ratios on sliding inputs were 0.975 [0.941, 1.009] for seed 43167 and 1.071 [0.968, 1.203] for seed 81493.

## Planning costs, scaling and throughput

Static graph setup costs are reconstructed using capture and validation measurements from shared preparation, including B's exhaustive search on the four-mode model. These projections do not measure isolated cold starts. A deployment threshold would require fresh-process tests.

Across all 45 cells per seed, the conventional package B reached **3.96× [3.83, 4.09]** and **4.16× [3.92, 4.24]** the speed of A once configured. The corresponding ratios for graph replay alone were 2.79× and 2.90×. D reached 3.89× and 4.13×. These ratios summarize this workload mix, including identical requests.

**Short runs change the decision.** Charging each setup over just 16 requests gave A/B ratios of 0.250 and 0.339 across all cells, and A/D of 1.025 and 1.329. On the four-mode model B searched all 24 graphs, taking 293–861 ms per setup. D took 3.56–7.97 ms and E took 3.46–7.87 ms, including capture and validation. The median of six planning measurements for D was 0.12035 ms, including a median arithmetic check of 0.0002 ms. E selected in 0.02005 ms. Each measurement uses the median of 31 CPU calls. The tiny eligibility check approaches timer resolution.

![How the one-time cost affects total latency across request counts](results/amortization.svg)

The plot projects repeated 16-request windows at the measured median with a single setup. It assumes stable execution and a new response cache every 16 requests. Setup includes method-specific validation, graph capture, rewriting and tuning where applicable. Shared paths are charged the same capture and validation measurements, avoiding duplicated charges for B's search. Model loading, common initialization, diagnostics and dataset preparation are excluded. Intervals condition on these setup measurements. [Setup](results/setup.csv) · [Projected horizons](results/scaling.csv)

One illustrative cell uses random inputs, batch 16, seed 43167, four-mode network. Timing samples for D and E come from separate runs of their shared path within each block. Throughput counts images per second at the median batch latency.

| Arm | ms/batch [95%] | Images/s | FLOPs | Operators | Logical read + write bytes | Geometric score |
|---|---:|---:|---:|---:|---:|---:|
| A | 0.449 [0.345, 0.563] | 35,638 | 3,487,808 | 11 | 1,437,488 | 42.120 |
| B | 0.136 [0.121, 0.190] | 117,744 | 3,194,528 | 13 | 1,098,928 | 38.920 |
| C | 0.402 [0.330, 0.536] | 39,814 | 3,205,568 | 11 | 993,456 | 38.880 |
| D | 0.141 [0.129, 0.178] | 113,475 | 3,205,568 | 13 | 1,095,088 | 38.880 |
| E | 0.125 [0.122, 0.138] | 128,090 | 3,205,568 | 13 | 1,095,088 | 38.880 |

The example transferred 50,176 input bytes and 640 output bytes per request based on actual tensor payload sizes. Incremental device allocation peaked at 8,792,576 bytes in A and 51,200 in D, with a separate 51,200-byte live allocation increment recorded during D capture. A graph can allocate persistent workspaces before measurement. These increments exclude already allocated state, allocator reserves and some library memory. They cannot establish an equivalent reduction in total VRAM. Across the main experiments the largest incremental peak was 9,834,496 bytes. **Physical GPU DRAM traffic was unavailable** because CUPTI returned insufficient privileges. Logical tensor traffic, software-cache payload, model parameters and transfer payload are reported separately in [the metric notes](METRICS.md) and summaries.

## Does geometric price predict hardware time?

Each batch size used a 24-order graph scan on calibration inputs, with seven randomized CUDA event samples of 16 calls per order. The table gives Spearman correlations with the median device time in the first and second scans. A positive value means more expensive scores generally accompanied slower execution. The static scores are shape-based, so their ranks carry across runs. The last column compares the first scan's time ranking with the second.

| Batch | Geometric line | Temporary sizes | MACs | Logical bytes | Timing repeatability |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.717 / 0.237 | 0.739 / 0.234 | 0.674 / 0.112 | 0.868 / 0.148 | 0.095 |
| 16 | 0.821 / 0.762 | 0.806 / 0.748 | 0.782 / 0.734 | 0.747 / 0.756 | 0.811 |
| 64 | 0.922 / 0.939 | 0.929 / 0.942 | 0.948 / 0.939 | 0.923 / 0.936 | 0.969 |

Order 3201 was 17.5%, 2.6% and 0% slower than the second scan's fastest measured order at batches 1, 16 and 64. Its relative ranking was useful at larger batch sizes, as were conventional predictors. This is an association within one fixed family of shapes, with substantial small-batch noise. No causal conversion from wire price to time, bytes or physical communication has been established. [Prediction diagnostics](results/prediction.csv)

### Can alternative placements escape the matched control?

As an exploratory check after the main analysis, [placement_check.py](placement_check.py) assigned the coordinates 0, 1, 2 and 3 to the axes in all 24 permutations. The tensor layout, weights and measured order timings stayed fixed. Only 2 of the 24 assignments retained P's original choice 3210. The two are reflections. In total the assignments selected 12 orders. At batch 16 in the second graph scan, the selected times ranged from the fastest measured time to 1.72 times that value. This sensitivity alone cannot justify any particular assignment.

A simple conventional rule also recovered **all 24 decisions** at every batch size. Traverse the assigned order forward or backward and minimize the sum of intermediate sizes between those two options. Every intermediate has between 420 and 1,260 elements per example. A monotone traversal has three unit steps, so its price is at most 3 log₂(1,260 × batch). Any other traversal has length at least four and costs at least 4 log₂(420 × batch), strictly higher for these shapes. The two remaining directions agree under the logarithmic and size comparisons by enumeration here. This final agreement depends on the dimensions. The conventional rule is a post hoc control on the same placements. These are [reused calibration samples](results/placement_check.csv), with no new end-to-end trials or independent evidence of a physical placement model.

## Output quality and scope

All recorded predictions matched the original model's class decisions. The worst stream relative L2 error was 2.20 × 10⁻⁷, maximum absolute logit change 7.63 × 10⁻⁶ and largest mean KL divergence from the reference distribution 4.66 × 10⁻¹⁴ nats, rounded upward. Targets were respectively 10⁻⁴ relative error, zero class changes and 10⁻⁶ mean KL. Absolute change was an additional diagnostic. KL uses double-precision softmax distributions. No approximate cache matches were enabled.

| Network | Seed 43167 accuracy | Seed 81493 accuracy |
|---|---:|---:|
| CNN | 6,446/6,480 (99.48%) | 6,432/6,480 (99.26%) |
| MLP | 6,403/6,480 (98.81%) | 6,307/6,480 (97.33%) |
| Four-mode | 6,384/6,480 (98.52%) | 6,306/6,480 (97.31%) |

These are trace-weighted task counts, including deliberate repetitions, with each trace counted once per model. They are shared by all arms. They cannot be interpreted as 6,480 independent test examples.

## What the mathematics demonstrated

The [57 synthetic checks](results/math.json) preceded the neural benchmark. They covered placement, shared-index size, explicit tensor powers, numerical error, congruences, and negative controls. In the [arithmetic sweep](ARITHMETIC.md) a joint geometry and arithmetic test ruled out **55 of 280** wrapped parameter settings. Of these, 25 were exact-recovery cells across five grids and 30 allowed nonzero error. Removing the geometric gap or the modular inputs left the implemented wrapped test without an exclusion. On 56 unwrapped controls, adding modular logic changed zero decisions. This is a finite mathematical screening result conditional on the [manuscript's theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910), compared with ablations that abstain.

Ordinary neural logits lack the verified full-table factorization, grid and divisible lift needed for that calculation. Stacked requests to a linear map have the form Iᵣ ⊗ W, whereas W raised to a tensor power multiplies entries across independent index tuples. A batch of repeated predictions supplies no such correspondence. [Five unresolved assumptions and falsification tests](AUDIT.md#5-unresolved-assumptions-and-falsification-tests) define the boundary of the conclusion.

## Design and uncertainty

Two seeds, one RTX 4060 Laptop GPU, frozen weights, FP32, PyTorch 2.15.0+cu132 and driver 616.92. Each seed used three models, three batch sizes, five workloads, twelve arms, two warm-up streams and fifteen paired randomized timing rounds per condition. Every round used the same 16 requests per arm, starting with empty response caches. Timing includes key construction, lookup, device transfers on misses, execution, cloning, and synchronized host outputs. Timing excludes quality checks. The [recorded verification](results/verification.json) covers 16,200 timed streams, 259,200 batch requests. The [supplement](results/reuse/summary.csv) is separate.

Per cell, take the median of the 15 paired time ratios. A ratio of medians can differ. For each of 4,000 bootstrap replicates, resample whole rounds within each cell with the same indices for all arms. Combine cell statistics by equal-weight geometric means. Report 2.5th and 97.5th percentiles separately per seed. Per-arm medians use the same resampled rounds. Intervals describe short-run timing variation conditional on this hardware, inputs and plans. Shared clock drift, cell dependence and multiple exploratory comparisons limit stronger inference. The devices, networks, model sizes and distributions were not sampled from a population.

### Clean replication

The [end-to-end replication](results/replication/aggregate.csv) used a fresh working copy, the same GPU, checkpoints and seeds, and a new set of timed blocks. The four-mode E/D comparison was 0.988 [0.974, 1.035] and 1.008 [0.982, 1.041]. The corresponding D−G/D ratios were 1.099 and 1.124. Every configuration again met the quality targets. This tests the reproducibility of the pipeline on this machine. The same input streams were reused, so these data stay outside the primary estimates.

**Conclusion.** Faster inference on these tests is reproducible with conventional choices. The clearest ATG-specific decision occurred in the synthetic arithmetic screen. Its application to neural inference, and any independent runtime benefit from it, remain conjectural.
