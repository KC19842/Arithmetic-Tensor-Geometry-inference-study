# V7A · Sampling the whole query stream

A packed or triangular table returns the same score when the three source matrices are symmetric and four-bit valued. The fastest layout can depend on how concentrated the queries are. V6's rule checks 256 pairs in the first 293 rows. The replacement in [selector.py](selector.py) spreads the same 256 comparisons across the stream, taking one jittered start per stratum. It retains lag 37 and the 16-hit cutoff.

**Recommendation.** For repeatedly reused layouts, sample across the batch and check for changes in the traffic mix. For short runs, conversion and initialization can cost more than the selection saves. Neither this sampler nor any timing result in this branch uses ATG. V6 remains unchanged.

## Evidence

The [protocol](PROTOCOL.md) was written with prior knowledge of V6. The synthetic inputs are new. The 144 device cases are an offline replay of V6, so selection results cannot establish prospective speedups. Only CPU selection was timed afresh.

| Rule | Mean absolute proportion error¹ | Full-scan decisions matched¹ | Archived choices >5% slower² | Median CPU µs³ | Index setup µs |
|---|---:|---:|---:|---:|---:|
| V6 prefix | 0.16834 | 353/448 | 33/144 | 2.06 | 0 |
| Midpoints | 0.01900 | 426/448 | 15/144 | 2.35 | 4.76 |
| Stratified | **0.00619** | **440/448** | 18/144 | 2.36 | 17.49 |
| Uniform without replacement | 0.01012 | 436/448 | **12/144** | 2.38 | 16.06 |
| Full scan | 0 | 448/448 | 12/144 | 82.40 | 0 |

1. Excludes 64 inputs deliberately targeting the stratified seed. The reference is the fraction of matching first-two-column pairs across all feasible lag-37 starts. Repeated deterministic patterns across seeds add no independent information. [Per-input counts](results/synthetic.csv) and [breakdown](results/sampling.csv).
2. Compared to the best held-out device median across packed, triangular and blocked four-bit layouts. The selectors choose only between the first two. The [case records](results/replay.csv) also compare against the best including byte storage. On all 48 symmetry cases the sampled selectors agreed. On all 12 adaptive cases with only a misleading prefix of repeated anchors, the three dispersed methods fixed the V6 choice.
3. Median of per-case medians on the available CPU with cached indices. [Environment](results/environment.csv) and [raw timing blocks](results/cpu.csv) record 3 warmups, 15 randomized measured trials and 8 calls per timing block. Only the 15 measured trials are saved. Setup times separately measure generating a fresh index vector pair on that CPU. The low-level prefix timing uses the original V6 implementation.

The stratified choices give a geometric mean prefix-to-selected device-time ratio of 1.0227 across the archived cases. Resampling panel and pattern groups together gives an equal-group estimate of 1.0227 with a descriptive 95% interval of 1.0000–1.0635. With one fresh index generation, selection and table conversion per series, the modeled ratios are 0.748, 0.838, 0.964 and 1.014 at 1, 10, 100 and 1,000 batches. A ratio below one favors the original. These mixed historical and newly recorded costs omit transfers, scheduling and other application work. See the [summary and alternatives](results/summary.csv).

### What can go wrong

The fixed stratified sample missed all 64 deliberately targeted decisions. The input generator makes exactly those inspected pairs match, revealing the danger of a public, constant sample. Reusing the same design at a different seed can defeat that particular example. It offers no guarantee against an observer who knows the new sample.

After examining the original results, we [varied the seed](sensitivity.py) over 64 additional values without changing any threshold. Both dispersed random methods matched the population decision on these fixed targeted examples. On the 96 adaptive device cases, each had a median of 15 losses over 5%, ranging from 9 to 21. The single-seed ordering of 12 versus 18 losses is fragile. The full scan itself missed 12, so perfect estimation of this statistic cannot choose the best layout consistently. [Seed-level results](results/seeds.csv).

## Use and verification

From the repository root with Python 3.11+ and NumPy, run

```sh
python -B dispatch/run.py
python -B dispatch/run.py --record rerun/dispatch-fresh
python -B dispatch/run.py --source rerun/dispatch-fresh
```

The first command reconstructs all input, model and reference hashes, recomputes the archived medians, checks timing order and regenerates every reported CSV using recorded CPU durations. It does not invoke CUDA. The optional second command writes new CPU measurements to an unused directory. Timings can change. Use the third command to replay that directory.

```python
from dispatch.selector import choose

# x is a NumPy int32 array of shape (n, 4) with one full query per row.
# The caller has already checked that the table is eligible for triangular storage.
layout = choose(x, method="stratified", seed=7591)
```

The default seed is for reproducibility. Vary it independently of the input where appropriate. Sampling changes the proposed representation only. It can never make an asymmetric table symmetric. Use the [V6 symmetry checks](../packing/symmetry.py) for that prerequisite.
