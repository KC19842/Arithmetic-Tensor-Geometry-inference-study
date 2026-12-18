# Branch B · Does ATG improve GPU planning?

**No incremental advantage over the strongest conventional controls was demonstrated.** The planar sharing model helped a hardware formula that often overvalued staging. An inexpensive check for duplicate requests matched that improvement. The arithmetic specialization produced exactly the same ranking as the Euclidean one. The screening rule sometimes rejected every fastest plan.

[Mathematical audit](AUDIT.md) · [Comparison with prior research](RELATED.md) · [Model and formulas](MODEL.md) · [Shared methods](../phase2/README.md) · [Runnable policy](policy.py)

![Planner success counts on held-out cases and live startup costs on a separate workload](overview.svg)

## Feasibility came first

The [pilot protocol](PROTOCOL.md) fixed the gate before GPU timing. All 88 case and implementation pairs matched the CPU reference. Different plans won, and the geometric shortlist contained a plan within 10% of best in 8/8 cases. On the two stride-128 duplicate workloads, reusing the score beat the packed baseline by 1.167× and 1.174×. Pairing adjacent duplicates also halved scalar evaluations, but the ratios fell to 0.926× and 0.908×. An eight-row shared prefix captured all hot lookups and still lost to direct access on the hot controls. [Pilot results](results/pilot/times.csv) and [logical checks](results/pilot/controls.csv) separate the known work counts from timings.

The gate therefore permitted an [initial 30-case expansion](results/expanded/summary.csv) on learned tables. Combined hardware and geometry was 1.042× faster than the hardware formula alone. The matched one-dimensional count gave 1.045×. These figures motivated a stronger conventional rule and the [separate confirmation protocol](CONFIRMATION.md).

## Ninety-six fresh cases

We tested 3 depths, 2 batch sizes, 2 seeds per size and 8 patterns, including uniform codes, actual digit pairs, repeated blocks, a fixed first pair, partial duplicates, stride-128 duplicates, a hot prefix and a deliberately misleading sample. Each policy could profile three of ten packed plans. Five selection blocks chose among those three. Fifteen disjoint evaluation blocks measured the chosen time. The original byte and packed references, all schedule times and the descriptive exhaustive oracle share the same data and backend. The byte method lies outside the packed search.

| Policy | Time / oracle at 1 probe | At 2 | At 3 | Within 5% at 3 | Mean probes to include a plan within 5% |
|---|---:|---:|---:|---:|---:|
| Hardware formula | 1.239 | 1.133 | 1.115 | 58/96 | 2.52 |
| Euclidean geometry | 1.076 | 1.023 | 1.018 | 85/96 | 1.56 |
| Arithmetic specialization | 1.076 | 1.023 | 1.018 | 85/96 | 1.56 |
| Hardware + geometry | 1.093 | 1.043 | 1.014 | 87/96 | 1.52 |
| Hardware + conventional count | 1.095 | 1.044 | 1.018 | 83/96 | 1.67 |
| Pilot timing order | 1.059 | 1.040 | 1.018 | 80/96 | 1.68 |
| Conventional stride check | 1.040 | 1.021 | 1.014 | 87/96 | 1.51 |
| Random order | 1.451 | 1.056 | 1.049 | 61/96 | 2.84 |

Times are geometric means relative to the fastest held-out packed median, so lower is better. The last column uses the measured menu retrospectively. It does not give a stopping rule. The [summary](results/confirmation/summary.csv) also reports the first prefix whose **selected** plan reached the target. Failure through ten is encoded as eleven. Search paths need not improve monotonically because noisy selection can change the winner.

The combined policy's paired speedup was **1.0992× [1.0395, 1.1728]** over hardware alone, **1.0033× [0.9999, 1.0070]** over matched replacement and **0.9994× [0.9955, 1.0037]** over the stride check. It tied the stride check in measured time on 74 cases, won eight and lost fourteen. The transfer-inclusive combined-to-stride comparison gave 1.0029× [0.9982, 1.0084]. These [intervals](results/confirmation/contrasts.csv) resample 24 paired depth-pattern clusters 10,000 times. Clustering only by the eight patterns gives a slightly positive matched-replacement interval. That sensitivity and the direction reversal on the initial expansion argue against a robust benefit.

The expensive analysis was common instrumentation for the detailed model-based policies. Its median cost was 38.31 ms to generate and rank the joint trace versus 37.9 µs for the stride rule alone. Treat shared trace time as the cost of this implementation. A specialized implementation could skip unused features. All methods have comparable three-profile budgets, with separately charged preparation. The pilot prior assumes reusable earlier timing data.

## Screening and live startup

The independent two-site formula reduces exactly to counting weighted distinct cells. On the confirmation panel it discarded five plans, lost all fastest candidates in **26/96** cases and all candidates within 5% of best in **4/96**. It removed 91 of 279 individual near-optimal plans. Keeping the five leading pilot choices instead lost every fastest plan in zero cases. Even a projection that decreases geometric cost has no proved timing guarantee.

To test actual savings, [live.py](live.py) removed unused CUDA entries **before** compilation in a fresh 36-case panel. It compared twelve startup paths per case, including three-profile methods and five- and ten-profile screens. Arithmetic reused the identical geometric order. All 432 selected outputs were verified. A separately built full menu supplied evaluation times.

| Method | Profiles | Median startup | Within 5% of oracle | Cases losing every best choice |
|---|---:|---:|---:|---:|
| Fixed V5 packed | 0 | 51.2 ms | 20/36 | 28 |
| Conventional stride check | 3 | 83.7 ms | 34/36 | 5 |
| Hardware + geometry | 3 | 159.7 ms | 33/36 | 10 |
| Hardware + conventional count | 3 | 161.1 ms | 33/36 | 8 |
| Two-site screen | 5 | 178.3 ms | 33/36 | 4 |
| First five pilot choices | 5 | 128.8 ms | 34/36 | 0 |
| Tune all ten | 10 | 333.9 ms | 34/36 | 0 |

Startup goes from a resident batch and tables to the first selected device result, including ranking, compilation, loading, graph capture and tuning as applicable. At ten thousand repetitions the measured startup plus steady-state estimate gave 0.734× for combined vs fixed packed. At a million it reached 1.116×, while the stride check reached 1.127×. The respective ratios describe serial reuse with stable inputs, not service-level throughput. [Live summaries](results/live/summary.csv) · [Startup timings](results/live/startup.csv) · [Calibration](results/live/calibration.csv) · [Disjoint evaluation](results/live/evaluation.csv) · [Emitted entry points](results/live/compiler.json)

## Limits and attribution

* **Geometry.** Doubling the assumed spacing between consumer groups changed 23 of 96 geometry-only choices. Relabeling warp sites changed eight. Collapsing to a line reproduced the conventional weighted count exactly. See the [sensitivity table](results/confirmation/sensitivity.csv). The chosen coordinates are logical and their correspondence to GPU latency is unproved.
* **Arithmetic.** Exact integer labels have no numerical error or fractional denominator. The two-error calculation specializes to the same score. [Forty toy cases](results/confirmation/toy.csv) verify that genuinely mixed errors can change the bound on an appropriate tensor. These do not expose a separate runtime signal for the actual kernels.
* **Neural inference.** All selected schedules on the 8,192-query pairs and stride cases were carried through the [FP64](neural/summary.csv) and [FP32](neural32/summary.csv) encoders. On fresh images the FP32 packed reference had a median host-to-host time of 7.63 ms. The median change across the selected non-baseline kernels was below 0.1%. Caching catalog codes changes the problem and is reported separately.
* **Hardware.** Actual timing is limited to one RTX 4060 Laptop GPU. [Cross-compilation](targets/resources.csv) tested 252 extra schedule builds on twelve targets. There were no reported spills. Achieved occupancy, DRAM traffic and cache hit rates were unavailable. [Simulations](results/confirm_small/cache_model.csv) describe assumptions.

Conventional search reduction is demonstrated on the tested menu. The additional geometric and arithmetic claims remain unsupported. Hard pruning from this screen would be risky. A useful next test would require a new access constraint with a demonstrable mathematical correspondence, or an independently measured architecture where the best conventional rule fails.

## Reproduce

Run `python -B phase2/verify.py` for offline replay. The [shared guide](../phase2/README.md) describes dependencies and data. The following regenerates the studies in order into a separate folder. Inspect the pilot gate before starting the expansion. The report script stops if the pilot fails.

~~~sh
python -B phase2/run.py pilot
python -B planning/report.py --src rerun --pilot-only
python -B phase2/run.py expanded
python -B planning/report.py --src rerun
python -B phase2/run.py confirm_small
python -B phase2/run.py confirm_large
python -B planning/confirm.py --src rerun
python -B planning/cache_model.py --src rerun/confirm_small
python -B planning/sensitivity.py --src rerun
python -B planning/live.py --src rerun
python -B planning/live_report.py --src rerun
python -B phase2/neural.py planning --data mnist --source rerun
python -B phase2/neural.py planning --bits 32 --data mnist --source rerun
python -B phase2/targets.py planning
python -B phase2/infer.py --method combined --profile rerun --pattern stride
~~~

Each of [pilot](results/pilot), [expansion](results/expanded), [small confirmation](results/confirm_small) and [large confirmation](results/confirm_large) contains event timings, hashes, compiler logs, GPU metadata, resource limits, predicted features, selection details and screening losses. The confirm scripts use the same learned tables. The sample shift deliberately violates the assumption that the first 2,048 requests represent later queries.
