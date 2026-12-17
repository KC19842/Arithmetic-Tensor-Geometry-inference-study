# Can arithmetic tensor geometry reduce GPU calibration time?

**Exploratory follow-up · 17 December 2026 · one RTX 4060 Laptop GPU**

Checking a mathematical bound before profiling reduced a specific calibration job from **17.6–17.7 ms to 12.4 ms**. The GPU measured five widths instead of nine. Applying exactly the same filter after profiling returned the same five width keys. Both runs saved about 30% of the time on the larger, deliberately tight test. No per-request inference gain has been established.

[Explore the six panels offline](report.html) · [Mathematical derivation](THEORY.md) · [Initial experiment plan](PROTOCOL.md) · [Raw measurements](results/shapes/trials.csv) · [Earlier inference study](https://github.com/KC19842/atg-inference-study/tree/f39deb72cd69c24c06befc5058064626f2ae44f6)

## What changed

The setting is a complete two-field equality table computed by two sums of products with different index pairings. A candidate chooses two widths m and v. The calibration code only needs their sum K. It profiles each distinct K once, even when several candidates share that width.

For an output on a fixed grid, a tight global error limit bounds how many entries can be wrong. Correct those entries conceptually. The resulting integral table is congruent to the target modulo two. [ATG Theorem 8.1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910) supplies a lower bound for that corrected table. An ordinary planar construction bounds the two banks from above, and a sum inequality charges at most one unit per corrected entry in the exponentiated functional. A contradiction rules out a candidate under the stated assumptions.

The proposed combination and the deduction for a range of widths are detailed in [THEORY.md](THEORY.md). Concavity makes the equal split the hardest to exclude at a given K. One calculation with outward integer rounding can therefore exclude that entire width and all smaller widths. This is the specific decision that removes GPU work. The geometry supplies no conversion from wire lengths to milliseconds.

## Try it on a CPU

Run from this directory with Python 3.11+ and assertions enabled. Python 3.15.3 was used for the recorded replay. No third-party dependencies are needed for these commands.

~~~sh
python -B verify_release.py
python -B plan.py --n 21 --b 1 --q 7 --epsilon 1/1024 2097152 2621440 3145728 3670016 4194304 4718592 5242880 5767168 6291456
~~~

The first command checks the archive manifest if present, rebuilds decisions and witnesses in a temporary directory, replays the randomized schedules, and recomputes the reported statistics from the raw observations. It makes no new GPU measurements. The second applies only the new range filter to a list of widths that reached the earlier profiling stage. It emits JSON with an integer certificate through K = 3,670,016. The other five widths remain **unresolved**. Replacing the tolerance with 1/128 keeps all nine.

Use [plan.py](plan.py) only if the full [contract](THEORY.md) holds. All supplied widths must have the same number of labels d = 2ⁿ per field, grid step 2⁻ᵇ, correction modulus 2ᑫ with q ≥ 1 and relative Frobenius budget ε. For shared measurements across tolerances use the loosest budget. A failed certificate keeps the work. A passing width carries no promise that weights exist. The CLI is a portable extraction of the rule used in [shape_search.py](shape_search.py), checked against all measured panels. It was added after timing.

## Evidence from the mathematical sweep

The original settings were retained, including the null result. The extension deliberately explores tighter tolerances after inspection of the earlier work. Each count is a parameter setting. Settings can share a width and are neither independent samples nor a workload distribution.

| Panel | Settings | Prior exclusions | New test alone | Additional exclusions | Combined |
|---|---:|---:|---:|---:|---:|
| Earlier reference | 1,224 | 415 | 83 | 0 | 415 |
| Earlier reserved | 1,224 | 430 | 81 | 0 | 430 |
| Exploratory extension | 28,512 | 7,984 | 7,960 | **2,533** | **10,517** |

Prior combines the restricted-rank tests, the [unequal boundary test](BOUNDARY.md) and [Feng's midpoint bound](https://arxiv.org/html/2612.21913v1#S14.SS4) through four copies. Of the 2,533 additions, 2,392 survive adding an error-free subtable comparison to prior. Separately, 1,082 survive adding the coarser bound using twice the larger bank contribution. Combining the individual bank costs matters. At ε = 1/128 there were **zero** additions among 4,752 settings.

The extension crosses n = 16 through 24, K/d = 0.5 through 3 by 0.25, m/K ∈ {1/4,3/8,1/2}, b ∈ {0,1,2,4}, q ∈ {3,7,16,31} and six tolerances from 1/128 through 1/4096 in factors of two. All 30,960 decisions were checked against a separate high-precision wire calculation for the new bound. All 8,124 positive flags for it have one-sided integer witnesses. This includes each of the 19 additional candidates on the two tight GPU panels. Small explicit feasible constructions supplied 27 controls.

[Decisions](results/screen.csv) · [Integer witnesses](results/certificates.csv) · [Counts by tolerance](results/math.json) · [Width ablations](results/gpu_ablations.csv) · [Internal AI-assisted check](REVIEW.md)

## GPU validation

### Initial comparison and stronger controls

Each panel starts with eleven widths, three splits per width, b = 1 and q = 7. R uses conventional determinant, grid and boundary checks. F adds the previous ATG calculation. S adds the proposed test to F. C is an oracle that already knows the S schedule and replays it. Every arm deduplicates widths. The initial [plan](PROTOCOL.md) fixes the primary contrast F/S. We subsequently tested a faster conventional split-K kernel, integer checks inside the clock, then a single range certificate. These are exploratory follow-ups.

| Tight budget 1/1024 | R widths | F widths | Prior + clean subtable | Prior + coarser bound | S widths |
|---|---:|---:|---:|---:|---:|
| n = 19 | 9 | 9 | 9 | 8 | 7 |
| n = 21 | 9 | 9 | 9 | 7 | 5 |

Median paired F/S wall-time ratios with an empty timing table follow. Values above one favor S. The two estimates in each cell use seeds 18337 and 41047 in order. The linked CSVs provide 95% intervals and paired differences for every condition.

| Screening per proposal | n = 19 | n = 21 |
|---|---:|---:|
| [PyTorch INT8](results/gpu/comparisons.csv) | 1.139 / 1.140 | 1.439 / 1.438 |
| [Split-K INT8](results/fast/comparisons.csv) | 1.031 / 1.043 | 1.410 / 1.409 |
| [Split-K with integer checks](results/verified/comparisons.csv) | 0.923 / 0.935 | 1.398 / 1.397 |

At n = 21 the faster kernel brought F from roughly 131 ms to 17.5 ms. That difference belongs to conventional CUDA engineering. Within the faster backend, S took 12.42 and 12.45 ms. C took 12.24 and 12.21 ms. Given the same schedule, adding the mathematics costs time. Its value lies in finding a justified schedule. Per-proposal integer checking erased the small-panel savings.

### Same final width keys

The final test groups by K and gives all methods the opportunity to try balanced splits first, stop at the first survivor, and consolidate tolerances. **Early** applies the new verified cutoff before GPU work. **Late** measures all prior survivors and applies the same cutoff afterward. Both include the cost of the proof. Their final keys agree in every paired trial. Each run measures its own latencies, so the stored values naturally fluctuate. Both arms use the same per-width kernel and inputs.

| Tight budget, empty table | Seed | Late ms | Early ms | Late / early [95% interval] | Rank / early [95% interval] |
|---|---:|---:|---:|---:|---:|
| n = 19 | 18337 | 3.107 | 2.959 | 1.061 [1.020, 1.076] | 1.026 [1.009, 1.046] |
| n = 19 | 41047 | 3.149 | 2.975 | 1.048 [1.027, 1.079] | 1.008 [0.978, 1.043] |
| n = 21 | 18337 | 17.624 | 12.378 | 1.421 [1.410, 1.431] | 1.412 [1.404, 1.413] |
| n = 21 | 41047 | 17.680 | 12.420 | 1.424 [1.416, 1.426] | 1.414 [1.407, 1.418] |

At n = 21 the screen dropped K/d = 1, 1.25, 1.5 and 1.75. It kept 2 through 3 by 0.25. Packed input payload fell from 1,509,949,440 to 1,048,576,000 bytes and integer multiply-accumulates fell from 9,663,676,416 to 6,710,886,400. Both decrease by 30.56%. Payload excludes scratch and caching effects. Physical memory traffic was not measured. The split-K backend executes two kernels per profile, so this removes eight kernel launches.

**Negative controls.** At n = 19 one rank comparison interval crosses one. At either size the loose budget and shared table still require nine widths. At n = 21 their late/early ratios range from 0.999 to 1.004. With a populated timing table all methods execute zero GPU jobs. For the tight large panel, early then costs 0.144–0.149 ms against 0.065–0.066 ms for the previous screen. Reuse the prior decision if the contract and timing table are unchanged.

[All range comparisons](results/shapes/comparisons.csv) · [Per-trial width lists and timings](results/shapes/trials.csv) · [Environment](results/verified/run.json)

### What was measured

For fixed j,l the [benchmark](profile_gpu.py) takes a 32 × 8 tile using packed [A(i,j), C(i,l)] and [B(k,l), D(j,k)] features. Inputs are resident synthetic INT8 values in [−8,8]. INT32 accumulation is safe since 64K < 2³¹ here. Taking the low eight bits gives residue codes in half units. [tile.cu](tile.cu) parallelizes 512-channel partial products and reduces them. See [NVIDIA's PTX reference](https://docs.nvidia.com/cuda/parallel-thread-execution/index.html#warp-level-matrix-instructions-mma) for the matrix instruction. Each backend was checked against 1,112 CPU entries including 983 that wrapped. All 48 complete probe tile hashes agreed across the PyTorch, split-K and verified runs.

One CUDA-event measurement per missing width is recorded in each trial. The wall clock covers selection, scheduling, launches, synchronization and reading results. An empty table still uses a warmed CUDA context. Initialization, kernel compilation, input construction, packing, memory allocation and prior-table setup are outside the clock. No training, feature generation or full retrieval table enters the measurement. Synthetic features test arithmetic and cost. They do not demonstrate task quality.

Three warm-up blocks precede 21 paired timed blocks per condition per seed. Panel, method and width order were randomized, with common width priority within each block. Intervals are percentile intervals from 4,000 resamples of the paired ratios. Times are separate medians. Ratios are medians of paired ratios. These descriptive intervals omit multiplicity correction and variation between devices. The range comparison followed inspection of the per-proposal results.

## Reproduction

For a CPU-only verification, use the first command above. To rebuild individual derived files, run the following in a working copy. Preserve original line endings for the protocol and recorded source hashes.

~~~sh
python -B validate_math.py
python -B verify_witnesses.py
python -B analyze_gpu.py results/gpu
python -B analyze_gpu.py results/fast
python -B analyze_gpu.py results/verified
python -B report.py
~~~

For fresh hardware measurements use separate empty output paths. The captured environment used Windows, Python 3.15.3, NumPy 2.5.5, PyTorch 2.15.0+cu132, CUDA 13.2 and NVIDIA driver 616.92. The PyTorch path requires CUDA and torch._int_mm. The custom path uses Windows nvcuda.dll and PyTorch's NVRTC DLL, SM 80 or newer with compiler support, and one current device. Only SM 89 was tested. The original GPU metadata predates the backend and inline verification flags and uses their defaults.

~~~sh
python -B profile_gpu.py --out fresh/torch
python -B analyze_gpu.py fresh/torch
python -B profile_gpu.py --backend splitk --out fresh/fast
python -B analyze_gpu.py fresh/fast
python -B profile_gpu.py --backend splitk --verify --out fresh/verified
python -B analyze_gpu.py fresh/verified
python -B shape_search.py --out fresh/shapes
~~~

The last command also calculates the range comparisons. The CPU replay checks the archived observations independently of CUDA. Timing values will vary on a new run.

## Attribution and unresolved questions

The incremental screening decision combines an arithmetic congruence with ordinary geometry and an elementary support count. q enters the new rule only through q ≥ 1. This experiment cannot assign separate speed gains to each ingredient or demonstrate a benefit from increasing q. The ablations establish an increment over the tested alternatives, with no claim of optimality over all possible conventional filters.

For the narrow task of building a calibration table, earlier application of this conditional ATG-derived bound saved measurable work on the larger tight panel. For **repeated AI inference the classification remains 6, inconclusive**, for this follow-up. The original inference experiments are preserved separately. A one-time saving of about 5.2 ms would contribute only about 5.2 microseconds per request if spread over 1,000 requests, assuming a rebuild once per 1,000. That is an illustration of amortization.

- The argument depends on the cited preprint statements and has received only internal AI-assisted checking. No external validation of this extension is claimed.
- Finding a feasible full model among the remaining widths is open. At n = 21 the target alone has 2⁸⁴ entries. The experiment never materializes it.
- The proof requires a global error budget, quantized final output and a specific two-bank factorization. Top-1 accuracy, sampled losses, arbitrary floating-point activations and ordinary repeated requests do not supply these hypotheses.
- A different classical lower bound, prior calibration cache or different profiling policy could remove the measured advantage. The next substantive test would pair a realizable structured model with a fresh workload and a second device.
