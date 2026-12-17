# V4 · Can modular arithmetic make exact retrieval smaller?

**Yes for the factor arrays. Direct equality still wins on the GPU.** On 7-bit fields, packing the factors into bits and then reducing the number of channels improved dense parity lookup by 1.15–1.23× on the broad query panel. Both implementations used the same packed CUDA kernel. Direct equality took less time than either. The incremental benefit comes from modular linear algebra. No speedup is attributed to arithmetic tensor geometry (ATG).

[Mathematical argument](MATH.md) · [Exact count algorithm](METHOD.md) · [Seven-bit proof](SEVEN.md) · [Experiment plan](PROTOCOL.md) · [Decision and timing files](results) · [Earlier retrieval study](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/blob/11e5c2013df3317ae07cfd06d7088f62c4ac6867/retrieval/README.md)

![Logical widths at several sizes and measured 7-bit parity latency](results/overview.svg)

## What changed

The V3 model attached one channel ID to each pair of high labels. V4 allows many signed features per pair. Each bit of the equality predicate can be expressed as a sum of two terms with different pairings. Multiply the identities across bits, then send each product term to the pairing it uses most. We call this the majority split. Because the target is literally the product of per-bit equalities, this step has a tensor-power justification independent of any inference batch.

The two matrices have integer factors and their sum must equal the desired equality indicator modulo 2ᑫ for every input. In V4 the numerical error allowance is **zero**. Ordinary majority factors produce the exact raw score. Modular factors may produce a different raw integer. The correction is essential. For instance, at n=5 and q=1 the reduced factors missed the raw target at 4,552 of 1,048,576 entries, yet their decoded answers were all correct.

## Widths we can prove

Each number below is the channel count **per bank**. Two banks are used. The fixed minimum applies to integer factors realizing the two specific majority matrices modulo the indicated modulus. It is an upper bound on the unrestricted design problem.

| Field bits | V3 exact | Ordinary majority | Fixed minimum mod 2 | Mod 8 | Mod 128 |
|---|---:|---:|---:|---:|---:|
| 5 | 256 | 106 | 66 | 101 | 106 |
| 7 | 4,096 | 1,156 | 576 | 1,136 | 1,156 |
| 21 | 1,099,511,627,776 | 28,247,379,436 | 2,495,375,828 | 10,997,887,436 | 26,500,051,729 |

At 21 bits and modulus 128, changing the construction accounts for a 38.92× reduction. Modular elimination removes a further 6.19% of the ordinary majority width. Together these changes give **41.49× fewer logical channels** than V3. The 21-bit calculation works with verified direct sums of matrices, with the largest final summand having 64 coordinates. No 21-bit dense arrays were materialized or timed. The new total width at that modulus is still about 8,424 times the largest width used in the [calibration test](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/blob/11e5c2013df3317ae07cfd06d7088f62c4ac6867/calibration/README.md). V3 itself can use sparse keys, so a ratio of channel counts gives no latency ratio.

### How far the claim extends

- [Calculation by active blocks](results/fixed.csv). The post-protocol refinement computes exact minima for the fixed matrices by verified changes of basis modulo 128. It agrees with 87 direct small-matrix comparisons and a separate [parity recurrence](gf2check.py). The earlier [bounded-size pass](results/widths.csv) gives upper bounds where its exact flag is zero.
- [Limits on rearranging terms](MATH.md). Even allowing non-symmetric integer splits of these binary products, at least 2,147,483,648 total channels are needed at n=21. For coefficients depending only on the number of factors of each kind, majority has the best asymptotic order up to constants for fixed q.
- [Seven-bit parity](SEVEN.md). A counting argument gives a total minimum of 1,152 among integer allocations of these product terms, including non-symmetric ones. The [executable checks](seven.py) verify the finite counts used by the argument.
- [Counterexample to a broader claim](results/perturbations.csv). At n=21 modulo four, reallocating the two central layers with weights 2 and −1 lowers the per-bank count from 4,382,632,974 to 4,350,386,710. Thus fixed-bank optimality does not imply optimality over all assignments.

The exact direct-sum calculation, alternative allocations and lower-bound arguments are exploratory extensions added after the initial design. They have received internal AI-assisted checks only. This is neither an external peer review nor a claim of priority.

## Measured CUDA results

The factor implementations load the two required feature pairs and compute the sum of two signed dot products. The byte kernel uses signed INT8 operands and INT32 accumulation. The parity kernel packs 32 channels per word, combines products with XOR and counts bits. Each query has one warp. The direct, sparse and binomial formula controls use one thread per query. Each arm launches one pre-captured kernel with resident inputs and outputs. Every launch was checked against direct equality outside the timer.

The table reports **ordinary majority time divided by reduced majority time** on the 7-bit broad panel at modulus two. Brackets are descriptive 95% paired bootstrap intervals. Ratios above one favor the reduced representation.

| Campaign | Seed | Byte factors | Both bit-packed | Packed reduced / direct |
|---|---:|---:|---:|---:|
| First | 52813 | 2.398 [2.356, 2.436] | 1.199 [1.135, 1.255] | 2.983 |
| First | 92761 | 2.312 [2.165, 2.375] | 1.234 [1.092, 1.273] | 1.649 |
| Repeat | 52813 | 2.377 [2.282, 2.398] | 1.152 [1.007, 1.216] | 3.085 |
| Repeat | 92761 | 2.229 [2.003, 2.315] | 1.232 [1.138, 1.328] | 1.725 |

The packed arrays shrink from 9,699,328 to 4,718,592 bytes including padding. A simpler modular cover also reaches 576 channels. Its paired intervals against elimination all include one on this panel. There is no demonstrated timing benefit from elimination over the cover here. At 7 bits modulo 128 all three majority methods use 1,156 channels and the measured broad-panel byte ratios are near one. At 5 bits the parity byte ratios are also near one despite the smaller arrays.

**Setup is substantial.** First-campaign 7-bit reduced parity arrays took about 675 ms to build, then 29 ms to pack and upload. Wall times for one 32,768-query batch were about 0.10–0.16 ms with packed reduced arrays, versus 0.054–0.064 ms for direct equality on the first broad panel. The setup observations are individual measurements with shared intermediate caches and fixed build order. They should not be interpreted as controlled build-speed estimates. Physical DRAM traffic was not measured.

[First trial records](results/timing/trials.csv) · [Paired comparisons](results/timing/comparisons.csv) · [Memory and setup](results/timing/setup.csv) · [Repeat records](results/repeat/trials.csv) · [Repeat comparisons](results/repeat/comparisons.csv) · [Environment](results/timing/run.json)

### Conditions and limitations

Two seeds, two sizes, three moduli and two input panels were measured twice on the same RTX 4060 Laptop GPU. The broad panel mixes independent labels, exact positives, single-bit misses and cases designed to exercise cancellation. The repeated panel tiles 128 queries. Both have 32,768 positions per launch. The 4,800 launches per campaign include three warm-ups and 21 paired timed rounds per condition, with randomized arm order. The repeat uses the same schedule and inputs. These are 8,400 timed launches across both campaigns. Repeated positions are not statistically independent observations.

Wall time includes graph replay, CUDA event recording and synchronization. Graph capture, generation of queries, compilation, setup and copying back results for validation are excluded. Event times are also saved. Each interval resamples paired trial ratios 4,000 times. Estimates describe this device and workload, without a multiple-comparison adjustment. Absolute latency varied across seeds. This benchmark isolates a retrieval operation. It does not run the handwritten-digit encoder or estimate end-to-end neural throughput.

## What role does ATG play?

The target and pairing contract come from the [earlier mathematical audit](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/blob/11e5c2013df3317ae07cfd06d7088f62c4ac6867/calibration/THEORY.md). The general geometric and arithmetic screens and the conventional rank test correctly left all 70 feasible fixed-width cases open. They made no choice of factor arrays. The new construction, integer divisibility argument and count algorithm use conventional algebra. GPU packing is conventional engineering. Neither the width theorem nor the dense lookup speed ratio establishes an ATG-specific gain. Use direct comparison whenever the labels are available and equality is the only task.

## Reproduce

Run from this directory with Python and NumPy. The recorded versions were Python 3.15.3 and NumPy 2.5.5. The independent GF(2) check uses only the standard library. No GPU or network access is necessary to replay the archive.

~~~sh
python -B gf2check.py
python -B verify.py --quick
python -B verify.py
~~~

Full verification rebuilds the explicit factors, checks their packed hashes, replays all modular counts, validates the schedules and output digests, and regenerates the summaries and figure. Quick mode skips the large factor arrays. For an example use the following from this folder.

~~~python
from factors import build
i, j, k, l = 6, 9, 6, 9
n, q = 5, 1
d = 1 << n
a, b = build(n, q, 'reduced', 0)
c, e = build(n, q, 'reduced', 1)
first = a[i*d+j].astype('int32') @ b[k*d+l]
second = c[i*d+l].astype('int32') @ e[k*d+j]
assert (int(first) + int(second)) % (1 << q) == int(i == k and j == l)
~~~

To repeat the GPU measurements, use Windows, CUDA PyTorch with its NVRTC DLL, an NVIDIA driver and a compiler supporting the device. The implementation was tested with PyTorch 2.15.0+cu132, CUDA 13.2 and driver 616.92 on SM 89. Use a new directory for each run.

~~~sh
python -B benchmark.py --out fresh
python -B analyze.py fresh
~~~

The raw observations are included. The benchmark regenerates the arrays and verifies each output. The code uses the previously published [rank and ATG filters](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/blob/11e5c2013df3317ae07cfd06d7088f62c4ac6867/calibration/bounds.py) and [integer verifier](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/blob/11e5c2013df3317ae07cfd06d7088f62c4ac6867/calibration/certificates.py). The local version index links the earlier experiments.
