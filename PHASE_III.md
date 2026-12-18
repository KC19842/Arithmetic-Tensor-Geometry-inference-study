# Phase III · Arithmetic separability and feasibility

**Decision.** Preserve V6 as the GPU baseline. Keep the ATG GPU implementation paused. There is an identifiable mathematical effect under a changed error contract, and a direct use of an arithmetic rank theorem. We have no evidence of superior decisions over matched conventional methods or an inference speedup.

[Verified V6 commit](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/90ec8c1bf306a4b9fc61a7eea06eef008b601479) · [V6 legacy branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/legacy/v6-phase-ii) · [Mathematical study](separability/README.md) · [Independent engineering](dispatch/README.md)

## 1. Why V6 agrees

The V6 [price function](planning/prices.py) specializes the [shared-label bound](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910) to zero numerical error and zero fractional bits. Both correction coefficients and the entropy vanish. For every candidate the returned arithmetic value is exactly the Euclidean price. A final modular reduction in the learned score does not change this auxiliary tensor.

The [candidate replay](separability/results/v6_candidates.csv) reproduced 1,340 archived candidates and reconstructed 360 on the live-study inputs. Every one of the [7,650 pair comparisons](separability/results/v6_pairs.csv) agreed, including 572 ties. The [audit](separability/AUDIT.md) separates exact equality, monotonicity at fixed penalties, clipping and differences caused by plan-dependent parameters. Workload diversity cannot break the V6 identity.

## 2. What separates

![Three-site and decoded identity experiments](separability/comparison.svg)

The smallest strict placement example in our one-label model has three sites and two symbols. Each placement can choose a representative on a quarter-unit grid. The total numerical error may occupy one grid step and the modular corrections are multiples of four. Exact, numerical-only and modular-only optimization each prefer (0,2,4) to (0,1,5), by 4 to 5. With both errors the optima become 2 and 1. Only the closest pair must remain coupled.

[Explicit matrices and proof](separability/PROOF.md) extend the construction to larger alphabets. Balanced projections of actual tensor powers plus the arithmetic theorem certify the minimum. The proof uses no inference-as-tensor-power assumption. [Independent tests](separability/results/small.json) cover all 65,792 residue classes in the two smallest binary tests. A [conventional completion](separability/conventional.py) found the same price in all 10,656 comparisons, including 888 strict improvements over an unsplit label.

The original arithmetic inequality alone can favor the wrong layout. A lower estimate can change while an attainable price stays fixed, or miss an actual reversal. Even the true spectral and minimum path costs favor opposite layouts in one 16-symbol case. See the [four-regime table](separability/results/regimes.csv) or open the [offline calculator](separability/explore.html) locally.

## 3. A direct ATG certificate

Consider a different task. Every vector of sixteen four-bit integers must survive a linear map, rounding and reduction modulo $2^{26}$ with five fractional bits. Under this contract the [two-error rank theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L424-L440) implies at least 14 linear channels. An explicit construction attains 14 and a determinant argument independently proves the bound.

Two verified representatives and standard packing each reproduced all **6,684,672** confirmation scores after decoding the static tables on CPU. An entrywise-correct control failed on **6,580,262** scores when combined values were decoded. See [raw score hashes](separability/results/score_replay.csv) and [the rank proof](separability/RANK.md).

At minimum error energy the rank-14 product must have a scaled entry of magnitude at least $2^{35}$. Its two integer factors fit in signed 32 bits and low-bit evaluation works. If the product itself must fit, a larger-budget rank-15 example is available. Ordinary nonlinear unpacking needs only two 32-bit words to transport the same 64 bits. Linear rank reduction gives no demonstrated hardware saving.

## 4. Conventional engineering

[V7A](dispatch/README.md) samples 256 lagged pairs throughout a query stream and leaves V6 untouched. On 144 existing device cases the sampled choices were over 5% behind the best four-bit layout 18 times, versus 33 for a prefix sample and 12 for uniform sampling. Across 64 additional seeds, stratified and uniform sampling both had a median of 15 losses. The fixed sample failed every deliberately targeted synthetic case. Selection and conversion costs can outweigh potential savings for short runs. These are CPU checks and a retrospective replay of old device timings.

## 5. Limits and next decision

- The one-step theorem covers a single shared label with at most one fractional grid unit of total error and $1\le b\le q$. Its exact optimum for arbitrary products of labels, larger errors or unrestricted $b>q$ is unresolved here.
- The 14-channel proof relies on a specified decoder and bounded inputs. The optimum under a signed 32-bit materialization cap with a larger error budget remains open. Arbitrary nonlinear scoring before decoding can violate the proof.
- The derivations are research arguments based on the cited preprints and exact checks. They have not received independent external peer review.
- There is no established reduction from V6's correlated table accesses to the new linear interface and no calibrated mapping from these mathematical prices to device cost. The most useful next test is a workload that genuinely requires this interface, with a conventional method given the same freedoms.

## Reproduction

Run these commands in the repository root with Python and NumPy. The first two recreate the independent V7 evidence. The third checks the release manifest and archived studies. All three work offline on CPU.

```sh
python -B separability/run.py
python -B dispatch/run.py
python -B phase2/verify.py --legacy
```

[Mathematical assumptions and proof details](separability/README.md) · [Recorded CPU timings](dispatch/results/cpu.csv) · [Checksums](SHA256SUMS.txt) · [Version history](VERSIONS.md)
