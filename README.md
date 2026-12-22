# Arithmetic tensor geometry for repeated inference

## V18 · Below three halves on the eight-reader grid

**A mathematical result for review.** Under the cited ATG theorems, V18 proves a loss coefficient of **1.499815694790056** on the specified eight-reader grid, for every admissible numerical error and every integral modular lift. The general three-halves question remains open.

A simpler subset construction already resolves the last first-choice comparison. The price certificate favors **g64 over g256 in group 354**. All 288 fresh groups now have certified first choices per policy. The older evaluation medians favor g256 in nine of the ten group 354 cases. This study reports no new GPU measurements or speedup.

[Latest study](v18/README.md) · [Nine-page preprint](v18/ATG-V18.pdf) · [Subset construction](v18/PROOF.md) · [Grid theorem](v18/CROSSING.md) · [Decision replay](v18/REPLAY.md) · [Review questions](v18/AUDIT.md) · [All versions](VERSIONS.md)

Run `python -B -I -S v18/verify_crossing.py` to check the grid inequalities or `python -B -I -S v18/run.py` for the full offline reconstruction with standard Python 3.10 or newer. External mathematical review remains pending.

---

## Earlier studies

The sections below describe the results and open questions at publication time.

## V17 · How far does the hidden XOR proof extend?

On the eight-reader grid, V17 reduces the loss coefficient from **1.581518 to 1.509690** for every admissible numerical error and integral lift, assuming the cited ATG results. Lower is better. For one specific hidden XOR error pattern, the stronger parity argument gives **1.3088452 at 5,000 copies** and **1.300135 in the limit**. That pattern need not describe the optimizer.

The new unrestricted bound tightens **5,941 of 8,440 intervals** and resolves 128 comparison records, representing 11 distinct input and plan pairs. No certified winner changes. V17 also corrects the geometric justification for 88 V16 bounds. All earlier research files remain intact.

**Open question.** Group 354 needs a coefficient below about 1.505036494 to certify its first choice. V17 shows why tuning the current three-wire estimate cannot reach that cutoff. The next question is whether the readers can use their shared information to correct errors when the error locations remain hidden. The general three-halves conjecture remains open.

[V17 study](v17/README.md) · [Eight-page preprint](v17/ATG-V17.pdf) · [Unrestricted proof](v17/MARKERS.md) · [Method limitation](v17/BARRIER.md) · [Conditional bounds](v17/CONTEXTS.md) · [Review questions](v17/AUDIT.md) · [All versions](VERSIONS.md)

Run `python -B -I -S v17/verify_lemma.py` for the standalone finite calculation or `python -B -S v17/run.py` for the full replay. Both checks run offline with standard Python 3.10 or newer. External review remains pending. This study reports no new GPU measurements.

## V16 · A stronger price bound for a common reader

A new interpolation argument lowers the certified loss coefficient on the eight-consumer direct grid to **1.581518**. It covers arbitrary integral lifts. The proposed 1.5 bound remains open.

Of 8,440 price intervals, **6,189 tightened**. No certified decision changed. All 556 archived winners remain fixed. The fresh price and hardware-plus-price policies each resolve 287 of 288 prefixes. Group 354 is the remaining case. The study uses stored evidence and makes no new GPU performance claim.

[V16 study](v16/README.md) · [Derivation](v16/RELAY.md) · [Stress tests](v16/STRESS.md) · [Decision replay](v16/DECISIONS.md) · [Versions](VERSIONS.md)

Run `python -B v16/run.py` from a complete checkout to regenerate all 36 result files offline. Add `--baseline` with NumPy installed to repeat six checks from V15.

## V15 · Does the arithmetic price change a decision?

**The last 36 archived winners are resolved. All 556 retain their original choice.** A new bound uses a site that reads every shared label. A separate proof gives the exact minimum of 2.5 for the three-bit equilateral example, allowing arbitrary cancellations.

A controlled experiment on an RTX 4060 Laptop GPU found a batch-size crossover between 128 and 256 threads for the specified depth-8 mix. The exact arithmetic and Euclidean scores coincide on all 33,000 candidate rows. No distinct arithmetic speedup was demonstrated.

[V15 study](v15/README.md) · [Common-reader proof](v15/TRACES.md) · [Triangle proof](v15/TRIANGLE.md) · [GPU results](v15/ENGINEERING.md) · [Archive audit](v15/ARCHIVE.md) · [Versions](VERSIONS.md)

![Batch size effect and separate pattern estimates](v15/figures/crossover.svg)

Run `python -B v15/run.py` with NumPy to reproduce the released results offline. V6 remains the engineering baseline and all archived study folders are preserved.

## V14 · Can a lower arithmetic price save communication?

**The mathematics improved. Ordinary packing still wins the operational comparison.** A new bound for arbitrary shared-label tensors settles 4,004 more price comparisons and 3,847 more combined comparisons. Conventional pairing is optimal for two overlapping binary labels and for a wider class of relabeled products. The general unrestricted problem remains open.

[V14 study](unrestricted/README.md) · [Price bound](unrestricted/BOUND.md) · [Joint optimality](unrestricted/joint/README.md) · [CPU experiment](unrestricted/operations/README.md) · [V13 audit](unrestricted/AUDIT.md) · [Versions](VERSIONS.md)

![Unresolved comparisons and the relative CPU cost of streamed pairs](unrestricted/comparison.svg)

Run `python -B unrestricted/run.py` with NumPy for the V14 replay. No GPU tests were added. V6 remains the verified engineering baseline.

## V13 · Can arithmetic change a winner at 26 fractional bits?

**Yes, under a changed representation contract.** In 24 synthetic query patterns, `g64` wins under exact, numerical-only and modular-only reconstruction. With both errors and one decoder, `g256` beats all nine rivals, even when they may choose arbitrary admissible tensors. A conventional paired representation selects the same winners.

[V13 study](price_feasibility/README.md) · [Worked example](price_feasibility/CHALLENGE.md) · [Proof](price_feasibility/THEOREM.md) · [Independent checks](price_feasibility/CHECKS.md) · [V6 equality](separability/AUDIT.md) · [Versions](VERSIONS.md)

![24 synthetic switches and the limits on earlier panels](price_feasibility/switch.svg)

The verified V6 implementation still gives identical prices. The new result concerns the auxiliary tensor objective and establishes no GPU speedup. Run `python -B price_feasibility/run.py` for all CPU checks.

## Previous studies

[Precision bounds](precision_bounds/README.md) · [Global decoding](composition/README.md) · [Phase III audit](PHASE_III.md) · [V6 baseline](PHASE_II.md) · [Conventional work](dispatch/README.md) · [Original study](RESULTS.md)

<details>
<summary>Read the V1 through V12 research summaries and reproduction notes</summary>

## V12 · How much precision would recover the first archived changes?

**Eleven corrected labels require at least 39 fractional bits for the targeted rank. A 52-bit code works.** At 17 labels the minimum is exactly 52. The original arithmetic theorem and two determinant calculations give complementary bounds.

[Study](precision_bounds/README.md) · [Proof](precision_bounds/PROOF.md) · [Candidate calculations](precision_bounds/BRIDGE.md) · [Independent tests](precision_bounds/REVIEW.md) · [Versions](VERSIONS.md)

![Limits on the precision needed for two changes of ordering](precision_bounds/limits.svg)

One decoder can reproduce the two V9 price changes in principle. The first reversal requires about 179 billion fractional bits to match its rank. These are symbolic witnesses. An ordering alone might need less. There is no demonstrated GPU gain. Run `python -B precision_bounds/run.py` for the offline checks.

## V11 · How many corrections can share one decoder?

**Ten is attainable. Eleven is excluded at 26 fractional bits** for the source-cut rank of the V9 constructions. This is a direct application of the arithmetic rank theorem. We tested 5,560 candidate traces. The first archived reversal with independent decoding requires more rank reduction than this global contract permits. Other representations with a different rank could still make the same choice.

[Study](composition/README.md) · [Source-cut proof](composition/CUT.md) · [Product construction](composition/PRODUCT.md) · [Joint coding and storage](composition/GROUPS.md) · [Versions](VERSIONS.md)

![Precision for independent and joint constructions, with the sharp source-cut threshold](composition/precision.svg)

The tested grouped encodings kept all rankings unchanged. They give no evidence of a GPU speedup. Run `python -B composition/run.py` to regenerate the new CPU results offline.

## V10 · One global error budget

**All 25,020 plan pairs keep their order on 556 trace inputs.** This includes the two inputs that changed winners with independent local decoding in V9. The proof covers a bounded number of numerical corrections across the entire tensor, with arbitrary modular terms. It leaves dense relative errors open.

Small tensors behave differently. One correction reverses a three-site placement, and the optimum of the joint spectral price can disagree with a conventional path optimizer. A conventional calculation targeting the same objective reproduces the optimum.

[Study and limits](global_error/README.md) · [Global bound](global_error/BOUND.md) · [Two-label proof](global_error/TWO_LABELS.md) · [Review guide](global_error/REVIEW.md) · [Versions](VERSIONS.md)

![One correction can reverse a small placement without changing the trace rankings](global_error/global.svg)

Run `python -B global_error/run.py` for the full CPU study or `python -B global_error/independent.py` to check the trace bounds using standard-library Python. The V6 baseline remains unchanged. There is no demonstrated arithmetic GPU speedup.

## V9 · Can arithmetic change the plan on a V6 input?

**A single swap of two rows changes the joint planner’s winner while all ten V6 feature vectors stay identical.** This requires a different error contract with independent local decoding. A fitted conventional rule also reproduces the switch. On 384 additional workloads, a simpler rule frozen before the test matched all 17,280 pair comparisons in both scoring modes. The original exact V6 arithmetic and Euclidean scores remain identical.

[Trace study](trace_study/README.md) · [Swap proof](trace_study/SWAP.md) · [Methods and limits](trace_study/METHOD.md) · [Raw results](trace_study/results) · [Versions](VERSIONS.md)

![Effect of the correction budget and the swap of two rows](trace_study/budgets.svg)

Run `python -B trace_study/run.py` to regenerate this study offline with Python and NumPy. The mathematical choices were checked on the CPU. There is no new GPU performance claim.

## V8 · Does the rank reduction save storage?

**The 14-channel result is mathematically real. Ordinary packing still wins on separate-field storage.** Preserving every vector of sixteen four-bit integers needs four 32-bit words for 14 independently coded linear outputs, three for 15 outputs and two for the original 16. Joint coding brings the rank-reduced construction back to two words. These are exact counts under the specified decoder and message format. They do not predict GPU runtime.

[Storage study](transport/README.md) · [Proof](transport/PROOF.md) · [CPU codec](transport/codec.py) · [Review guide](transport/REVIEW.md) · [Versions](VERSIONS.md)

![Minimum storage at fixed error budgets and the effect of joint coding](transport/storage.svg)

Use `python -B transport/run.py` from the repository root to verify the new study offline. Python and NumPy are sufficient. The V6 GPU baseline remains frozen.

## V7 · Phase III

**Can arithmetic change which tensor plan wins?** Yes, under a different error contract. For the verified V6 planners the scores coincide identically. [Read the Phase III conclusion](PHASE_III.md).

## Arithmetic separability

The V6 algebra and all 7,650 pairwise comparisons agree. A three-site example reverses the winning placement only with joint numerical and modular corrections. For a separate 16-symbol identity, a rank bound from the ATG manuscript certifies the optimal 14-channel construction under a fixed decoder. Conventional algebra gives the same answer. The original GPU planner stays paused.

![Exact and joint costs for the smallest strict reversal and the separate channel bound](separability/comparison.svg)

[Audit and data](separability/README.md) · [Proof](separability/PROOF.md) · [Rank and decoding](separability/RANK.md) · [Interactive model source](separability/explore.html)

## Independent conventional development

Spreading a 256-pair sample over the input reduces sensitivity to a biased prefix. Across 144 archived cases the number of choices more than 5% behind the best four-bit layout fell from 33 to 18. A uniform sample gave 12 at the initial seed. Neither ordering held universally. This is a retrospective replay with new CPU selection costs.

[Sampling and adverse inputs](dispatch/README.md) · [Code](dispatch/selector.py) · [Results](dispatch/results/summary.csv)

## Reproduce V7 offline

Use a recent Python with NumPy. These commands run on CPU.

```sh
python -B separability/run.py
python -B dispatch/run.py
python -B phase2/verify.py --legacy
```

[Verified V6](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/90ec8c1bf306a4b9fc61a7eea06eef008b601479) · [Version history](VERSIONS.md) · [Run the score evaluator](phase2/README.md)

## V6 · Phase II

**Did arithmetic tensor geometry (ATG) improve GPU inference?** We found no measurable advantage over the strongest conventional controls in Phase II. The practical improvements came from conventional storage and search choices. [Read the concise research report](PHASE_II.md).

[Run the score evaluator](phase2/README.md) · [Research branches and legacy snapshots](VERSIONS.md)

Use `python -B phase2/verify.py` with NumPy to replay the Phase II evidence offline. Add `--legacy` to check all earlier versions.

## Branch A · Conventional GPU optimization

Four-bit packing was most effective with 24-bit codes. In 24 cases at this depth the median GPU kernel speedup was **1.79×**, falling to **1.06×** with transfers. A new symmetric layout and a simple input rule produced another **1.089×** over the packed kernel in a separate panel. We found no comparable gain for the complete image-to-score pipeline.

![Kernel and transfer-inclusive ratios across batch sizes](packing/overview.svg)

[Packing and scaling](packing/README.md) · [Candidate recall and verification cost](packing/MATCHING.md) · [Raw layout results](packing/adaptive)

## Branch B · ATG-guided placement and execution

After a synthetic pilot, we tested ten packed CUDA plans with identical output precision. The combined rule and a conventional check for duplicate requests both finished within 5% of the fastest plan in **87 of 96** fresh cases. Projecting the geometric price onto a line reproduced a weighted count of distinct cells. The arithmetic and Euclidean rules agreed on every exact-score ranking.

![Held-out planning quality and measured startup](planning/overview.svg)

[Planner report](planning/README.md) · [Mathematical audit](planning/AUDIT.md) · [Related work](planning/RELATED.md) · [Model and limitations](planning/MODEL.md) · [Live startup results](planning/results/live)

## Earlier studies

[V5 learned scores](scores/README.md) · [V4 factors](majority/README.md) · [Working model](retrieval/README.md) · [Calibration study](calibration/README.md) · [Original inference](RESULTS.md) · [Versions and legacy snapshots](VERSIONS.md)

## V5 · Learned scores for handwritten pairs

We learned three small similarity tables and tested a score that rewards digit matches in the original order and penalizes swaps. Packing the tables into four bits per entry preserved every tested full-precision score. For 65,536 held-out queries with 24-bit codes, the resident CUDA kernel ran **2.37× faster** in the first comparison and **2.38× faster** in a second run. Gains were smaller for 21-bit and 27-bit codes. This is a conventional storage optimization measured on one RTX 4060 Laptop GPU.

For a separate two-bank representation problem, the geometric bound excluded **31 additional cases out of 108** at 26-bit output precision beyond the basic rank control. All require the complete code space. The extra exclusions disappeared on the observed test catalogs and under the tested feature-rank limits. The ordinary no-wrap geometry also covered those 31 cases when modular lifts were forbidden.

![V5 mathematical exclusions and direct CUDA timings](scores/results/overview.svg)

[Report and limitations](scores/README.md) · [Derivation](scores/THEORY.md) · [Reproduction](scores/METHOD.md) · [Raw results](scores/results)

Run `python -B scores/verify.py` with NumPy to replay the decisions, expected GPU outputs and paired timing analysis offline.

## V4 · Exact modular factors

The V4 construction allows many active channels per pair. At 21 bits and modulus 128, each bank needs **26,500,051,729 logical channels** for the specified split. That is 41.49× fewer than the V3 exact construction. This is a mathematical comparison. The dense GPU measurements use smaller fields.

On broad 7-bit parity inputs, reducing both banks from 1,156 to 576 channels gave **1.15–1.23×** faster dense lookups when both methods used packed bits. Direct equality remained faster. The factor savings come from conventional modular algebra. The ATG screen did not select these factors.

![How logical widths and actual GPU times compare across exact representations](majority/results/overview.svg)

[Full report](majority/README.md) · [Proof and limits](majority/MATH.md) · [Independent rank check](majority/gf2check.py) · [Raw results](majority/results)

Run `python -B majority/verify.py` with NumPy to replay the calculations and both CUDA timing analyses offline.

## V3 · Testing a working retrieval model

A frozen digit classifier reads handwritten identifiers for a 21-bit equality check. Within this restricted family, the [collision proof](retrieval/COLLISIONS.md) determines the minimum width exactly. ATG changed **zero of 196** decisions after that check. The large timing benefit came from caching predictions for a fixed catalog of known images.

The approximate head met its global error limit. On a deliberately targeted stream it falsely matched **731 of 1,024 unequal queries** after recognition. The exact head rejected all of them. This stress case illustrates the risk of using a global error budget alone to judge task quality.

![Accuracy by stream, with paired online timing ratios for the two exact implementations](retrieval/results/overview.svg)

[Report](retrieval/README.md) · [Test protocol](retrieval/PROTOCOL.md) · [Raw data](retrieval/results/device) · [Three-query example](retrieval/demo.py)

Run `python -B retrieval/verify.py` from the repository root with NumPy for a CPU replay. For a minimal counterexample use `python -B retrieval/demo.py`.

## V2 · Screening before calibration

On one RTX 4060 Laptop GPU, testing a width bound before calibration reduced **nine profiles to five** for 21-bit fields at relative error 1/1024. Applying the same test afterward kept the same five width keys. The median wall times fell from **17.62 to 12.38 ms** and **17.68 to 12.42 ms** across two seeds. The paired late/early ratios were 1.421 [1.410, 1.431] and 1.424 [1.416, 1.426] with 95% bootstrap intervals.

![Two seeds show shorter calibration under the tight tolerance and little change for the loose and shared panels](calibration/overview.svg)

This exploratory test profiles synthetic INT8 tiles for a particular fixed-point retrieval problem. The savings come from skipping profiles. Both schedules use the same CUDA kernel. The looser budget and the shared timing table saved zero profiles. With timings already cached, checking the new bound added overhead compared with the previous screen.

The new bound added zero exclusions on the original 2,448 settings. It ruled out another 2,533 candidates on an exploratory grid of 28,512 deliberately chosen settings. A surviving candidate still needs a feasible implementation.

Run `python -B calibration/verify_release.py` from the repository root for an offline CPU replay. See the [width planner](calibration/plan.py), [raw observations](calibration/results/shapes/trials.csv), [all comparisons](calibration/results/shapes/comparisons.csv) and [offline charts](calibration/report.html). Download the HTML file to use its controls.

## Original experiments

| Experiment | Main finding | Evidence |
|---|---|---|
| Repeated MNIST inference | The geometric and minimum-size selectors chose the same order in the four-mode model. No incremental ATG speedup was identified. | [Report](RESULTS.md) · [Paired estimates](results/aggregate.csv) |
| Fixed-point retrieval | Two rank tests excluded 392 of 1,224 reserved settings. An arithmetic rectangle inequality ruled out 38 additional settings under the stated assumptions. | [Derivation](SCREENING.md) · [Decisions](results/screening/decisions.csv) |
| Tensor powers | Trying k=2,3,4 added no exclusions beyond the rank tests and k=1 on the new panels. | [Review response](REVIEW.md) · [Detailed check](power_sensitivity.json) |

**Independent project.** This is AI-assisted exploratory research. Human peer review is open. The project is unaffiliated with the authors of the cited preprints. We welcome counterexamples and independent measurements through [GitHub issues](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/issues).

### Repeated neural inference

Three frozen classifiers, five input streams, three batch sizes and twelve configurations were tested on one RTX 4060 Laptop GPU. Two seeds produced 259,200 timed batch requests. A clean repeat used the same machine. All arms preserved reference class predictions. The conventional package was about 4× faster than eager evaluation across this mix after setup. The mixed workload includes intentional repeated batches. Short runs can favor eager execution because graph search and capture cost time.

The line score minimizes the sum of logarithms of temporary sizes. A conventional selector minimizes their sum. One adjacent swap changes only a single temporary, so the optima agree in this block. On the four-mode model the paired conventional/geometric ratios were 0.987 and 0.9995. The arithmetic check never received an eligible neural target. Physical DRAM traffic could not be measured.

![Four-mode scaling and matched comparisons](results/attribution.svg)

[Full results](RESULTS.md) · [Protocol](PROTOCOL.md) · [Measurement conventions](METRICS.md) · [Legacy planner](LEGACY.md) · [Offline dashboard](results/dashboard.html)

For the interactive charts, download or clone the repository and open results/dashboard.html locally. GitHub displays the HTML source.

### Original arithmetic screening

The [screening study](SCREENING.md) tests feasibility of a structured score table with two fixed input pairings, a fractional grid, a bounded numerical error and modular corrections. The earliest extra exclusion in the reserved panel occurs at 18 bits per field. A dense table would contain 2⁷² entries. These are symbolic decisions. They do not establish a GPU speedup or a bound on task accuracy. The cost of screening was measured separately on the CPU.

The [audit](AUDIT.md) separates Euclidean shared-label costs from the arithmetic extension. It explains why a batch of requests is generally different from a tensor power. The [earlier ablation](ARITHMETIC.md) tested a different panel with weaker controls.

## Verify the data

These commands run offline on Python 3.11+ using the standard library. Run from the repository root.

~~~sh
python -B test_screening.py
python -B check_powers.py
python -B validate_results.py
python -B check_tables.py
~~~

For fresh CPU timing use `python -B screening.py --out screening_rerun`. See [reproduction instructions](REPRODUCE.md) for rebuilding figures, running CUDA, downloading checksum-verified MNIST and trying new arms. The repository includes trained model parameters. It excludes original input images, local environments and account data.

## Sources and review

The mathematical claims are conditional on the results in [OpenAI, Arithmetic tensor geometry, December 11 edition](https://github.com/openai/math/tree/main/preprints/Arithmetic-tensor-geometry-December-11-2026) and [Pengbin Feng, Arithmetic Tensor Geometry and the Cost of Sharing Information, §14](https://arxiv.org/html/2612.21913v1#S14). The code checks specific formulas and applications. It does not verify the underlying proofs.

[AI mathematical review](review_math.md) · [AI methods review](review_methods.md) · [Corrections, open questions and review requests](REVIEW.md)

</details>
