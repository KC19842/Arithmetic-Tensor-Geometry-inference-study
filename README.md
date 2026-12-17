# Arithmetic tensor geometry for repeated inference

**What does the mathematics add once ordinary optimizations receive the same opportunities?** This repository contains a controlled GPU experiment, a separate symbolic screening experiment and the raw observations behind both.

| Experiment | Main finding | Evidence |
|---|---|---|
| Repeated MNIST inference | The geometric and minimum-size selectors chose the same order in the four-mode model. No incremental ATG speedup was identified. | [Report](RESULTS.md) · [Paired estimates](results/aggregate.csv) |
| Fixed-point retrieval | Two rank tests excluded 392 of 1,224 reserved settings. An arithmetic rectangle inequality ruled out 38 additional settings under the stated assumptions. | [Derivation](SCREENING.md) · [Decisions](results/screening/decisions.csv) |
| Tensor powers | Trying k=2,3,4 added no exclusions beyond the rank tests and k=1 on the new panels. | [Review response](REVIEW.md) · [Detailed check](power_sensitivity.json) |

**Independent project.** This is AI-assisted exploratory research. Human peer review is open. The project is unaffiliated with the authors of the cited preprints. We welcome counterexamples and independent measurements through [GitHub issues](https://github.com/KC19842/atg-inference-study/issues).

## The GPU result

Three frozen classifiers, five input streams, three batch sizes and twelve configurations were tested on one RTX 4060 Laptop GPU. Two seeds produced 259,200 timed batch requests. A clean repeat used the same machine. All arms preserved reference class predictions. The conventional package was about 4× faster than eager evaluation across this mix after setup. The mixed workload includes intentional repeated batches. Short runs can favor eager execution because graph search and capture cost time.

The line score minimizes the sum of logarithms of temporary sizes. A conventional selector minimizes their sum. One adjacent swap changes only a single temporary, so the optima agree in this block. On the four-mode model the paired conventional/geometric ratios were 0.987 and 0.9995. The arithmetic check never received an eligible neural target. Physical DRAM traffic could not be measured.

![Four-mode scaling and matched comparisons](results/attribution.svg)

[Full results](RESULTS.md) · [Protocol](PROTOCOL.md) · [Measurement conventions](METRICS.md) · [Legacy planner](LEGACY.md) · [Offline dashboard](results/dashboard.html)

For the interactive charts, download or clone the repository and open results/dashboard.html locally. GitHub displays the HTML source.

## The arithmetic result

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
