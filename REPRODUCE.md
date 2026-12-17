# Controlled study of repeated AI inference

Start with the [findings](RESULTS.md), [offline dashboard](results/dashboard.html) and [mathematical audit](AUDIT.md). The dashboard embeds both seeds and works without a server. Keep the accompanying files together for raw-data links. The [arithmetic ablation](ARITHMETIC.md) has its own assumptions and decision tables.

The atg_gpu subfolder contains the required original source modules and checkpoints copied byte-for-byte from ATG-GPU-Inference.zip, SHA-256 3e742a7132eb66b4a780d73da4738ff2433758b065477c353f8ecd9ee1b137eb. The separate certificate.py is a historical exploratory implementation. See section 4 of AUDIT.md for its derivation. The study uses arithmetic.py for the finite screen.

## Reproduce

The recorded experiment used Windows, Python 3.15.3, NumPy 2.5.5, torch 2.15.0+cu132, driver 616.92 and an NVIDIA GeForce RTX 4060 Laptop GPU. A CUDA PyTorch environment with CUDA Graph support and nvidia-smi on PATH is needed for matching GPU runs. The original checkpoints are included. A new replication uses a new output directory and refuses to overwrite one. Avoid concurrent GPU loads. Do not run Python with -O.

For an extracted copy, use a compatible CUDA environment. For example, the following commands request the recorded versions from the respective package indexes and download the four SHA-256 checked MNIST files into the new replication. The dataset is excluded from the bundle.

~~~powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install numpy==2.5.5
.\.venv\Scripts\python.exe -m pip install torch==2.15.0+cu132 --index-url https://download.pytorch.org/whl/cu132
.\.venv\Scripts\python.exe -B reproduce.py --out ..\replication --download
~~~

Alternatively supply --data followed by the directory of the four original MNIST gzip files instead of --download. Filenames, download source and expected hashes are in [digits.py](atg_gpu/digits.py). Dataset loading verifies hashes every time. The benchmark uses frozen weights. To investigate training separately use modes.py --out retrained.npz with the dataset under data/. The original classifiers use atg_gpu/digits.py --data data --train --out retrained. Retraining can change rounding, weights and results. It is unnecessary for replication.

The launcher copies scripts and checkpoints, runs the synthetic validation before neural timing, tests CPU logic and counters, benchmarks both seeds sequentially, verifies raw data, runs the supplemental overlap test, and generates the CSVs, SVGs and dashboard. It leaves any unsuccessful run available for diagnosis. The launcher generates data and figures. The narrative reports describe the packaged measurements only.

**Offline verification** needs Python's standard library. These commands refresh verification reports from the recorded observations. They never time the GPU.

~~~powershell
python -B validate_results.py
python -B check_tables.py
python -B validate_results.py results/replication
~~~

To regenerate numerical tables and plots from recorded trials, use the study environment. Run in a working copy to keep the packaged files unchanged.

~~~powershell
python -B analyze.py
python -B placement_check.py
python -B figures.py
python -B dashboard.py
python -B check_tables.py
~~~

To test the hardware path quickly, run the following in an environment with PyTorch, NumPy and access to the dataset. The small run supports debugging. Its output omits most cells and is incompatible with the full-study validator and dashboard.

~~~powershell
python -B run_study.py --models modes --batches 16 --rounds 2 --requests 8 --data data --out smoke_run
~~~

### Try another combination

The [custom runner](custom_arm.py) adds arm X to the twelve reference arms in a fresh process. The example below uses axis placement and exact caching in eager mode with the arithmetic check enabled. All arms receive the same tightened error target. Results are raw experiment records in a new folder. Custom runs stay outside the fixed-design analysis.

~~~powershell
python -B custom_arm.py --out extra_run --data data --models modes --batches 16 --rule axes --cache --arithmetic --relative-l2 0.00001
~~~

Choose native, size, mac, line, axes or tuned with --rule. Flags --conventional, --graph, --cache and --arithmetic independently enable folding, graph replay, memoization and the arithmetic eligibility check. The tuned rule requires --graph to match its calibration backend. Both --relative-l2 and --kl-nats can tighten common error limits. Hidden-state caching requires a model split, which the separate reuse_study.py experiment tests. To replay the earlier matrix-chain experiment independently, see [LEGACY.md](LEGACY.md).

## Modules and controls

| Module | Purpose and switches |
|---|---|
| [planning.py](planning.py) | Arm dataclass exposes choice of order, conventional folding, graph replay, cache and arithmetic. The predeclared ARMS table holds all settings. Change a separate working copy for new experiments. |
| [geometry.py](geometry.py) | Semiperimeter and price of shared labels. The line and axes rules in planning.py use different site placements. Conventional methods also record a geometric score after choosing a plan for diagnostics. |
| [arithmetic.py](arithmetic.py) | Two-bank real and modular exclusions. The planning gate abstains on ordinary logits. Synthetic switches in [ablate_arithmetic.py](ablate_arithmetic.py) exercise actual eligible cases. |
| [conventional.py](conventional.py) | Original or folded model, graph preparation, individual checks, exhaustive calibration and physical path sharing. The calibrated selector requires a measured graph scan. |
| [reuse.py](reuse.py) | Capacity zero disables exact whole-batch memoization. Positive capacity stores exact-key cloned predictions with least-recently-used eviction. |
| [reuse_study.py](reuse_study.py) | Independent split/unsplit, intermediate and final state caches for genuinely overlapping halves. A prefix capture and suffix capture are required for the hidden-state variant. |
| [quality.py](quality.py) | Independent relative L2, KL and class-change tolerances. Approximate reuse is disabled throughout the GPU study. Positive error budgets in the mathematical sweep apply to full tables, separately from neural quality limits. |
| [workloads.py](workloads.py) and [modes.py](modes.py) | Reproducible input streams and frozen four-mode model. Training metadata is recorded in modes.json and atg_gpu/weights/training.json. |
| [metrics.py](metrics.py) | Isolated operation and logical-byte counts. [Metric definitions and limitations](METRICS.md) detail the counter diagnostic. |

### Execution arms

| Arm | Order on four-mode network | Conventional rewrite where applicable | Replay | Exact result cache | Arithmetic eligibility check |
|---|---|---|---|---|---|
| A | Original | Off | Off | Off | Off |
| B | Empirically tuned over 24 orders | On | On | On | Off |
| C | Geometric line | Off | Off | Off | On |
| D | Geometric line | On | On | On | On |
| E | Minimum sum of temporary sizes | On | On | On | Off |
| D-G | Original | On | On | On | On |
| D-R | Geometric line | On | On | On | Off |
| M | Minimum MACs | On | On | On | Off |
| P | Alternative axis placement | On | On | On | On |
| LRU | Original | Off | Off | On | Off |
| Graph | Original | Off | On | Off | Off |
| D-cache | Geometric line | On | On | Off | On |

Only the CNN has a foldable branch. Only the four-mode network offers contraction choices. The arithmetic check has no justified neural inputs and always abstains. Every path uses the same native PyTorch CUDA kernels where applicable. A disables optional optimizations while retaining built-in library kernels. No timing comparison here separates the cost of mandatory kernel internals.

D and E share the same executable when their choices agree. The study asserts that equality for these exact model shapes as an integrity check. For an experimental change to the dimensions or placement, update the equal-path checks in run_study.py, test_study.py and validate_results.py along with the fixed model contract. Keep a separate protocol for any new study.

## Fixed-point study

The CUDA launcher reproduces the earlier neural experiment. The separate [screening experiment](SCREENING.md) runs on CPU with the standard library. Run python -B test_screening.py for the archived panel checks and python -B screening.py --out screening_rerun for new timing observations. See [the review responses](REVIEW.md) for code changes since measurement.

## Navigating the records

- [Locked comparison plan](PROTOCOL.md) and [main data verification](results/verification.json). The proof-of-concept pilot contributed no primary timings.
- [Seed 43167](results/primary/trials.csv) and [seed 81493](results/repeat/trials.csv) contain each timed block's trial index, randomized position, arm, milliseconds per batch, hits, misses and quality. The request stream is the sampling unit. Inputs are regenerated from the checked data and seeds. Raw per-image logits are excluded.
- Each seed directory contains run.json for settings, hashes and schedule, plans.json for CPU planning, setup, graph keys and profile counts, order_scan.json for all 24 orders per batch, and quality_and_memory.json for trace hashes and untimed metrics.
- [Arm medians](results/summary.csv) and [paired comparisons](results/comparisons.csv) have corresponding files ending in _repeat for the second seed. Decimal times are milliseconds per batch. ips counts images per second. Empty values indicate an inapplicable or unmeasured field. Costs, counts and logical bytes are per request averaged over misses and hits. Peak bytes are incremental maxima over a stream. Graph residency and parameters are separate fields.
- [Aggregate ablations](results/aggregate.csv), [planning costs](results/setup.csv), [rank diagnostics](results/prediction.csv), [projected scaling](results/scaling.csv) and [placement sensitivity](results/placement_summary.csv) use both seeds. Selector order labels are strings, including 0123. Keep leading zeros when importing CSVs. Interaction rows use the formulas in PROTOCOL.md.
- [Synthetic checks](results/math.json), [arithmetic decisions](results/arithmetic_ablation.csv), [partial-overlap supplement](results/reuse/summary.csv), and [table checks](results/table_checks.json) cover the additional stages.
- [Clean replication](results/replication/dashboard.html) repeats the measured protocol with the same two seeds and weights. Its raw and derived files stay separate. No results from it enter the main confidence intervals.
