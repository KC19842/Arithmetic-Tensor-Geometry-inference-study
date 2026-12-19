# V15 · Does a better arithmetic bound change a decision?

## Decision memo

**Keep the mathematics independent. Use batch size and a small periodicity check for this engineering workload. Leave reciprocal CUDA work paused.** The mathematics resolves every archived winner. It changes none of them. The hardware study detects a conventional scheduling effect and finds no distinct arithmetic acceleration.

| Question | Result | Evidence |
|---|---|---|
| What could the 36 open winners have bought? | A timing oracle changes only two of 96 old confirmation choices, for a retrospective 1.00198× ceiling under that intervention. | [Reconstructed trials](ARCHIVE.md) |
| What does the joint allowance actually change? | A new common-reader bound certifies all 556 original winners under both rankings. There are still 56 and 116 open pairwise signs, respectively. | [Proof and margins](TRACES.md) |
| Can cancellations beat one conventional split? | For the specified three-bit, unit equilateral tensor the minimum is 2.5, down from an exact price of 3.5. The proof allows arbitrary modular lifts. | [Three-bit proof](TRIANGLE.md) · [Checks](CHECKS.md) |
| Does query count matter with a fixed sample? | On the prespecified depth-8 mix, 128 threads win at 8,192 queries and 256 at 131,072. The relative time changes by 11.6% [10.2%, 12.9%]. This is a scheduling interaction. | [Controlled hardware study](ENGINEERING.md) |
| Is there an arithmetic speed gain? | All 33,000 exact arithmetic scores equal the Euclidean scores. Adding the common term leaves all 320 primary no-probe choices unchanged and raises setup cost. | [Ablations](results/engineering/policies.csv) · [Wall trial](results/engineering/wall_summary.csv) |

![Certified price margins for all 36 previously unresolved cases](figures/margins.svg)

The three-bit theorem and the common-reader bound are project derivations for mathematical review. Neither has external peer review. The price is a supremum of ordinary spectral values under a joint error contract. There is no assumed conversion to runtime or transmitted bits. The tensor powers in the proofs are mathematical products of a fixed tensor. Repeated queries are a separate experimental workload.

[Design review](DESIGN.md) · [Source and V14 audit](SOURCE_AUDIT.md) · [Locked protocol](PROTOCOL.md) · [Evidence inventory](evidence/index.csv) · [Version history](../VERSIONS.md)

## Reproduction

Use a byte-preserving checkout or ZIP of this repository. From its root run the following with Python and NumPy. The original environment used Python 3.15.3 and NumPy 2.5.5. Use normal assertions, UTF-8 and LF line endings. Exact byte comparisons of floating-point reports can depend on runtime and numerical-library versions.

```sh
python -B v15/run.py
```

The default full replay needs no GPU, network or PyTorch. It checks the release hashes, restores the exact 782-file [V14 baseline](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/b45e7fded903d9467c7918dff6a3378267e46869) in temporary storage, unpacks the raw records, regenerates the input and trace hashes, and compares regenerated results with the release. Expect several minutes. The programs stop on a mismatch. The [lock](lock.json) pins the acquisition code and source dependencies. The repository manifest checks the entire published file set.

```sh
python -B v15/run.py --mode quick
python -B v15/run.py --mode math
python -B v15/run.py --extract replay-v15
```

The quick mode skips full engineering trace regeneration and the post-hoc fresh histogram check. The math mode runs source, triangle, archive-bound and fresh mathematical checks. Extraction alone creates a **new** directory containing `v14` and `v15` siblings in the original working layout. For example use `python -B replay-v15/v15/report15.py --out regenerated` to write a separate copy of the engineering tables. The [evidence index](evidence/index.csv) identifies every compressed record by original path, bytes and SHA-256. The ZIP parts are individually readable.

### What is stored

* [Archive](results/archive/summary.json) includes joins, hashes, timings, controls and counterfactuals. [Triangle](results/triangle/summary.json) includes individual entries, lift tests and exact entropy checks. [Trace bounds](results/traces/summary.json) include all endpoints and comparisons. [Additional post-hoc checks](results/fresh/summary.json) include candidate stability on 288 fresh prefixes and conditional outcomes given the original selection probes.
* [Engineering](results/engineering/summary.json) covers primary tests, controls, startup, variability, policies and wall times. After extraction, `v15/results/engineering` also contains `cases.csv`, `features.csv`, `choices.csv`, `telemetry.csv` and `wall_runs.csv`. Per-case event blocks and fixed models are in `v15/raw/{fit,validation,confirm,wall}`. The four stages retain all 476 raw files. Each timing block stores stage, trial, plan order and times in that order. Raw device times are microseconds per batch. Wall components are nanoseconds.
* [Independent recomputation](results/independent/summary.json) covers the archive and primary statistic using the Python standard library. [Selector rules](results/selector/rules.json) contain the development-only conventional model as lists. [Selector checks](results/selector/summary.json) cover 4,800 decisions. The published proof texts and source audit are read in the repository layout.

### Using the conventional selector

For a V6 integer query array `x` with four columns, the following returns a V6 schedule name. It accepts only the measured depths and batch counts. The three-probe path returns a shortlist or accepts a callback returning five selection-block times for each of the three plans. The caller supplies the existing V6 runtime. A different device or workload needs its own validation.

```python
from v15.selector import choose, shortlist

plan = choose(depth=8, queries=len(x), prefix=x[:2048])
candidates = shortlist(depth=8, queries=len(x), probes=3)
```

### Optional hardware replication

After extraction, the following uses the original [V6 device loader](../phase2/device.py) and [kernel source](../planning/variants.cu). The captured stack used Windows with an NVIDIA GPU, PyTorch 2.15.0+cu132, CUDA 13.2 and driver 616.92. Use a fresh output location. Replication varies with clock state and hardware. Reproducing the exact recorded elapsed times is not expected.

```sh
python -B replay-v15/v15/capture.py all new-run
python -B replay-v15/v15/report15.py --raw new-run --out new-reports
```

## Open questions

How sharp is the common-reader bound? What replaces it when no site sees all the assignments? Can the three-bit proof extend to different geometry or larger alphabets? Which remaining shortlist ambiguities are real? Which physical bottleneck, if any, could reward a joint-error representation after charging for reconstruction and conventional alternatives? These questions remain separate from the observed crossover.
