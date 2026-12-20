# V16 · How far can a common reader lower the price?

**The universal $3/2$ inequality remains open.** For group 354's eight-consumer direct geometry, this study derives

$$
 \mathcal P(Z)\ \ge\ w-1.581517709876290\,\Delta
$$

for **every** representative satisfying the V15 error conditions, including inconsistent remote words and arbitrarily large integral lifts. This improves the coefficient from 1.585 and goes below $\log_2 3$, the limit approached by counting rows alone. The decision would require a coefficient below approximately 1.505036494. We found no counterexample with a certified price upper bound below the proposed floor.

[Main derivation](RELAY.md) · [General and conditional bounds](PROOFS.md) · [V15 audit](AUDIT.md) · [Two stress tests](STRESS.md) · [Decision details](DECISIONS.md) · [Machine-readable summary](results/summary.json)

## What changed mathematically

A common reader knows every correct assignment. A remote reader knows only its own part. If the clean rows are spread over labels unseen by that remote reader, restoring the missing assignments costs less than paying the full site width every time. Otherwise that reader's correct word helps predict which rows have an off-target error. An interpolation polynomial then removes those errors. The proof checks wrong remote words explicitly and pays for both the index information and the polynomial coefficients.

| Scope | Certified loss coefficient, rounded upward |
|---|---:|
| Any common reader under the stated energy and precision | 1.584963 |
| Two consumers on the direct grid | 1.574588 |
| Four consumers on the direct grid | 1.578522 |
| Eight consumers on the direct grid | 1.581518 |
| All numerical residuals on consistent words, unrestricted lifts | 1.000001 |
| At least 71% of rows have numerical residuals only on consistent words | 1.494110 |

There are other sufficient conditions. For example, purely inconsistent off-target residuals on these direct grids give a loss below 1.416. The shape alone certifies a coefficient at most $3/2$ for 334 archived and 128 fresh candidate histograms. These are candidate counts, with identical histograms retained in the panel. We do not assume that an unknown optimizing representative has a favorable error pattern.

**What remains unresolved.** A class of assignments can be determined by the XOR of two labels while invisible to every individual remote reader. [One constructed example](STRESS.md#no-single-reader-predicts-the-class) defeats several proof estimates and still satisfies the target for the specified lift by an independent correlation argument. Changing the lift can remove that guarantee. The remaining problem is to handle such joint information with arbitrary lifts, or exhibit an admissible cheaper tensor and prove its price upper bound. These are original derivations for review. The upstream theorems are assumed, and there has been no external peer review of V16.

## Decision impact

The replay tightened **6,189 of 8,440** price intervals. There were **zero changes** to certified first choices, ordered shortlists, probe-conditioned outcomes or pairwise signs. All 556 archived winners remain fixed for both objectives. The fresh counts below require every size and tail of a prefix to pass.

| Policy | First choice | Ordered three | Choice after stored probes |
|---|---:|---:|---:|
| Price | 287 / 288 | 278 / 288 | 280 / 288 |
| Hardware plus price | 287 / 288 | 284 / 288 | 285 / 288 |
| Fitted selector plus price | 288 / 288 | 287 / 288 | 288 / 288 |

**Group 354** is one prefix, seed 61028, depth eight, pairs. Its ten repeated cases retain the nominal `g64` choice with `g256` still possible for the first two policies. The padded price margin moved from −0.12226545 to **−0.11694097**. A hypothetical $3/2$ bound would give +0.00770088. Overlap does not demonstrate a reversal.

**Engineering remains paused.** An ideal selector with no setup cost inside this menu reaches only 1.00385× on the primary cases and 1.00688× on all confirmation cases relative to the fitted rule. Both fall short of 1.03×. This is a retrospective comparison of recorded medians. V16 contains no new GPU measurements.

## Run locally

Use Python 3.10 or later from the repository root in a complete checkout. Preserve the original line endings.

```console
python -B v16/run.py
```

This checks the package hashes, rebuilds the results in a temporary directory with the standard library and compares all 36 generated files byte for byte. For the six unmodified V15 checks as well, use `python -B v16/run.py --baseline` with NumPy installed. To keep a separate result set use `python -B v16/run.py --out new-results` with a new directory name. The [checkout reader](checkout16.py) combines the [three original root files](previous.zip) with the 872 unchanged V15 files and checks the pinned manifest. The two largest result tables are stored as individual ZIPs. The comparison uses their uncompressed bytes. No network or CUDA installation is required.

The baseline is [V15 at 93a100b](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/93a100bd2ea01b7ec0bcea56fa9c8bea5b7af36e/v15). The optional `--archive` input is the original offline ZIP, with SHA-256 `78fe805bc1948164f6ecad6a99b9de331b6c80e8939d355c14cda9917df9cf0f`. File and source identities are recorded in [the evidence reader](evidence.py) and [the audit](AUDIT.md).
