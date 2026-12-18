# V13 · A different winner at the original precision

**Yes, simultaneous numerical and modular corrections can change a V6-style plan with one global decoder.** We found 24 constructed inputs where `g64` has the lowest exact price and `g256` has the lowest joint price. All ten candidates can use arbitrary admissible tensors in the final comparison. The result concerns an auxiliary mathematical objective. A conventional paired code picks the same winners.

[Worked example](CHALLENGE.md) · [Price theorem](THEOREM.md) · [Coding argument](CODING.md) · [Independent checks](CHECKS.md) · [Raw results](results/summary.json) · [Versions](../VERSIONS.md)

![The exact and joint differences on the 24 inputs, with coverage on the earlier workloads](switch.svg)

## What changed?

[V6](../separability/AUDIT.md) fixes the exact integer label tensor. Its two prices are identical for every input. [V12](../precision_bounds/README.md) studied specific rank targets from the independent corrections in [V9](../trace_study/README.md). Those targets can require extraordinary precision. Here we release the rank target and ask which plan has the cheapest **admissible** representative. We keep the [V11 tolerance](../composition/README.md), 26 fractional bits, modulus $2^{26}$ and one rounding and reduction on the entire label tensor.

A single two-site label can drop from 16 to eight channels by pairing symbols. This saves the length of the associated edge in geometric units. In the shortest challenge, the exact price of `g256` exceeds `g64` by about **0.042643**. The extra saving available to `g256` exceeds that gap. Its feasible price beats even a lower bound on every `g64` representative by more than **0.018096**.

| Allowed correction | Winner on each of the 24 cases |
|---|---|
| Exact | `g64` |
| Numerical only | `g64` |
| Modular only | `g64` |
| Both, arbitrary representative | **`g256`** |
| Both with every coefficient of magnitude at most $2^{26}-1$ | `g64` |
| Conventional paired construction under the joint constraints | **`g256`** |

Both the pure and the hardware-combined rankings agree on these winners. [Each candidate](results/challenges_by_plan.csv) is compared with its rivals. The first example has 21 copied queries in the initial 256 rows. The two-plan search covers **592,961 endpoint-count patterns**. Only the 24 positives and two controls were reconstructed for the unrestricted ten-way check. The minimality claim is limited to the stated search. For a shorter proof, see the [two-label identity example](CHECKS.md).

## Earlier workloads and scope

We evaluated all 5,560 existing plans with a dense relative numerical allowance. For a single-site transformation, allow a map that mixes all the indices at **any one site**. For unrestricted tensors remove that condition. The former is a subset of the latter and the two are equal on a star of two-site edges. This distinction allows a proof for all ten competitors in the new examples while leaving some earlier comparisons unresolved.

| Model across 556 earlier workloads | Price pairs resolved | Combined pairs resolved | First choices resolved, price / combined |
|---|---:|---:|---:|
| Numerical only | 25,020 | 25,020 | 556 / 556 |
| Modular only | 25,020 | 25,020 | 556 / 556 |
| Joint, one site using rank and full hull width | 25,000 | 25,020 | 556 / 556 |
| Joint, one site using the new bound | 25,020 | 25,020 | 556 / 556 |
| Joint, unrestricted | 18,367 | 20,197 | 179 / 360 |

Every resolved earlier comparison agrees with exact. **Unresolved signs count as unknown.** The [candidate intervals](results/candidates.csv), [signs](results/pairs.csv), [position key](results/pair_key.csv) and [coverage table](results/coverage.csv) preserve this distinction.

## Reproduce offline

From the repository root use Python 3.10 or later and NumPy, with assertions enabled. The stand-alone verifier uses standard-library Python only.

```sh
python -B price_feasibility/run.py
python -B price_feasibility/crosscheck.py
python -B price_feasibility/run.py --out new-price-study
```

The first command regenerates all results and the chart in a temporary directory, then compares every byte. The second independently checks all search counts and 50,040 earlier pair signs. The optional third command creates a new copy. The study checks 212,992 reference scores with two CPU paths. That verifies query generation and the original modular arithmetic. It does not execute the formal representation as a neural network.

## Attribution

The [ATG cut-rank theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L424-L440) and [shared-label inequality](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910) supply necessary conditions. A project derivation converts rank information on **all column subsets** into a tighter saving limit for one-site maps. It uses matroid union and a dimension argument based on [classical data compression with side information](https://arxiv.org/abs/quant-ph/0209029). The proof includes a conventional determinant replacement for the initial rank bound. It has no external peer review.

The simultaneous arithmetic permission has an identifiable effect under the new model. Its winner can also be recovered by a conventional code. The model assumes independent logical labels and free decoding. A real table lookup, storage cost and final output contraction need separate analysis. There is no demonstrated incremental performance advantage. Runtime attribution remains **category 6, inconclusive**. GPU-specific work stays paused.
