# V9 · Can arithmetic change a plan on a V6 input?

**A single swap changes the winner under a new mathematical contract.** The ten original V6 feature vectors stay exactly the same. On 384 additional workloads a simpler rule matched the joint planner on every comparison. These findings concern the choice of plan under an abstract objective. They establish no improvement in time, traffic or storage.

[Calculation and assumptions](METHOD.md) · [Swap construction](SWAP.md) · [Analysis plan](PROTOCOL.md) · [Machine-readable results](results/summary.json) · [V6 equivalence proof](../separability/AUDIT.md) · [Versions](../VERSIONS.md)

![Changed winners as the correction limit increases and a two-row swap that reverses the winner](budgets.svg)

## What changed since V6

V6 uses exact formal labels. Both scores equal $4\sum W$ for 16 symbols, so any input yields the same pure and combined orders. V9 keeps that baseline, the workloads, the ten plans and the existing resource scores. It asks what would happen if independent labels could use the joint numerical and modular completion derived in [V7](../separability/PROOF.md). Each eligible label gets at most one step of size $2^{-26}$ and integer multiples of $2^{26}$. We assume free local decoding and add the independent label costs. The original V6 code never executes such a representation.

A numerical step alone or modular corrections alone leave each optimum unchanged. Both together can reward differences in the pattern of sharing. On the [swap challenge](SWAP.md), the price of `g256` minus the price of `g64` moves from **−0.019080** to **+0.022462**. Conventional methods with access to more of the trace can also make that distinction.

## Comparisons at full allowance

The 170 archived workloads include 36 reconstructed live cases. The 384 additional workloads use new seeds from familiar families at 8,192 rows. Both studies use the first 2,048 rows for the planner. The following counts compare **each control with the joint optimum**. A pair means two plans on one workload. A shortlist is the unordered first three plans with stable tie breaking.

| Inputs | Ranking | Control | Reversed pairs | Changed first choices | Changed shortlists |
|---|---|---|---:|---:|---:|
| 170 archived | Price | Exact, numerical only or modular only | 17 / 7,650 | 1 | 3 |
| 170 archived | Combined | Same three | 6 / 7,650 | 1 | 0 |
| 170 archived | Both separately | Endpoint interpolation | 1 / 7,650 each | 1 each | 0 |
| 170 archived | Both separately | Fitted spread | 0 / 7,650 each | 0 | 0 |
| 384 additional | Price | Exact, numerical only or modular only | 8 / 17,280 | 3 | 0 |
| 384 additional | Combined | Same three | 6 / 17,280 | 3 | 1 |
| 384 additional | Both separately | Endpoint interpolation | 0 / 17,280 each | 0 | 0 |
| 384 additional | Both separately | Frozen spread | 0 / 17,280 each | 0 | 0 |

There were no changes in ties. The pure price and the median-normalized combined ranking share the same changes of first choice here. The hardware score is equal for the competing plans in those cases. In large confirmation case 21 the exact price selects `g256`. Joint completion selects `g64`. In case 17 the joint price keeps `g256` while interpolation selects `g64`. The additional first-choice changes occurred in cases 132, 134 and 174. A first-choice switch can leave the same three plans available for subsequent testing.

The spread control scores $\sum(W+0.02H)$, where $H$ is the vertical span of the consumers. The coefficient was chosen after looking at the archived comparisons and frozen before generating the additional inputs. The [sensitivity sweep](results/sensitivity.csv) shows that 0.019 through 0.023 on a 0.001 grid all matched both archived rankings. We report the originally chosen value on the new inputs. **No transfer claim applies outside these workload families.**

An extra quadratic control, fitted **after** the swap experiment, reproduces every full-allowance order on both panels and the swap. This is an in-sample diagnostic. A separate [mask example](results/interior.csv) defeats the entire class of rules that use only each label's extrema. An exhaustive search over explicit two-symbol completions coupled with a type-count calculation reproduces all 529 joint label prices. It uses the same objective and supplies no independent hardware justification.

[Full comparison table](results/controls.csv) · [Every disagreement](results/disagreements.csv) · [Archived plans](results/control_archived.csv) · [New plans](results/control_new.csv) · [All archived pair signs](results/pairs.csv)

## Every integer correction limit

The budget $j$ caps how many labels per candidate may receive a joint correction. Each eligible label still has its own one-step constraint. At each limit we recompute the optimal allocation. All 170 archived workloads were checked for $j=0,\ldots,221099$, including each plan's saturation point.

| Change from exact | Pure price | Combined |
|---|---:|---:|
| First budget with a strict pair reversal | 351 | 351 |
| First budget with a different winner | 3,024 | 3,024 |
| Distinct pairs ever reversed | 57 | 33 |
| Workloads ever changing winner | 7 | 7 |
| Workloads ever changing shortlist | 10 | 7 |
| Largest simultaneous winner count | 6 | 6 |
| Winner count at full allowance | 1 | 1 |

The response is nonmonotone. Each plan's price decreases until saturation, yet different plans start and finish saving at different rates. All 37,587,000 workload and budget combinations were independently scanned using a dense numerical calculation. The interval proof and that check agree for both rankings before and after rounding.

### Controls with the same correction limit

This additional analysis was designed after the full-allowance comparison. The controls also choose which labels to correct and may use up to $j$ corrections. We scale the fitted surrogates to match a one-consumer label. Numbers below are for the **combined** ranking.

| Alternative | Workloads ever differing in first choice | Workload and budget points differing in first choice | Workloads ever differing in shortlist |
|---|---:|---:|---:|
| Endpoint interpolation | 8 | 196,843 | 3 |
| Spread | 7 | 64 | 2 |
| Quadratic | 7 | 61 | 3 |

These are exact counts on a chosen grid. Adjacent budgets are dependent, and a long saturated tail repeats the same decision. In particular one endpoint disagreement in large confirmation case 17 persists from 24,464 through 221,099. The counts should not be used as event probabilities or a measure of value. Timing was never an input to these comparisons.

[All budget intervals](results/all_orders.csv) · [Pair reversals](results/reversals.csv) · [Budget totals](results/budget_ranges.csv) · [Matched controls](results/matched.csv) · [Intervals of disagreement](results/matched_ranges.csv)

## Reproduce offline

Run these commands from the repository root with Python and NumPy. No network, model download or GPU is used. Leave assertions enabled.

```sh
python -B trace_study/run.py
python -B trace_study/run.py --cached
python -B trace_study/run.py --out new-trace-study
```

The first command reconstructs both panels, regenerates the figure and compares all results byte for byte. The second reuses the supplied histograms and input hashes for the two panels. It still reconstructs the swap and recomputes the mathematics. The third writes a copy to a new directory. The [method](METHOD.md) includes the file conventions and checks.

**Attribution.** This is a conditional mathematical distinction and a negative result for a unique decision advantage on the regular full-allowance panel. For the inference application the performance attribution remains **category 6, inconclusive**. There is no demonstration of incremental arithmetic speedup. The next mathematical question is what remains when the product of all labels has a single error budget. The conventional engineering results remain [separate](../dispatch/README.md).
