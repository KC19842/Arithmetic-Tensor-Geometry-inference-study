# V10 · What survives one global error budget?

**The two-row switch from V9 disappears.** On every one of the 556 trace inputs, a single error budget for the entire product preserves the six-place scores and both rankings, even when it allows as many squared grid units as there are labels. A second proof and an independent program confirm the result. Small tensors can still reverse the winning placement.

[Global bound](BOUND.md) · [Two-label theorem and proof](TWO_LABELS.md) · [Results](results/summary.json) · [Review guide](REVIEW.md) · [V9](../trace_study/README.md) · [Versions](../VERSIONS.md)

![A two-label example in which the spectral and path objectives disagree](global.svg)

## What changed

In [V6](../separability/AUDIT.md) the exact formal label product has price $w$ under either rule. In [V9](../trace_study/METHOD.md) each selected label may independently use one numerical grid step and modular corrections. Its decoder operates before any further composition, with no charge for that operation. V10 uses one admissible representative of the entire product, with one global budget. The resource score, menu and original traces are unchanged.

These allowances are mathematically different. Two individually corrected labels may have entries $2^{-26}$ and $2^{26}$ on off-diagonal cells. Their product is **one** at a target zero, which survives rounding and reduction modulo $2^{26}$. Multiplying two small entries gives $2^{-52}$, outside the original grid. Independent decodability therefore does not establish a global decoder.

## Full trace results

For the global product $Y$ define $Z=Y+R/2^b+2^qM$ with integral $R,M$, $q\ge1$ and $\|R\|_F^2\le K$. The budget limits the number of nonzero numerical cells, even if the modular correction is dense. All comparisons refer to the **optimal ordinary spectral price** allowed by this contract. Candidate optima are bounded without assembling the enormous product. The reference setting is $b=q=26$.

| Panel | Inputs | Candidates | Pairs per ranking | Reversals | Tie changes |
|---|---:|---:|---:|---:|---:|
| Archived, including reconstructed live cases | 170 | 1,700 | 7,650 | 0 | 0 |
| Additional V9 workloads | 384 | 3,840 | 17,280 | 0 | 0 |
| V9 swap challenge | 2 | 20 | 90 | 0 | 0 |
| All | **556** | **5,560** | **25,020** | **0** | **0** |

The table holds in each of the exact, bounded numerical, modular and joint regimes, for both pure and hardware-combined rankings. It covers raw orders and scores rounded to six decimals. It does not assert equality of all unrounded optima. Of the pairs, 1,888 are tied under pure price and 1,876 under the combined rule.

**Why this happens.** Write $D$ for the width of all sites and $w$ for the price of the exact product. Applying the [arithmetic manuscript's exact congruence conclusion](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1891-L1909) and the [ordinary sum rule](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L625-L637) gives
$$
2^{\mathcal P(Z)/D}\ge 2^{w/D}-K .
$$
The exponential of the exact price is so large on these traces that a sparse perturbation cannot move a candidate across even its rounding boundary. A proof based on deleting repeated-label values reaches the same decision independently. [Details and numerical checks](BOUND.md).

The first argument certifies every integer $K\le 2^{20535}$. This is a conservative sufficient range. It is tiny relative to the product, whose smallest squared norm is $2^{23904}$. A fixed relative error allowance can lie well outside that range. The largest candidate has 221,136 labels, so the ordinary comparison of one numerical step per label counted globally is covered with ample margin.

[All signs](results/pairs.csv) · [Pair positions](results/pair_key.csv) · [Archived certificates](results/archived.csv) · [Additional certificates](results/new.csv) · [Swap certificates](results/swap.csv) · [Thresholds](results/thresholds.csv)

## A genuine reversal on a smaller product

Take two independent binary labels shared between $A,B$ and $B,C$ on a line. Keep $B=0,C=3$ and move $A$ from −3 to 4. Exact, numerical-only and modular-only prices go from 6 to 7. When one numerical step and a modular correction are allowed jointly, the first stays at 6 and the second falls to **5.692791**. The winner changes. The largest span of the two triples is 6, the smallest possible for this graph with three distinct integer sites and one numerical step.

With $B=0,C=7$ and $A$ moving from −6 to 9, the exact price goes from 13 to 16. The joint spectral price goes from 13 to **12.966121**. The optimal path cost goes from 13 to **13.094738** under identical error constraints. Which placement wins depends on the chosen mathematical objective. An analogous result for 16 symbols has only a 0.000095 spectral margin on a price of 5,716.

[Proof and scope of minimality](TWO_LABELS.md) · [Seven examples](results/placements.csv) · [All 9,045 price-class pairs](results/class_pairs.csv) · [Small rank search](results/finite_lifts.csv) · [Scaling plot](scaling.svg)

## Attribution and next question

* The global obstruction uses an ATG congruence result on the full product. Sparse errors alone cannot give these trace planners a different ranking.
* The small examples separate joint feasibility from either single-error contract. Conventional matrix rank, a coordinate reduction and ordinary geometric pricing also solve them. Disagreeing with a path objective does not establish a hardware benefit.
* Performance attribution stays **category 6, inconclusive**. V6 remains frozen. The logical labels are independent by assumption, the actual table is fixed and correlated, and repeated inference has no established tensor-power interpretation. No GPU measurements or implementation changes were made.
* A remaining mathematical question is how much precision is required to compose several corrected labels under a single decoder. Another is whether a dense error with a bounded relative norm admits a useful construction.

## Run offline

```sh
python -B global_error/run.py
python -B global_error/independent.py
python -B global_error/run.py --out new-global-study
```

Run from the repository root with Python and NumPy and with assertions enabled. The first command checks every released V10 result byte for byte. It uses the V9 input histograms and reconstructs the two swap cases. The second uses only the Python standard library and the archived CSVs to check the trace certificates. The last writes the experiment to a new directory. To regenerate the V9 inputs too, run `python -B trace_study/run.py`.
