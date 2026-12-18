# V12 · How much precision buys a change in rank?

**The eleventh correction needs at least 39 fractional bits. A 52-bit construction works.** At 17 corrections the minimum is exactly 52. The first archived pair reversal and winner change can both be reconstructed with one global decoder, but matching the associated ranks requires enormous precision.

[Matrix proof](PROOF.md) · [Two archived decisions](BRIDGE.md) · [Checks and related work](REVIEW.md) · [Raw results](results/summary.json) · [Versions](../VERSIONS.md)

![Precision brackets for 11 through 17 labels and two archived thresholds](limits.svg)

## The question

[V11](../composition/README.md) gave a sharp ten-label limit at 26 fractional bits. Here we vary only that precision. For a product $Y$ of 16-symbol shared labels, let $n$ labels cross from the global source to other sites. We seek a representative $Z$ with entries on the $2^{-b}$ grid, one modular correction in multiples of $Q=2^{26}$ and one numerical error with relative squared Frobenius norm at most $1/(Q^2-1)$. The target cut rank is at most $15^j16^{n-j}$ for $j$ corrected crossing labels. A matrix identity is the two-site special case.

Lower bounds apply even to joint representatives with no decoder requirement. Upper bounds use a conventional positional code and a final rounding and reduction. This is about a specified rank. Matching the price or just the ranking with some other rank is a separate question.

## Fractional bits needed for the specified rank

| Labels | ATG lower | Square lower | Bordered lower | Strongest lower | Sufficient |
|---:|---:|---:|---:|---:|---:|
| 11 | 27 | 32 | 39 | **39** | 52 |
| 12 | 31 | 33 | 41 | **41** | 52 |
| 13 | 35 | 34 | 41 | **41** | 52 |
| 14 | 39 | 34 | 42 | **42** | 52 |
| 15 | 43 | 35 | 43 | **43** | 52 |
| 16 | 48 | 35 | 43 | **48** | 52 |
| 17 | 52 | 35 | 44 | **52** | 52 |

The first column of bounds comes from the [manuscript](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L407-L445). The two additional inequalities compare divisibility of minors with their numerical size. They are project derivations. The stronger one uses a bordered determinant to cancel an inverse without paying for its conditioning. Its improvement depends on the error tolerance. Doubling the relative norm at 11 labels changes the strongest lower bound from 39 to 38. [Precision grid](results/fractions.csv), [modulus changes](results/moduli.csv), [tolerance changes](results/tolerance.csv) and [integer checks](results/integer_bounds.csv) give details. The fraction endpoints in the grid are scaled by $10^{18}$ and clipped below at zero.

In the [sweep from 11 to 351](results/source_rank.csv) the original rank lower bound equals the grouped upper bound at 17, 34, 95, 146, 166, 180, 198, 223 and 245. These are nine exact minimum precisions for their respective rank problems. We leave the other gaps open.

## Recovering the two V9 decisions

At both [archived thresholds](../trace_study/README.md) each plan has enough copies of one or two equally favorable two-site labels. Grouping them preserves their exact ordinary geometric prices. A mixed-radix choice prevents the small entry of one factor from cancelling the large modular term of another.

| Event | Labels | Necessary $b$ for the cut rank | Sufficient $b$ for rank and price |
|---|---:|---:|---:|
| First strict pair reversal | 351 | 179,083,400,049 | 179,083,400,210 |
| First winner change | 3,024 | $>1.4922222618\times10^{86}$ | $<1.4922222631\times10^{86}$ |

All ten plans match the archived order in both rankings just before and at each event. [Proof and assumptions](BRIDGE.md) · [Candidate scores](results/witness_plans.csv) · [Integer thresholds](results/witnesses.csv). These are existence proofs. We use formulas for the huge instances and test smaller examples with exact arithmetic.

## Reproduce

Run from the repository root with standard-library Python 3.10 or later and assertions enabled. No network or GPU is needed.

```sh
python -B precision_bounds/run.py
python -B precision_bounds/integer_verify.py
python -B precision_bounds/run.py --out new-bounds-study
```

The first command rebuilds and compares all data and the plot byte for byte. The second independently checks the small integer exclusions. The optional third command writes to a new directory. [Verification details](REVIEW.md) include 60,147 matrix tests, 247,171 bordered determinants, a comparison with another rank theorem and the limits of these checks. No external proof review has taken place.

**Attribution.** ATG supplies a necessary condition, and conventional matrix analysis strengthens some exclusions. Ordinary positional coding supplies the witnesses under the same constraints. Neither demonstrates an incremental scheduling or performance advantage. The GPU investigation stays paused. The remaining mathematical question is whether the same prices or choices are possible at the original precision via a different rank.
