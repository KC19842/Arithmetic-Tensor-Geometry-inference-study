# V11 · Can the arithmetic choices share one decoder?

**Ten corrected labels fit the source-cut rank target. Eleven cannot fit it at 26 fractional bits.** This threshold holds on all 5,560 V6-style candidate tensors under the relative error contract below. The first archived ranking reversal in V9 required 351 independent corrections. All feasible grouped constructions tested here kept the original ranking.

[Trace theorem](CUT.md) · [Composition proof](PRODUCT.md) · [Two-site feasibility and storage](GROUPS.md) · [CPU codec](codec.py) · [Raw results](results/summary.json) · [Versions](../VERSIONS.md)

![Precision for separate and grouped blocks, and the distinction between matching rank and price](precision.svg)

## The decision this resolves

[V9](../trace_study/README.md) allowed each selected label to decode independently. [V10](../global_error/README.md) imposed a single sparse numerical error on the full tensor. V11 permits a dense error. Set $Q=2^{26}$ and require one representative $Z$ of the full target $Y$, with entries on the grid $2^{-b}\mathbb Z$, satisfying

$$
Y=Z+E+G,\qquad G\in Q\mathbb Z\text{ entrywise},\qquad
\|E\|_F^2/\|Y\|_F^2\le 1/(Q^2-1).
$$

The decoder rounds to the nearest integer and reduces modulo $Q$. We chose this common relative tolerance to cover both tested constructions. The negative rank result also holds at relative error 10%. The constructive tests verify decoding separately. A small relative norm alone would not guarantee correct rounding of every cell.

The [ATG rank theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L424-L440) constrains the matrix obtained by grouping tensor indices on opposite sides of a cut. We separate the global source from every other site. The explicit V9 completions reduce the rank fraction on this cut to $(15/16)^j$ for $j$ corrected crossing labels. At $b=26$ that target is attainable through ten and ruled out at eleven. The exclusion covers arbitrary representatives with the prescribed rank and errors, even when they mix labels. **It does not rule out another realization of the same total price or ordering with a different rank.**

| Observation | Result |
|---|---:|
| Minimum number of crossing labels per candidate | 5,976 |
| Minimum multiplicity of a best pattern | 15 |
| Plans matching the intended source rank at ten | 5,560 / 5,560 |
| Plans also matching the intended price at ten | 4,720 / 5,560 |
| Plans with a higher price in the grouped construction | 840 / 5,560 |
| Pair signs changed across the 21 tested settings | 0 / 1,050,840 |

The last row covers 556 workloads, 45 pairs, two ranking rules and 21 settings. The settings reuse the workloads. These are deterministic comparisons. Across all archived V9 workloads the first pair reversal needs 351 local corrections and the first winner switch needs 3,024. All those early corrections cross this cut. Matching their intended rank signatures would require at least 179,083,400,049 fractional bits at 351 and over $1.49\times10^{86}$ at 3,024 under the chosen tolerance. [Proof, sensitivity and scope](CUT.md).

## Why multiplying the local answers fails

Two equal-scale reciprocal blocks contain a small entry and a wrap whose product is 1 at a target zero. In the two-label identity this causes two incorrect basis entries. Giving the factors successively larger exponents prevents cancellation, but the minimum fractional precision for that family is $26(2^m-1)$. The [proof](PRODUCT.md) and [exhaustive search](results/search.csv) concern a family of reciprocal blocks. Other encodings cost much less.

Grouping the input symbols first can reproduce the target rank with one final decoder. For two sites, take $D=16^m$ and target rank $15^m$. We additionally require exact recovery after applying the matrix to every four-bit vector. The following compares the two construction families under the common tolerance.

| Labels | Separate product, minimum $b$ | Grouped code, sufficient $b$ | Best proven range over all such matrices |
|---:|---:|---:|---:|
| 1 | 26 | 26 | 25 exactly |
| 2 | 78 | 26 | 25 exactly |
| 3 | 182 | 26 | 26 exactly |
| 10 | 26,598 | 26 | 26 exactly |
| 11 | 53,222 | 52 | 27 to 52 |

For one and two labels, three-symbol chains achieve the improvement to 25 while requiring a large coefficient. With the tighter V7 norm tolerance $1/(4Q)$ at $b=26$, only **one** corrected label's rank reduction is possible on the two-site identity. [Bounds and constructions](GROUPS.md) · [Full precision table](results/ranks.csv).

**Engineering result.** The grouped implementation uses standard positional packing. A 256-dimensional identity can use 225 linear channels, yet its raw grouped messages need 1,706 bits against 1,024 bits with four-bit packing. Joint lossless codes cannot beat the counting bound for arbitrary four-bit vectors. The 2,520,000 output values tested on valid constructions were exact. The equal-scale product control with multiple labels missed 27,580 values. These checks use arbitrary-precision CPU integers.

## Reproduction and interpretation

From the repository root, leave assertions enabled and use Python with NumPy for the full study.

```sh
python -B composition/run.py
python -B composition/verify_composition.py
python -B composition/run.py --out new-composition-study
```

The first command regenerates the CSVs, summary and figure in a temporary directory and compares every byte. The second requires only standard-library Python and rechecks the trace orders from the V9 tables. The last writes a fresh copy. Run [V9](../trace_study/README.md) to rebuild the underlying trace records. [All input hashes and vector checks](results/vectors.csv), [block tests](results/blocks.csv), [source-cut limits](results/source_cut.csv), [trace choices](results/traces.csv) and [ranking comparisons](results/orders.csv) are included.

**Attribution.** ATG supplies a useful necessary condition that rejects a specific transfer of the local improvements. The constructive alternative is conventional arithmetic. It has no demonstrated storage or scheduling advantage. The proof assumes independent logical labels and says nothing about real device time. The two-site all-vector proof does not justify decoding after arbitrary neural contractions. Performance attribution remains inconclusive. V6 is preserved and GPU work stays paused.

Open questions include the precision gap starting at eleven labels, joint codes with the same price at a higher cut rank and the cost of the required decoder. These project derivations have computational checks and no external proof review.
