# From rank to the two archived decisions

[V9](../trace_study/README.md) treated each corrected label as independently decodable. A literal tensor product can fail when a large multiple of the modulus multiplies a small reciprocal in another factor. [V11](../composition/PRODUCT.md) gives that counterexample. Here we construct a different representative with one decoder for each candidate. All claims refer to the auxiliary label tensor before further contractions.

## A rank construction for any selected crossing labels

Set $Q=2^{26}$. Each selected label has an index at the global source and at least one copy on the opposite side of the [V11 cut](../composition/CUT.md). The opposite indices determine the source assignment. If $j$ labels are selected, code their joint assignment as one letter of an alphabet of size $N=16^j$. Divide the letters into $r=15^j$ groups with lengths differing by at most one. Put $k=\lceil N/r\rceil$. Within each group use zero-based row and column indices and the matrix

$$
Z_{it}=Q^{t-i}.
$$

Use zero between groups. This is a direct sum of $r$ nonzero rank-one blocks. Apply it as a linear map to the selected legs at the source. Every other leg is unchanged. The original crossing map has independent rows with disjoint nonempty supports. Hence the new cut rank is exactly $15^j16^{n-j}$ when $n$ labels cross. Internal assignments only repeat the corresponding columns or create zero columns.

A positive exponent is an integer multiple of $Q$. A negative exponent has magnitude at most $1/Q$. The diagonal stays one. The sum of squared small entries per row is bounded by $\sum_{a\ge1}Q^{-2a}=1/(Q^2-1)$. Repetition across assignments multiplies both squared norms by the same number. Nearest-integer rounding followed by reduction modulo $Q$ decodes every entry. On the two-site identity it also recovers every vector with digits 0 through 15 since the sum of the small contributions is at most $15/(Q-1)<1/2$ per row. There is no overflow constraint in this model.

Thus $b=26(k-1)$ fractional bits suffice. The modulus and tolerance stay fixed. This is the conventional [grouped positional code](../composition/GROUPS.md). When the selected labels have differing supports, the source-cut calculation alone does not determine their geometric price.

## Why the price can be calculated here

Each of the two archived thresholds admits a V9-optimal choice using only two-site labels. The other terminal is an outermost warp. For $p$ warps the two symmetric masks are $1$ and $2^{p-1}$. They have identical width $W$, consumer span zero and equal saving $W(4-\log_2 15)$ per label. [bridge.py](bridge.py) uses outward intervals to compare these savings with **every other pattern present in each candidate**.

Take $j_i$ labels on one such support. The grouped representative is a two-site matrix of rank $15^{j_i}$. Invertible local changes of basis reduce any matrix of that rank to the corresponding shared identity, with unused basis directions. Every ordinary flat value is therefore $W j_i\log_2 15$ by the [two-site rule](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L592-L608). Tensor products add the values. For these choices the price agrees exactly with the sum of the V9 individual prices.

## Two supports under one decoder

A single mask is insufficient for some plans at the first winner change. For example, `g256` has only 3,001 and 2,991 occurrences of its two best masks. We split $j$ corrections as evenly as possible between them. In general put

$$
k_i=\lceil(16/15)^{j_i}\rceil,\qquad
e_i=\prod_{a<i}k_a,\qquad
b=26\left(\prod_i k_i-1\right).
$$

Use $Q^{e_i(t-i')}$ in a group with row $i'$ and column $t$ on support $i$. Its rank stays one. For any product of groups, let $a_i$ denote the local row digits and $c_i$ the column digits. The exponent in the product is
$$
\sum_i e_i c_i-\sum_i e_i a_i .
$$

Both sums are mixed-radix encodings with digits in $[0,k_i-1]$, even for short groups. Their values are less than $\prod k_i$ and the encoding is injective. The exponent vanishes exactly on the diagonal. In a fixed row every negative exponent occurs at most once. The same squared-norm and rounding estimates apply, while ordinary log prices add and cut ranks multiply. One can use the larger of the two adjacent precisions for both budgets. At either budget all ten plans use the same grid.

## Reconstruction of the first pair reversal

In large confirmation case 8 every plan has at least 975 occurrences of one best mask. A single support suffices. The table reports ordinary log prices rounded to six decimals. Lower is preferred.

| Labels | `g64` | `packed` | Preferred of the pair | Overall winner |
|---:|---:|---:|---|---|
| 350 | 67,553.647849 | 67,553.650644 | `g64` | `g256` |
| 351 | 67,553.551874 | 67,553.551203 | `packed` | `g256` |

The same change occurs against `two_far` and `memo_far`, which tie with `packed`. The first three in the combined order change from `g256, g64, packed` to `g256, packed, two_far` with stable tie breaking. At 351 the ATG rank lower bound is 179,083,400,049 fractional bits. The construction needs 179,083,400,210. The 161-bit gap concerns the minimum precision for the rank target.

## Reconstruction of the first winner change

In small confirmation case 16 every plan has at least 2,251 of each best mask. We take 1,512 and 1,511, then 1,512 and 1,512.

| Labels | `g64` | `g256` | Winner in both rankings |
|---:|---:|---:|---|
| 3,023 | 100,624.646774 | 100,624.649870 | `g64` |
| 3,024 | 100,624.550799 | 100,624.548240 | `g256` |

At 3,024 the ATG rank lower bound is about $1.4922222618\times10^{86}$ bits and the sufficient grid about $1.4922222631\times10^{86}$ bits, rounded outwards. [Full integers and orders](results/witnesses.csv) include an additional [independent lower bound](REVIEW.md). [Per-plan calculations](results/witness_plans.csv) report masks, multiplicities and scores in millionths. Both unrounded interval orders and rounded orders agree with the [V9 table](../trace_study/results/all_orders.csv) for both ranking rules at all four budgets.

The large matrices are specified by formula. Only small [mixed-radix checks](results/mixed_radix.csv) are materialized. The result proves existence for these budgets and scores at enormous precision. It gives no lower bound for reproducing the **ordering alone**, no optimality claim for the full joint geometric problem and no practical inference implementation.
