# Bound calculations and review guide

## Smallest example in a restricted menu

Place the global source at $(0,0)$ and positive-height terminals at $(1,h/16)$. Use heights from one warp count per plan. For 2, 4 and 8 warps the allowed numerators are respectively $\{4\}$, $\{2,6\}$ and $\{1,3,5,7\}$. Each label has 16 symbols and one terminal. Put $r_h=\sqrt{1+(h/16)^2}$. Compare the two placements

| Placement | Heights | Exact | Attainable with both errors |
|---|---|---:|---:|
| A | 4, 4 | $8r_4\approx8.246211$ | $7r_4\approx7.215435$ |
| B | 3, 5 | $4(r_3+r_5)\approx8.260469$ | $4r_3+3r_5\approx7.212778$ |

A has the lower exact price. With both errors B wins. Here is an **independent proof of the switch** needing only the two-site price rule and a determinant. In either placement the source flattening is $I_{256}$. Under numerical error alone the perturbation has norm less than one. Under modular error alone the determinant stays odd. In both cases the matrix is invertible, so a local change at the source recovers the original product and the prices agree with exact.

For A, take the full identity block in [the determinant calculation](THEOREM.md). The numerical matrix $I-E$ is invertible. If rank were at most 127, the determinant of $Q(I-E)$ would have magnitude at least $Q^{258}$. Its norm upper bound gives at most $Q^{256}(1+\sqrt v)^{256}<Q^{258}$. Thus its representative needs rank at least 128. A is a matrix between two sites, so this costs at least $7r_4$. Eight reciprocal pairs on one of the two labels attain it. On B use the same code on just the further label. Its price is below A's lower bound. No claim of optimality for B is needed for the reversal.

More generally the [one-site result](THEOREM.md) has **zero** discarded columns here since $2^{-30}16^m<1$ for $m=1,2$. All these plans are two-site edges incident to one center. Every admissible tensor is therefore covered. The minimum joint price is exactly the original minus the longest distance. [small.py](small.py) exhausts 7 one-label and 14 two-label placements with repetition. Among 21 and 91 comparisons it finds zero and two changes, respectively. [Counts](results/toy_counts.csv) · [Both reversals](results/toy.csv). This tests minimality only within this positive-height, singleton-consumer menu.

## Price bounds on ten-plan traces

[prices13.py](prices13.py) uses outward dyadic intervals from [V9 geometry](../trace_study/geometry.py) in units of $2^{-92}$. It reconstructs the exact geometric price and checks the archived six-place value. Let $W(S)=\Delta$. Every trace uses both outer warps. The diameter is the distance from the source to an outer warp. The prefill point lies inside the hull. The [price theorem](THEOREM.md) bounds the saving for a single transformed site. It needs no prescribed rank, product form inside the map, conditioning assumption or per-label error allocation.

For unrestricted representatives also compute a direct [ATG shared-label bound](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910). The [modular flat existence result](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1177-L1184) supplies the geometric hypothesis. Choose the global source $o$ as the center for an upper bound on both error excesses
$$
\chi_o=4\sum_\nu\sum_{x\in P_\nu}\|x-o\|-w .
$$
This is an admissible center, with no optimality assumption. Let $a=2^{-23}$. Then $\alpha=\log_2(1+3\sqrt v)<a$. For joint errors take $\beta=1/2$. For numerical only take $\beta=0$. Grouping outcomes in Shannon entropy gives
$$
h(1-\alpha-\beta,\alpha,\beta)
\le h_2(\alpha)+\mathbf1_{\beta>0}
\le 25a+\mathbf1_{\beta>0}.
$$
Indeed $h_2(a)\le a\log_2(1/a)+a/\ln 2$. The upper limit on saving used in the code is
$$
\frac{(a+\beta)\chi_o+(25a+\mathbf1_{\beta>0})\Delta}{1-a-\beta}.
$$
Ordinary prices are bounded below by zero for nonzero tensors. If every label is a two-site edge incident to the global source, we also have the tighter one-site theorem on **all** tensors. Otherwise a large excess can leave the comparison open. A loose lower estimate is never substituted as an achieved price.

## Orders, ties and output files

Use the same positive V6 hardware scores $H_i$ for all models. Pure rankings compare price $z_i$. Combined rankings compare $H_i/\operatorname{med}H+z_i/\operatorname{med}z$. The sign of the combined difference equals that of
$$
(H_i-H_j)\operatorname{med}z+(z_i-z_j)\operatorname{med}H .
$$
The median is monotone in each component, so its range is bounded by the medians of all lower and all upper endpoints. We use the appropriate endpoint for each difference and widen each price interval by at least half a millionth. This covers the unrounded and six-decimal comparisons. Equal label histograms have the same optimization problem up to local relabeling and hence the same optimum. Ties use the earlier plan in V6 order. A question mark is an unresolved sign. We count a stable winner only if every other candidate is excluded.

* [candidates.csv](results/candidates.csv) contains all 5,560 plans. Price bounds are rounded out to integer millionths. Exact and conventional point scores are rounded to the nearest millionth. `outer_edge` indicates a global singleton label reaching an outer warp. `pair_star` denotes the unrestricted two-site edge case.
* [pairs.csv](results/pairs.csv) records 45 signs per workload and ranking using the [position key](results/pair_key.csv). A less-than sign means the first plan costs less. [coverage.csv](results/coverage.csv) reports how many orders each method settles. `joint_site` allows one arbitrary site. `joint` allows all tensors. `rank_only` uses the weaker one-site span argument. `entropy` uses only the direct error-excess inequality. `code` is the feasible conventional construction. `contradictions` counts certified signs differing from exact, with open signs excluded.
* [challenge.csv](results/challenge.csv) contains the 24 selected reversals and two controls. Differences are `g256` minus `g64` in millionths. All winners and [per-plan bounds](results/challenges_by_plan.csv) are available. Each case has 8,192 outputs. [challenge.py](challenge.py) checks the original arithmetic on the archived table using vectorized and scalar paths. The readout of the formal tensor is a separate mathematical check. No neural accuracy or elapsed-time measurement is involved.

## Independent checks

[crosscheck.py](crosscheck.py) has no project imports. It scans the integer patterns by total duplicate count, calculates distances with 70-place decimal arithmetic and integerizes the coefficients at $10^{30}$. It separately reads V9 histograms and traverses each hull edge. For the 50,040 earlier one-site comparisons it uses a weaker $10^{-7}$ theorem allowance and a full millionth per endpoint. It checks strict dominance of each new winner against each rival from the saved intervals. The main proof of these intervals is [THEOREM.md](THEOREM.md) and the [coding lemma](CODING.md).

[small.py](small.py) checks the paired decoder on all 256 two-digit vectors. It also verifies the matroid union maximum and its balanced version on all 6,561 ternary matrices of shape $2\times4$. Exactly 3,264 admit full coverage. [Breakdown](results/bases.csv).

For a coding control take independent bits $c,a,b$. One site knows $(c,a)$ and another knows $b$. The source holds the basis vector for $(c,b)$ when $c=0$ and $(c,a)$ when $c=1$. In one copy, exhaustively trying all one-bit tags from either single site gives rank at most six of eight. On blocks the first sender supplies up to $k$ missing $a$ bits, and the second supplies $k$ binary parity checks on its $b$ sequence. [All 4,166 small matrices](results/tags.csv) are tested by exact binary elimination. For longer blocks with $t$ ones in the flag sequence, when $N-t\le k$ and $t\le k$ the failure probability for uniform binary checks is at most $(2^t-1)2^{-k}$ by a union bound on nonzero kernel vectors. Average over the binomial distribution to get the [reported lower limits](results/tag_bounds.csv) in parts per billion. These controls illustrate why the proof uses block lengths. They cannot establish the general coding lemma by themselves.

The scripts are deterministic. Parameter intervals bound mathematical quantities and rounding error. They are not statistical confidence intervals, and the selected stress tests are not prevalence estimates.
