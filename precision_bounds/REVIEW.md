# Independent checks and related results

## Which bounds come from the literature?

The original [ATG rank theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L407-L445) bounds the fraction of rank remaining across a cut. Put $Q=2^q$, $s=2^b$ and $v=\epsilon^2$. For an identity of dimension $D$ and rank budget $r$, its necessary condition rearranges to

$$
b\ge(1-v)\left(q-\log_2(1+\sqrt{v/(1-v)})\right)D/r-q .
$$

We also compared the equal-area case in Willy Nilsson, [*Rank with unrestricted divisible errors*, v1](https://certxiv.org/abs/certxiv:2612.00081v1), Theorem 2 and the following comparison for equal rectangles. In the small-error regime it implies

$$
b\ge(q-\log_2(1+\epsilon))D/r-q .
$$

Here the denominator is $s$ and the modulus is $Q$. To check the branch for $q=26$, take $\epsilon=1/\sqrt{Q^2-1}<2/Q$. Then $2\epsilon\ln(Q/(1+\epsilon))<104/Q<1-\epsilon$. This places $1+\epsilon$ below the contact point of the tangent estimate. One can also derive this particular inequality by retaining all the eigenvalues in the determinant argument when the numerical block is nonsingular, as in [V11](../composition/GROUPS.md). Nilsson's estimate on equal rectangles needs no decoder.

[Independent calculation](independent.py) uses integer square roots and outward rational bounds on a 400-bit grid. It sums the positive odd-power series for $\ln x$ in $(x-1)/(x+1)$, with an explicit geometric remainder. Both endpoints imply the same ceiling for each bound, including the 87-digit results in [witnesses.csv](results/witnesses.csv). Through 351 crossing labels the two rank tests give the same integer minimum requirement at every tested point. The second requirement is slightly stronger at 3,023 and 3,024. In this table `gap` uses the manuscript and `tangent_gap` uses the comparison. These gaps apply to the specified cut rank.

Nilsson's Lemma 8 also gives the integral congruence class criterion by Smith factors. The [proof here](PROOF.md) states the rational, single-prime version used in the bordered determinant. The sparse chain examples in that paper overlap with [our earlier chain calculations](../separability/RANK.md). We use the square and bordered inequalities as project derivations and make no claim of originality or external review.

## Verification without transcendental functions

[integer_verify.py](integer_verify.py) imports none of the project code. It verifies the last excluded bit for the two project inequalities at each $j=11,\ldots,17$, together with the manuscript exclusion below 26. It only needs rational arithmetic and the elementary bounds listed in the [proof](PROOF.md). Run it separately with `python -B precision_bounds/integer_verify.py`. The [output ratios](results/integer_bounds.csv) permit exact cross multiplication.

## Matrix tests

[matrix_check.py](matrix_check.py) checks the algebra on the following finite set.

| Family | Number | Construction |
|---|---:|---|
| Complete ternary grids | 59,049 | Every $3\times3$ residual with entries $-1,0,1$, once at each $(q,b)=(1,1),(1,2),(2,3)$ |
| Deterministic random | 1,080 | 180 matrices of size four at each of six parameter pairs, with seeds in the script |
| Grouped fixtures | 18 | Blocks of sizes $(3),(2,3),(2,2,3)$ at $q=1,2,3,5,13,26$ and $b=2q$ |

For 971 singular inputs, the characteristic coefficient argument selects a principal restriction and the code checks both its dimension and the rank condition. For the other 59,176 matrices, determinantal divisors from **all** minor sizes give the Smith exponents. We test the square divisibility, each intermediate counting inequality and the truncated sum. There are 10,127 examples with a strict drop in minimum congruent rank, including 34 below half.

For the bordered calculation the script evaluates 247,171 determinants in two ways. One uses the columns of $F^2$, the other uses $B-2sI$ and two copies of $sI$. They agree, with 128,606 nonzero values. Each nonzero value meets the valuation lower bound and a norm upper bound checked by integer arithmetic. In 8,920 matrices with positive predicted valuation, nonzero square and rank reduction, a minor attains the predicted valuation. This does not show that the final precision inequality is tight. [Per-family counts](results/matrix_checks.csv).

These fixtures target algebraic steps. Many are outside the main relative tolerance. They do not exhaust the large matrix search space or constitute a proof of the general result.

## Decoder checks

[bridge.py](bridge.py) evaluates every within-group position for seven small mixed-radix systems, including shortened groups, using exact fractions at modulus 32. It checks 7,785 entries, distinct powers and 685 row bounds. The rank, price, precision and per-row norm statements for the archived dimensions follow by [calculation](BRIDGE.md). The ten-plan comparisons reuse V9 histograms, interval arithmetic and rank functions. The full archived sweep was independently checked in [V9](../trace_study/METHOD.md).
