# V9 · Assumptions, algorithms and verification

## Prices

Each dynamic cell within a block and round gives a formal 16-symbol sharing label. In the plane put the source at $(d,0)$ and a consumer at $(0,(i+1/2)/n-1/2)$ for each active warp $i$ of $n$. Direct accesses have $d=1$ and local accesses have $d=1/4$. Each prefill copy is a separate two-site label at distance $3/4$. Write $H$ for the span of the consumers, $W$ for the half-perimeter of the convex hull including the source and

$$
m=\min_{A\sqcup B=S,\ A,B\ne\varnothing}(W(A)+W(B)).
$$

Here $m\le H<W$ because isolating the source is allowed. For direct accesses $m=H$ since any part containing a consumer and the source has width at least 1. For a local label the best split can depend on interior consumers. If the two groups' consumer intervals overlap, their lengths sum to at least $H$. Each width dominates the corresponding length. Otherwise the split is a prefix and suffix in sorted order. Thus it suffices to test the source alone and each prefix or suffix with the source. [geometry.py](geometry.py) also independently enumerates every bipartition for the 529 possible nonempty placement patterns, including the copy.

Use the [Euclidean rule](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L10-L53) and the [V7 derivation](../separability/PROOF.md) from the [arithmetic shared-label theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910). Write $Y$ for one diagonal sharing tensor. For each enabled label choose

$$
Z=Y+R/2^{26}+2^{26}B,\qquad R,B\text{ integral},\quad \|R\|_F^2\le1.
$$

The norm is over the **whole individual label**. Local rounding followed by reduction modulo $2^{26}$ recovers each entry. We allow magnitudes up to at least $2^{26}$ and ignore the cost of reconstruction. Exact reconstruction in V6 uses $R=B=0$. V7 gives the following optimal ordinary prices per label.

| Regime | Allowed corrections | Price |
|---|---|---|
| Exact | Neither | $G=4W$ |
| Numerical only | One numerical step | $G$ |
| Modular only | Arbitrary modular terms | $G$ |
| Joint | Both | $J=W\log_2(14+2^{m/W})$ |

The attainment argument combines two symbols in a rank-one block with off-diagonal entries $2^{-26},2^{26}$. The V7 proof uses real tensor powers to show optimality. In V9 the sum of independent objectives and the free local decoders are **new modeling assumptions**. Multiplying these representatives can produce a different grid and many cross terms. No single global error bound follows. The equality of prices under the first three regimes describes the minimum over the admissible representatives.

## Controls

* **Interpolation** uses $C=(W-m)\log_2 15+4m$. It is exact for a path model on a line under the V7 contract. Here most sites are planar. Convexity of $x\mapsto\log_2(14+2^x)$ gives $C\ge J$. This is an upper surrogate on these sites.
* **Spread** uses $W+0.02H$. It drops the split calculation. See the [analysis plan](PROTOCOL.md) for the scope of the fit.
* **Quadratic** uses $W+0.015H+0.011H^2/W$. It was chosen after examining the [two-sample challenge](SWAP.md). For the difference `g256` minus `g64`, the differences in total $W$ and $H$ are approximately $-2.542721$ and $130.5$ on both inputs. The differences in $\sum H^2/W$ are 51.811234 and 53.369138. Fixing the first coefficient to 0.015 permits a second coefficient between roughly 0.010966 and 0.011295. Choosing 0.011 makes this a fitted comparator.
* **Direct block enumeration** uses the same representatives and objective. A conventional two-symbol determinant completion has one special component priced at $m$, plus 14 single-symbol components. In a product of $n$ copies with $k$ special positions, the number of component strings with that count is ${n\choose k}14^{n-k}$. The induced exponential rate gives
  $$
  \max_{0\le p\le1} W\big(h_2(p)+(1-p)\log_2 14\big)+pm,
  $$
  where $h_2$ denotes binary entropy. This is increasing in the split price. Evaluate the cheapest of all splits. The derivative vanishes at $p=2^{m/W}/(14+2^{m/W})$, which gives $J$. [blocks.py](blocks.py) instead solves the derivative equation by bisection. It agrees on [every pattern](results/blocks.csv) after 12,681 split checks. This alternative takes the type-count objective as given. The lower bound against arbitrary representatives still uses the V7 argument. Agreement is a calculation check, with no claim of a new conventional proof of the general theorem.

## Allocation and ordering

For an absolute budget $j$, start with $\sum G$. Subtract the $j$ largest positive individual savings $G-J$ or all savings if fewer are available. An exchange of any smaller selected saving with a larger omitted one proves optimality. The [budget-matched controls](matching.py) use the same rule with $J$ replaced by their own proxy. For spread and quadratic multiply their label prices by $\log_2 15$. This aligns all controls for a single consumer. Multiplying every full-budget score by that constant leaves the real full-budget orders invariant. The control tables at full allowance use the original unscaled scores. The cap is applied independently to each candidate and workload.

Prices and the archived hardware score are rounded to six decimal places at the policy boundary. With ten plans, define $M(v)$ as the sum of the fifth and sixth sorted entries. For hardware $h$ and price $z$ compare $h_i M(z)+z_i M(h)$ directly using integers. This is equivalent to the V6 sum of normalized scores since both medians are positive. Pure ranking uses $z_i$. Ranks use the declared [menu order](../phase2/cases.py) within ties for selecting a winner and shortlist. All pair signs retain ties explicitly.

## Checks and precision

1. [trace_inputs.py](trace_inputs.py) restores the archived inputs and reference hashes. It records occupied warp masks during a call to the existing V6 estimator. An independent scalar walk constructs the same counts from base digits, rounds and query positions without the estimator. The checks cover all 1,700 original plans and 3,840 plans on [additional inputs](extra.py). From the masks we recover every original six-place price and all archived rankings. The archived hardware formula and resource profiles are held fixed.
2. Each distance uses an integer square root with outward rounding. Label prices use integer intervals in units of $2^{-92}$. For the exponential with argument at most one, the 32-term expansion after the constant has an omitted tail below $3/33!<2^{-92}$. Logarithms use the [rational series bounds](../separability/bounds.py). Each per-label interval is narrower than 500 internal units. A second implementation walks all bipartitions at 80 decimal digits. Published decimal label bounds are rounded outward to 18 places.
3. [decisions.py](decisions.py) sorts upper savings to lower-bound the residual price and lower savings to upper-bound it. These curves are affine between the union of their breakpoints. [all_budgets.py](all_budgets.py) widens each bound by at least half a micro-unit. If adjacent sorted intervals are disjoint in the same order at both ends, the order holds throughout. A tie is accepted only for identical histograms and, for combined comparisons, identical hardware too. The pure order fixes the two median entries, so the cross-multiplied combined comparisons are also affine. Subdivide uncertain intervals until decided. The joint run used 43,869 endpoint tests and 22,824 accepted affine intervals. There were no unresolved points or rounding changes.
4. [brute.py](brute.py) independently recomputes label prices by exhaustive bipartitions, quantizes per-label prices and savings at $10^{-13}$, expands multiplicities and enumerates every budget via integer prefix sums. It compares raw and six-place orders for pure and normalized scores using NumPy. The combined arithmetic here is floating point. The independent scan checks the interval proof and is not itself a proof.
5. [controls.py](controls.py) performs separate full-budget raw and rounded checks across both panels. [swap.py](swap.py) constructs the stress test and verifies it with independent direct counts and separate high-precision calculations. The archived panels, additional inputs and post hoc stress test are reported separately.

## Files

* [catalog.csv](results/catalog.csv) maps integers to source offsets in sixteenths, warp counts and bitmasks. Entries such as `17x24` in the [histograms](results/histograms.csv) mean 24 labels of catalog ID 17. New traces are split by depth [7](results/new_h7.csv), [8](results/new_h8.csv) and [9](results/new_h9.csv). [Input hashes](results/new_inputs.csv) fix the rows, table and output for each additional case.
* [candidates.csv](results/candidates.csv) and [pairs.csv](results/pairs.csv) give ordinary price units, one-based stable positions and pair signs. Negative means the left price is lower. [Sampled budgets](results/ablation.csv) include zero and saturation. [Changes](results/changed_orders.csv) include full before and after orders.
* The `control_*.csv`, `swap.csv` and `interior.csv` price columns are integers in millionths. `H16` is a sum of spans in sixteenths. `final` in the swap file means joint. Competition ranks start at 1, tied alternatives share a rank. The [run-length encoding](results/all_orders.csv) gives inclusive intervals with ranks in fixed menu order. [Matched ranges](results/matched_ranges.csv) include only intervals where the orders disagree. All budgets beyond 221,099 are identical to the final one.
* The [summary](results/summary.json) records programmatic totals. Costs are abstract price units. There are no device measurements, no latency estimates and no uncertainty claims about a larger population.
