# A common reader resolves the 36 archived winners

**Decision.** All 556 V14 inputs now have certified winners for both ordinary price and its combination with the recorded hardware score. All retain the original exact-score choice. Of the last 36, 24 choose `g64` and 12 choose `g256`. The two decisions that a hindsight timing oracle would have improved [therefore remain unchanged](ARCHIVE.md). This is a statement about optimization under a fixed mathematical contract.

The [triangle proof](TRIANGLE.md) uses three small alphabets, special rank thresholds and rotations of an equilateral triangle. Those steps do not scale to these histograms. A **different argument** below preserves its useful step of producing integral congruence before invoking the modular theorem. We use a common reader and a sum of at most two local products. Neither argument is an upstream ATG theorem. Both are derivations for review.

[All 36 margins](results/traces/winners.csv) · [Archive coverage](results/traces/coverage.csv) · [Fresh cases](results/fresh/coverage.csv) · [Integer checker](filter15.py)

## The common-reader bound

Let $Y$ be a product of shared labels, each of which is read at one fixed site $A$ and at least one other site. Let $S$ be the set of sites, $\Delta=W(S)$ half the convex hull perimeter in the plane, $w$ the ordinary price of $Y$, and $M=\|Y\|_F^2$ the number of assignments. Every row at $A$ specifies exactly one correct word of the other readers. Suppose that
$$
 QZ=QY+E+Q^2J,\qquad E,J\ \text{integral},\quad
 \|E\|_F^2\le M(1+\epsilon),\quad
 Q=2^{26},\quad \epsilon=1/(Q^2-1).
$$
There is no prior support constraint. In particular the other readers may disagree. For the supremum of ordinary planar spectral values we obtain
$$
 \boxed{\mathcal P(Z)\ \ge\ w-\Delta\log_2\!\left(\frac{3}{(1-\epsilon)(1-2/Q)}\right)
 \ \ge\ w-\frac{317}{200}\Delta.}
$$
The last comparison follows by raising positive rational quantities to the 200th power, checked in [filter15.py](filter15.py). No decoder property or bound on the size of $J$ is needed.

### 1. Pay for a subset just once per product

Suppose a sum $U$ of $L$ local images of $Z$ is integral and agrees modulo two with $Y$ restricted to a fraction $p>0$ of the rows at $A$, with the other rows zero modulo two. Then
$$
 \mathcal P(Z)\ge w-\Delta\log_2(L/p). \tag{1}
$$

For $n$ copies, the agreement set has density $p^n$. Permute the symbols independently in each label and copy, applying each permutation at all its readers. This preserves the target, acts transitively on assignments and is local. The expected number of uncovered assignments after $m$ random translates is at most $M^n\exp(-mp^n)$. Thus $m=\lceil(n\ln M+1)/p^n\rceil$ translates suffice. Use the full assignment at $A$ to retain each row only in its first covering translate. This step would require a different justification without a common reader.

The sum is integral and congruent to $Y^{\otimes n}$ modulo two. Its ordinary supremum is at least $nw$ by the [integral congruence case of Modular approximation of shared labels](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2030-L2064) and [modular flat existence](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1279-L1288). Expanding gives at most $m L^n$ local images of $Z^{\otimes n}$. At each ordinary evaluation the [ordinary sum inequality](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L671-L691) bounds the value by $n\mathcal P(Z)+\Delta\log_2(mL^n)$. Divide by $n$ and pass to the limit to obtain (1).

### 2. Use the energy budget to find cheap rows

Call a row usable if the residual at its correct word $y$ has magnitude strictly below $Q$. Let $p_0,p_1$ be fractions of **all** rows that are usable and have respectively zero or one nonzero off-target residual. Each other row costs at least two units of squared energy, including any unusable row, which costs at least $Q^2$. Therefore
$$
 p_1+2(1-p_0-p_1)\le1+\epsilon,\qquad 2p_0+p_1\ge1-\epsilon .
$$

If $p_0\ge(1-\epsilon)/3$, keep just these rows. Divide each by the largest power of two dividing $Q+E_y$ in its row of $QZ$. The divisor is at most $Q$, since $0<Q+E_y<2Q$. The output is integral with the correct parity everywhere because $Q^2J$ remains even. This uses $L=1$.

Otherwise $p_0+p_1>2(1-\epsilon)/3$. For each remote site and each of its local basis words, choose an independent uniform odd residue in $[1,Q-1]$. Let $h(x)$ be the integer product of the chosen weights for remote word $x$. In a row with one bad word $b\ne y$, the probability of $h(y)=h(b)\pmod Q$ is $2/Q$. Indeed one site differs, and conditional on the other weights one unused uniform odd factor must take one specified value. Independence across rows is unnecessary. Some choice retains at least $(1-2/Q)(p_0+p_1)$ of all rows, including all usable zero-error-off-target rows.

For a retained one-error row multiply the entry at $x$ by
$$
 h(x)-h(b).
$$
This is a sum of **two** local products, one using the remote factors and one using only the scalar $-h(b)$ at the common reader. At $A$ choose coefficients $(0,1)$ instead on the clean rows and $(0,0)$ on discarded rows. The offending cell vanishes exactly. At the correct cell the integer $(Q+E_y)(h(y)-h(b))$ has two-adic valuation at most $26+25=51$. Divide this row by its power of two, absorbing the division and the factor $Q$ into the two linear maps at $A$. All terms containing $Q^2J$ remain even after division. Clean rows use their earlier divisor. The two summands need not individually be integral. Their sum is integral and has the required congruence.

In both cases $p/L\ge (1-\epsilon)(1-2/Q)/3$, proving the bound. This is an existence argument. The masks may depend on a representative's residuals. They are neither a practical planner nor a claim that a hash exchange is free.

## Archive application

The analysis takes the larger of the [V14 lower endpoint](../unrestricted/BOUND.md) and this new lower bound wherever the label supports intersect. The source reads every direct label, even when several warps use it. When a staged plan lacks a common reader its previous lower bound stays in place. All upper endpoints remain the original feasible single-split construction. Of 5,560 plans, 4,197 have a common reader and 4,180 receive stronger lower bounds.

| Objective | V14 open pairs | Newly certified | Still open | Certified winners | Changes vs exact |
|---|---:|---:|---:|---:|---:|
| Price | 2,649 | 2,593 | 56 | 556 / 556 | 0 |
| Hardware plus price | 976 | 860 | 116 | 556 / 556 | 0 |

Each objective contains 25,020 comparisons. All previous signs were reproduced and retained. The remaining uncertainty cannot change a winner. It can matter for a longer shortlist. The calculations use outward integer bounds in units of $2^{-92}$ with an extra half millionth allowance per price. For the combined score we bound the positive normalizing median from both ends. In each of the 36 decisions the two hardware terms agree, so only their price difference matters.

The smallest padded margin is **0.180452580652** on `new` case 174, pattern `repeat256`. The nominal `g64` minus `g256` price difference is 1.118968610018. For `g64` the whole width is $\sqrt{1+1/16}+1/4$, while the feasible `g256` code saves $\sqrt{1+49/256}$ from one outer single-consumer label. Subtracting the `g64` loss cap and allowing one millionth gives the stated positive gap. A separate 75-digit calculation rebuilt the 36 margins from [histograms](../trace_study/results/histograms.csv), [additional inputs](../trace_study/results/new_h8.csv) and [label masks](../trace_study/results/catalog.csv), checking the original rounded prices, outer singleton availability and hardware equality. [The winner file](results/traces/winners.csv) includes both calculations.

The larger replay tables `plans.csv` and `decisions.csv` in `results/traces` store integer endpoints and the 45 signs per row in [V14 pair order](../price_feasibility/results/pair_key.csv). A question mark means the intervals overlap. A tie of equal histograms is exact under the common contract. [Replay instructions](README.md#reproduction) describe the packaged tables.

## Post-hoc check on fresh inputs

[This additional calculation](fresh_filter.py) was designed after measurement. It leaves the [frozen experiment](PROTOCOL.md) untouched. It uses the recorded features and development model without consulting confirmation timing values. The 288 distinct prefixes of the 32 confirmation seeds were re-created and their histograms compared against an independent scalar walk. The price is constant across sizes, while hardware and fitted terms can vary. Costs are compared at each of 2,400 cases. These are correlated repeated decisions.

For each list in the recorded order, require its next plan to precede **every** remaining candidate for all allowed prices. For a fixed extra score $e_i$, the sign test is on $P_i-P_j+(e_i-e_j)\operatorname{median}(P)$. Computation uses exact rational arithmetic for the fixed score ratios, including the fitted binary64 values, and interval arithmetic for prices and their median. The original mathematical order is required to match the recorded list first. This is a sufficient certificate. An unresolved comparison does not exhibit a reversal.

| Policy | V14 first choice fixed | New first choice fixed | V14 ordered three fixed | New ordered three fixed |
|---|---:|---:|---:|---:|
| Pure price | 2,055 | 2,390 | 415 | 2,310 |
| Hardware plus price | 2,055 | 2,390 | 1,325 | 2,365 |
| Fitted rule plus price | 2,121 | 2,400 | 2,009 | 2,398 |

First choices refer to the zero-probe policies. The fitted base changes at the three-probe budget as specified before confirmation. The ten open first choices for pure and combined price all come from one prefix, depth 8, pairs, seed 61028, group 354. Both tails and all five sizes share that prefix. The two open fitted three-plan orders are cases 2883 and 2888. On the 320 primary cases the fitted-plus-price rule has both its first choice and its entire ordered top three fixed in every case. For a fixed ordered list and the same probe outcomes, the selected schedule is fixed too. This does not predict the outcome of new probes or the effect of a different cost rule.

**Conditioning on the original probes.** A separate outcome check uses the five selection blocks only, never the evaluation blocks. A candidate is guaranteed to be among the three if it provably precedes at least seven others. Exclude alternatives that provably follow at least three. If the original selected plan is guaranteed in and its probe median strictly beats every other possible member, the outcome is fixed. A tied median also suffices if the original plan provably precedes that alternative. This certifies the two uncertain fitted orders at the level of their actual choices. Thus all 2,400 fitted-plus-price selections are fixed at both budgets, conditional on the original probes. The corresponding three-probe counts are 2,363 for pure price and 2,383 for the hardware combination. On the primary 320 cases all three rules have their three-probe outcomes fixed. These are mathematical sensitivity checks on existing observations, with no new runtime measurement.

The remaining open decisions, sharpness of the filter bound, and a replacement for the common-reader assumption remain research questions. The contraction proof for the small triangle and these certificates should be evaluated independently of the hardware evidence.
