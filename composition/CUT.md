# Direct ATG test on the V6 auxiliary tensors

## A rank target from the V9 planner

Separate the original global source $(0,0)$ from all other sites in the [V6 placement](../planning/MODEL.md). The opposite side contains the warp consumers and the optional shared source. A direct label or a prefill copy crosses this cut. An already staged lookup lies entirely on the other side. Let $n$ count crossing labels. The flattening of the original product across this cut has ordinary matrix rank $16^n$, including when some other labels are internal.

The [V9 optimal block](../separability/PROOF.md) for a direct label isolates the source. Its consumers span less than one, while a part containing the source and any consumer has width at least one. A prefill copy has two terminals and only one possible split. For either kind of crossing label, the completion replaces two of the diagonal symbols by one factorized block across this cut. Its rank goes from 16 to 15. For internal labels both the target and the completion have rank one across this cut.

Consequently the explicit V9 product with $j$ corrected crossing labels would have source-cut rank
$$
R_j=15^j16^{n-j},\qquad R_j/16^n=(15/16)^j .
$$
This ratio describes one concrete realization of the V9 choices. Other tensors with its aggregate price need not have this rank.

**Which corrections come first?** Across the entire [placement alphabet](../trace_study/results/catalog.csv) the smallest direct or copy saving is above 0.0698 and the largest internal saving is below 0.0476. [traces.py](traces.py) compares outward bounds. Every candidate has at least 5,976 crossing labels. Thus the first 351 and the first 3,024 selected corrections on every candidate in the archived analysis would all cross the cut. These are the earliest V9 pair reversal and the earliest change of winner, respectively. The numbers count labels in the mathematical budget, without a claim about runtime.

## A necessary condition, even for non-product representatives

The [manuscript's rank theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L424-L440) gives a lower bound on the flattening rank of **any** global representative satisfying the fixed grid and norm constraints. Let $Q=2^{26}$ and $\epsilon^2=1/(Q^2-1)$. To reach a rank at most $R_j$, it is necessary that

$$
b\ge
\left\lceil
(1-\epsilon^2)\left(26-\log_2\left(1+
\frac{\epsilon}{\sqrt{1-\epsilon^2}}\right)\right)
\left(\frac{16}{15}\right)^j - 26
\right\rceil .
$$

This argument is for a product of shared labels as the **target**. The approximating tensor can mix the labels arbitrarily. No literal multiplication of corrected factors is assumed in the lower bound.

| Corrected crossing labels | Certified lower bound on fractional bits |
|---:|---:|
| 10 | 24 |
| 11 | 27 |
| 351 | 179,083,400,049 |
| 3,024 | More than $1.49\cdot10^{86}$ |

At $b=q=26$, eleven already fail the necessary condition. This conclusion even holds at relative Frobenius error $1/10$. In fact $(1+1/\sqrt{99})^7<(109/99)^7<2$. Therefore the theorem requires a rank fraction above $(99/100)(26-1/7)/52$, which exceeds $(15/16)^{11}$. The [independent script](verify_composition.py) checks these comparisons by integer powers.

The [precision table](results/source_cut.csv) uses lower rational endpoints before rounding up. Large values are recorded by decimal length and leading digits of a certified lower bound. The table describes a necessary condition. It does not predict the number of precision bits required to reproduce just a ranking.

## Achieving ten on all candidates

For each trace choose a pattern of maximum V9 saving, breaking ties in favor of greater multiplicity and then smaller catalog index. At least 15 copies of the selected pattern occur in every plan. All selected patterns cross the source cut. Thus for $1\le j\le10$ there is a V9-optimal allocation of the first $j$ permissions to identical supports.

Group the $j$ labels into a single alphabet of size $N=16^j$. Make $h=N-15^j$ disjoint pair completions, isolating the source on each pair. There is room since $2h\le N$. Keep every other label exact. There is one global decoder. Each altered cell has either one step or a modular term, multiplied by 0 or 1 from the exact labels. The squared relative error is $h/(NQ^2)\le1/(2Q^2)$. Rank across the cut is exactly $R_j$. This proves feasibility for the **rank target** at ten, matching the exclusion at eleven. It is an existence argument on a formal product of very large alphabets.

### Price at the same rank

For a chosen pattern of width $W$ and consumer span $H$ put $x=2-2^{H/W}$. Each completed pair has ordinary log price $H$, each singleton has price zero. They occupy distinct blocks at all sites of the pattern. By the [direct-sum rule](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L622-L638), the exponentiated group price and its independent counterpart are

$$
2^{J_{\rm group}/W}=N-hx,\qquad
2^{J_{\rm independent}/W}=(16-x)^j.
$$

The convex function $(1-x/16)^j$ on $[0,1]$ lies below the chord joining its endpoint values. Thus the grouped price is at least the independent price, strictly larger for $j>1$ and $0<x<1$. They agree for a two-site label. At ten, 4,720 of 5,560 candidates matched both rank and price. The remaining 840 matched rank and had higher price. This compares explicit representatives. A better joint code for the same rank and sites remains possible.

**Further control.** Correct all eight disjoint pairs in a single 16-letter label at the best support. Its price becomes $3W+m$ with $m$ the best two-part width from V9. The saving is $W-m$, and its global squared relative error is $1/(2Q^2)$. This additional search is over the identity of the one label to fully correct, with no assumption of global optimality among arbitrary representatives.

[Per-candidate choices](results/traces.csv) record the top pattern, multiplicity, source count and prices in millionths. [All 21 decision settings](results/orders.csv) compare the ten independent and ten grouped budgets and the full single-label control. No order, first choice or shortlist changed in either the pure or combined ranking on any of the three panels. The main script compares raw intervals and six-place values. A [second calculation](verify_composition.py) uses the V9 tables, high-precision decimal arithmetic and explicit pairwise comparisons of the six-place scores.

## Limits

This is a direct application of an ATG theorem to a classified family of auxiliary tensors. Independent formal labels, warp coordinates and free local decoding are separate modeling choices. A source-cut rank bound cannot rule out all ways of attaining a particular scalar price or making the same choice. It also cannot certify a hardware speedup. A conventional planner using the same blocks and the same geometric prices will make the same decisions.
