# A bound for a global numerical error

This is a corollary derived for the project. The proof invokes the exact congruence conclusion of the [ATG shared-label theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1862-L1910), the [existence theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1177-L1184), the [ordinary direct-sum rule](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L622-L642) and the [flat diagonal law](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L753-L764). We use the full direct-sum expression before the weaker maximum estimate. We make no claim of priority or external validation.

## One product, one error tensor

Take a product $Y$ of independent diagonal sharing labels on the same Euclidean flat, grouping all tensor legs at each point. A label on sites $P_i$ has dimension $d_i$. Let $S=\bigcup P_i$, $D=W(S)>0$ and $w=\sum_i W(P_i)\log_2 d_i$. The [ordinary geometric price](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L10-L53) of the product is $w$. Use $\mathcal P$ for the supremum of ordinary log prices on the whole flat.

Define a global representative
$$
Z=Y+R/2^b+2^q M,\qquad R,M\text{ integral},\qquad b\ge0,\ q\ge1.
$$

The squared grid error $K$ bounds $\|R\|_F^2$ on the entire product. Exact, numerical-only, modular-only and joint choices respectively allow neither correction, only $R$, only $M$ and both. Additional independent entrywise limits may be imposed to guarantee rounding. The upper bound on the optimum just needs $Y$ feasible. We use an infimum so no attainment assumption is necessary.

**Proposition.** If the ordinary tensor rank of $R$ over the chosen field is at most $k$, then
$$
2^{\mathcal P(Z)/D}\ \ge\ 2^{w/D}-k.
$$

In particular one can take $k=K$. Every nonzero integer entry consumes at least one squared grid unit, and each nonzero cell is a simple tensor. For $k<2^{w/D}$ the infimum $J$ over such representatives satisfies
$$
w+D\log_2(1-k\,2^{-w/D})\ \le\ J\ \le\ w .
$$

**Proof.** The integral tensor $T=Z-R/2^b$ is congruent to $Y$ modulo two. Hence $\mathcal P(T)\ge w$ by the manuscript. For each ordinary spectral value $H$, its exponential $F=2^{H/D}$ is additive on direct sums over $S$. A sum of tensors is a local restriction of their direct sum. Therefore $F(T)\le F(Z)+F(-R/2^b)$. Any nonzero simple tensor has value one, and a zero tensor has value zero. A rank-$k$ decomposition bounds the second term by $k$. Taking suprema proves the inequality. This uses only that all values have the same scale $D$ on the given finite set. It requires no additivity of the supremum on arbitrary inputs.

In the exact and modular-only regimes $k=0$, so the optimum equals $w$. In the numerical-only and joint regimes the lower endpoint can be smaller. Even when no finite decision changes, **the unrounded optimal price need not be identical to the exact price**. The claim at finite precision below concerns ranking and rounded scores.

**Sharpness on two sites.** For $Y=I_d$ at distance $D$, $b=q\ge2$ and $0\le k\le\lfloor d/2\rfloor$, replace $k$ disjoint identity pairs by blocks with entries $(1,2^q;2^{-q},1)$ in row order. Each has rank one, with one numerical step and one modular entry. The result has rank $d-k$ and price $D\log_2(d-k)$, exactly the bound. Ordinary matrix rank proves optimality here without ATG. Indeed the integral part has odd determinant and subtracting a rank-$k$ tensor loses at most $k$ ranks.

## A second proof for many repeated supports

Suppose $m$ labels with the same set of sites $P$ have size 16. They are a single diagonal of dimension $U=16^m$ after regrouping the local coordinates. If at most $K<U$ cells of $R$ are nonzero, inspect the grouped coordinate at one site of $P$. Remove every value seen there among those cells. Project all sites of $P$ to the surviving coordinates of this group, leaving all other factors untouched.

The numerical error vanishes. The retained target is an ordinary product with at least $U-K$ values in this group. The projected representative is integral and congruent to that target modulo two. The exact theorem and monotonicity under restriction give
$$
J\ge w+W(P)\log_2(1-K/U).
$$

This uses the number of nonzero cells instead of tensor rank. It also avoids any subadditivity estimate. All 5,560 candidate traces have a group of at least 78 identical supports. This second argument alone certifies unchanged six-decimal scores for every $K\le2^{290}$ on the dataset.

## Applying the first bound to the traces

The V6 formal sites are described in [the original model](../planning/MODEL.md). The global source is $(0,0)$, the optional shared source is $(3/4,0)$ and all consumers are on $x=1$. The first round covers every warp. A staged plan includes the prefill. Thus the site union has width
$$
D=\sqrt{1+h^2}+h,\qquad h=\frac{n-1}{2n}
$$
for $n$ warps. The shared source lies inside the hull. The program checks both coverage and the presence of a global source.

Work in integer units of $2^{-92}$. Let $w_-,w_+$ and $D_-,D_+$ bound the two prices in those units. Let $u$ be the known rounded geometry in millionths. Compute
$$
a=\left\lfloor w_-/D_+\right\rfloor,\qquad
g=w_- - \left\lceil (2u-1)\,2^{92}/(2\cdot10^6)\right\rceil .
$$
We check the opposite endpoint gives the same floor. The integer $g$ conservatively bounds the distance to the next lower rounding boundary. All are strictly positive. At $K\le 2^{a-p}$ with $p\ge1$, the price loss in internal units is at most
$$
\frac{2D_+}{2^p-1},
$$
since $-\ln(1-x)\le x/(1-x)$ and $1/\ln 2<2$. Choose $p$ so this is below $g-1$. A single integer exponent valid for all candidates is the minimum of their $a-p$. This is a **sufficient** exponent. Failure of one such test does not establish a different optimum.

The limiting candidate is `g256` on additional case 62. It has 5,976 labels, $a=20557$ and $p=22$. Thus the declared common bound is $K\le2^{20535}$. The raw intervals, the median-normalized mixed intervals and the six-place comparisons were checked separately for all pairs. A tie requires identical placement histograms and, for the mixed comparison, identical hardware. Permuting identical label factors is a coordinate permutation at each site and preserves both the grids and error budget. These genuinely tied feasible sets justify retaining the ties.

**Interpret the exponent in its natural scale.** Even the smallest trace target has $\|Y\|_F^2=16^{5976}=2^{23904}$. At $b=26$ a relative budget of $2^{-28}$, as for one 16-symbol label with one step, would allow $K=2^{23900}$ on that candidate. This lies far outside the certificate. The result applies to a fixed absolute budget, including one unit per original label counted globally. It does not exclude dense errors under a fixed relative allowance. A full product also has a formal dimension far beyond what we materialize.

## Independent verification

[certify.py](certify.py) reads the V9 histograms, regenerates the two synthetic inputs and uses interval bounds on every candidate. [independent.py](independent.py) reads the raw CSVs directly with standard-library Python. It derives the geometry in decimal integer units of $10^{-30}$, uses the independent convex chord bound $-\log_2(1-x)\le2x$ for $0\le x\le1/2$ and checks every pair explicitly. Both proofs agree for the declared budgets. The second script verifies rounding by both bounds and verifies the raw intervals with the stronger global bound.

[Archived candidates](results/archived.csv) · [Additional candidates](results/new.csv) · [Swap inputs](results/swap.csv) · [Sensitivity of the certificates](results/thresholds.csv) · [Pair signs](results/pairs.csv) · [Column key](results/pair_key.csv)
