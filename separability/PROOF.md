# A one-step separability result for a shared label

This is a derivation for a restricted model. The proof uses the exact congruence case of the [arithmetic shared-label theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910), the [flat diagonal law](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L753-L763) and [ordinary spectral rules](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L622-L634). The placement formula below is our consequence of those statements. We make no priority claim and have no external proof review of this derivation.

## Contract

Let $S$ be at least two distinct points in a Euclidean flat. Write $W(U)$ for normalized mean width and $W=W(S)>0$. Use a single shared label

$$
Y=\sum_{j=0}^{d-1}\bigotimes_{x\in S}e_j,\qquad d\ge 2.
$$

Write $\mathcal P$ for the supremum of ordinary log prices over the whole flat as in the manuscript. For each such price $H$, restriction by a linear map at each site can only decrease it. Products add. The scale for direct sums on $S$ is $W$, so $2^{H/W}$ adds when every site uses disjoint blocks. All these prices agree on products of shared labels. These properties also give $\mathcal P(Z^{\otimes n})=n\mathcal P(Z)$. No additivity of a supremum across different tensors is needed.

Take $1\le b\le q$, $s=2^b$ and $Q=2^q$. Choose a representative $Z$ with entries in $s^{-1}\mathbb Z$. Allow

$$
Z=Y+R/s+QH_0,\qquad R,H_0\ \text{integral},\qquad \|R\|_F^2\le 1 .
$$

Here $L=-R/s$ and $G=-QH_0$ in the manuscript's notation. Because the target and wrap are integral, the error is automatically on the grid. Its squared budget permits either zero or **one signed unit in one cell of the whole tensor**. The relative budget is $1/(s\sqrt d)$. An optional absolute bound $|Z_i|\le C$ is common to all candidates and $C\ge1$. We compare the minimum of $\mathcal P(Z)$ at each placement.

| Regime | Numerical term | Modular term |
|---|---|---|
| Exact | zero | zero |
| Numerical | bounded | zero |
| Modular | zero | arbitrary multiple of $Q$ |
| Joint | bounded | arbitrary multiple of $Q$ |

The grid, target, sites, objective and cap remain fixed across ablations. For $b\ge2$, rounding and reducing modulo $Q$ recovers each *individual entry*. At $b=1$ the residual can be a tie. That case is an approximation experiment without a guaranteed nearest-integer decoder.

## Proposition

For the exact, numerical-only and modular-only regimes the optimum is $W\log_2 d$. The joint optimum is also $W\log_2 d$ if $b<q$ or $C<Q$. When $b=q$ and the magnitude cap permits $Q$, put

$$
m=\min\left\{W,\ \min_{\varnothing\ne A\subsetneq S}
       \left(W(A)+W(S\setminus A)\right)\right\}.
$$

The optimum then equals

$$
\boxed{\quad W\log_2\!\left(d-2+2^{m/W}\right).\quad} \tag{1}
$$

The theorem concerns the ordinary price of the best admissible representative. The arithmetic feature is the feasible set. The original V6 scorer never searches this set. The general formula here leaves $b>q$ open.

### Upper bound by explicit representatives

The base choice is $Z=Y$. For a split $A,B$ let $u_i$ denote the all-$i$ basis tensor on $A$ and $v_i$ the corresponding tensor on $B$. Keep the $d-2$ other symbols unchanged and replace the 0 and 1 block by

$$
(u_0+s u_1)\otimes(v_0+s^{-1}v_1).
$$

The off-diagonal coefficients are $1/s$ and $s=Q$. This is feasible, and changing both signs also works. On each group the factor is equivalent to a binary shared label by an invertible local rescaling. A singleton contributes zero. The product costs $W(A)+W(B)$. The remaining $d-2$ terms are separate simple blocks of zero log price. Applying the ordinary direct-sum rule gives (1) for this split's width sum in place of $m$. Taking the cheapest choice proves the upper bound.

### Lower bound, first reductions

The [modular flat existence result](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1177-L1184) permits the arithmetic theorem in the required dimension. Its exact congruence case says that an integral tensor congruent modulo two to a product of shared labels has ordinary supremum price at least that product's price. We will apply this to actual integral projections. We use no estimate based on GPU resources.

If $R=0$ the congruence case applies immediately. If $R$ changes a diagonal entry $j\ldots j$, multiply the $j$ coordinate at **one** site by $s$. The affected entry becomes odd, the other diagonal entries remain odd and all other entries are even. This invertible scaling preserves the price. Balancing without this preliminary scaling can fail.

Otherwise write $R=\sigma e_c$ for a nonconstant word $c$ and $\sigma=\pm1$. Here $e_c$ is the product of one indicated basis vector per site. For the numerical-only regime we can use any larger $q>b$ since the modular term vanishes.

### The balanced projection

Take the actual tensor power $Z^{\otimes n}$, grouping copies locally at each site. Restrict the local word at every site to have prescribed counts of each symbol occurring in $c$, the same counts at every site. This is a coordinate projection. Each retained entry expands as products of diagonal terms from $Y$, $r$ occurrences of the exceptional basis word and $t$ occurrences of a wrap term.

Choose sites $i,j$ with $c_i=a\ne c_j$. Count the occurrences of letter $a$ at these two sites. The difference in the retained words must be zero. Diagonal terms contribute zero, every exceptional word contributes +1, and each wrap term can contribute at worst −1. Thus $t\ge r$. Each product is divisible by $2^{qt-br}$, hence integral. It is even when $t>r$, or when $q>b$ and $r>0$.

For $b=q$ the only possible extra odd contributions have $t=r>0$. Equality requires every wrap word to reverse the two letters at *every* pair of sites where $c$ differs. This follows by applying the count argument to each of the two letters. For three or more distinct letters it would force a single site to take two different values. For two letters the only possible wrap word is the complement $\bar c$ swapping those letters. It contributes only when $(H_0)_{\bar c}$ is odd. In particular $|Z_{\bar c}|\ge Q$, so the cap can disable this case.

If there is no surviving complement, fix equal counts of all $d$ letters with $d\mid n$. Reduction modulo two gives one diagonal shared label with $n!/((n/d)!)^d$ states. The central multinomial coefficient lies between $d^n/(n+1)^d$ and $d^n$. Apply exact congruence, divide by $n$ and take the limit to recover $W\log_2 d$.

### When the complement survives

Rename the two exceptional symbols 0 and 1. The split is defined by which sites have each symbol in $c$. Fix equal counts $j/2$ of 0 and 1 at each site, for any even $j\le n$. Other letters are unrestricted. After reduction modulo two, allowed words are constant within each group and either agree on a common outside symbol or independently choose 0 or 1 in each group. The common positions occupied by 0 or 1 are identical across groups. Every retained choice is attained once modulo two because the positions with $c$ and $\bar c$ must occur equally often. Thus a local permutation gives exactly three independent shared labels of sizes

$$
H_j={n\choose j}(d-2)^{n-j}\quad\text{on }S,\qquad
R_j={j\choose j/2}\quad\text{on each of }A,B.
$$

For $d=2$ use even $n$ and $j=n$ with $0^0=1$. Apply the exact congruence theorem to the projected integer tensor and monotonicity to the original power. With $m'=W(A)+W(B)$ this gives

$$
n\mathcal P(Z)\ \ge\ W\log_2 H_j +m'\log_2 R_j .
$$

Put $u=m'/W$. Since $R_j\ge2^j/(j+1)$ and the sum of the even terms of $(d-2+2^u)^n$ is at least half the full sum for even $n$, the maximum of $H_j R_j^u$ over permissible even $j$ is at least

$$
\frac{(d-2+2^u)^n}{2(n+1)^{1+u}}.
$$

The polynomial loss disappears after taking the log and dividing by $n$. This proves the lower bound for this particular split, and therefore for the minimum in (1). This argument uses only coordinate restrictions, exact arithmetic congruence and the stated spectral properties. It requires no correspondence between repeated inference and tensor powers.

## Smallest examples within the model

**Two sites, two symbols.** At unit distance take $s=Q=4$. The target is $I_2$. One admissible joint representative is

$$
Z=\begin{pmatrix}1&4\\1/4&1\end{pmatrix},\qquad
L=\begin{pmatrix}0&0\\-1/4&0\end{pmatrix},\qquad
G=\begin{pmatrix}0&-4\\0&0\end{pmatrix}.
$$

The determinant of $Z$ is zero and its rank is one. Every purely numerical representative is within Frobenius distance $1/4<1$ of the identity and hence invertible. Every pure modular representative has odd determinant. Thus the cheapest possible rank falls from two to one only with both errors. The same effect already occurs at $s=Q=2$ with a half-unit rounding ambiguity. One site or one symbol has no positive shared-label price. With only two sites and a common objective and error contract, changing placement multiplies every price by the same distance factor. It can create a tie at zero, but no strict reversal.

**Three sites, two symbols.** On a line $W$ is the span and $m$ equals the span minus the largest adjacent gap. Any split has this cost or more. Overlapping hulls already cover the span, while disjoint hulls can remove at most one gap. Separating at the largest gap attains the bound. With three sites and $d=2$, the joint optimum is the closest-pair distance.

| Coordinates | Exact | Numerical only | Modular only | Joint |
|---|---:|---:|---:|---:|
| P = (0, 2, 4) | **4** | **4** | **4** | 2 |
| Q = (0, 1, 5) | 5 | 5 | 5 | **1** |

For integer sites, a cheaper original triple needs a closest distance of at least two to lose strictly, hence a span of at least four. Its competitor must span at least five. This proves minimality in site count, nontrivial alphabet and integer span for one label with fixed constraints. It makes no claim about models with plan-dependent error allowances or arbitrary scalar penalties.

**Independent proof for three binary sites.** If the error is nonconstant, two sites share its bit. Contract the third against the all-ones covector. The surviving pair sees $I_2$, an optional diagonal perturbation of one grid step, and multiples of $Q$. Scale the affected row by $s$ if needed. Its determinant is odd, so the pair can realize a full binary wire by restriction. This costs at least their distance. Without a numerical perturbation, the same argument applies to the endpoints. With numerical error alone the endpoint matrix remains invertible by its norm bound. These facts and the explicit construction prove the displayed optima without arithmetic tensor geometry. For $b<q$ even an off-diagonal perturbation leaves an odd endpoint determinant because $Q/s$ is even. For $b>q$ the lift using a wrap of size $s$ still works if the cap permits it.

**Plane control.** At the four corners of a 6 by 8 rectangle, $W=14$ and the best split costs 12. For a 5 by 12 rectangle the corresponding values are 17 and 10. Checking the four singleton splits and three pairings confirms a reversal here too. The conventional completion finds it by the same determinant construction.

## Spectral price versus a wire network

For a line with span $W$ and largest gap $g$, consider separately a path with one index across each gap, charged length times the log of its dimension. For one grid step the best joint path cost at $b=q$ with a permissive cap is

$$
(W-g)\log_2 d+g\log_2(d-1).
$$

To see this, flatten across each gap and take rows and columns with constant letters on each side. They give an identity block modulo the wrap. An off-diagonal error can appear in such a block for only one bipartition. At that cut the unaffected principal minor has order $d-1$ and odd determinant. All other cuts retain rank at least $d$. A diagonal error preserves rank by row scaling. For $b<q$, a single off-diagonal perturbation contributes a multiple of $Q/s$ to the determinant since its cofactor is even and divisible by $Q$. A cap below $Q$ forbids the complementary off-diagonal wraps. The construction at a largest gap has ranks $d-1$ there and $d$ elsewhere. Sequential exact matrix factorizations realize these ranks as bond dimensions. The ranks lower-bound any such path since a cut with bond dimension $r$ factors through an $r$-dimensional space.

When $d=2$, (1) and this cost coincide on the line. For $d>2$ the function $x\mapsto\log_2(d-2+2^x)$ is strictly convex. The path formula interpolates its endpoints by a chord. This explains why the two objectives can select different layouts. In the [16-symbol examples](results/regimes.csv), P = (0,43,86) and Q = (0,1,87) have joint spectral optima 339.37229 and 339.96640, while their path costs are 339.99630 and 339.99259. The price favors P and the path favors Q. These are distinct mathematical objectives. Neither measures GPU latency.

[Exact candidate enumeration](results/placements.csv) · [Finite-power checks](results/power_checks.csv) · [Independent small-instance search](results/small_residues.csv) · [Larger error budgets and decoded readouts](RANK.md)
