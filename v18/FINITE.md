# Two finite proofs of the last price comparison

The [asymptotic proof](PROOF.md) gives an unrestricted coefficient $a=1.500950823505726$. Here are explicit upper bounds on the number of formal copies needed to decide group 354 without taking a limit in the filter or cover. Both use the same pinned ATG results and the $b=1$ certificate. The original ATG theorem itself is an asymptotic spectral statement.

| Construction | Copies $n$ | Additional bits | Coefficient at most | Padded margin |
|---|---:|---:|---:|---:|
| One integer polynomial, direct counting | 40,000 | 157 | 1.504875823505726 | +0.000245667448 |
| Field evaluation and empirical type probabilities | 16,384 | 66 | 1.504979143818226 | +0.000087689081 |

The bit counts bound the extra charge divided by $\Delta$, before division by $n$. These are sufficient powers. Neither construction requires enumerating the formal tensor, and the checks do not instantiate it. [Exact checks](finite.py) · [Power table](results/finite.csv) · [Root intervals](results/roots.csv)

## Ingredients shared by the two arguments

The g256 box has $B=96{,}784$ independent input bits and $L=97{,}976$ remote bits counting copies separately. These come directly from the histogram. There are eight remotes. In particular the full ambient remote word length is larger than the assignment length. The V16 overlap statistic counts bits read more than once, which in general differs from the number of extra copies.

Use the better of the two [certified bounds](PROOF.md#5-two-simultaneous-bounds) for the actual residual. Let $d_j$ denote that construction's exact charges for classes $j=0,1,2$. Then $m=\sum_{j=0}^2 p_j 2^{-d_j}\ge 2^{-a}$. The choice may depend on the representative. It need not be inferred from the histogram.

For any set of retained row strings of fraction $p>0$, form independent uniform permutations of the original labels in each copy, synchronized across their readers. A fixed output misses all $k$ preimages with probability $(1-p)^k\le e^{-kp}$. Use $k=\lceil(1+nB\ln 2)/p\rceil$. A union bound over $2^{nB}$ outputs gives a simultaneous cover. At $A$ choose the first eligible preimage of each output. The price is at most $\Delta\log_2((2+nB\ln 2)/p)$. This is the only cover used. Summing all eligible preimages instead could destroy the congruence.

## 1. Direct counting at 40,000 copies

**A short univariate code.** Index the remote bits by $j=0,\ldots,L-1$, with separate positions for copied symbols. For each site sum $t^j$ over its set bits to give $X_s$. Write $X=\sum_s X_s$, $F=\sum_{j\ \mathrm{set}}t^{2j}$ and $K=3(L-1)+1$. Use $(1,X,F)$ for the ternary construction and $(1,G,GF)$ for the subset construction, where

$$
G=\prod_s(1+t^K X_s).
$$

Over the integers we still use the determinant, so a repeated row cancels exactly. Modulo two $F=X^2$. Distinct words have distinct $X$. For the subset construction subtract the first column from the second. In the determinant, terms below degree $2K$ are precisely $t^K$ times the determinant with columns $(1,X,X^2)$ modulo two. Indeed $G-1=t^K X+O(t^{2K})$ and $GF=F+O(t^K)$. The latter determinant is nonzero and has degree at most $3(L-1)<K$. The same first block separates a single bad word. The degree of one multiplier is bounded by $3(L-1)$ in the ternary case and $2\cdot 8(4L-3)+2(L-1)$ in the subset case.

**Choosing a type.** Expand $m^n$ by class counts. Among at most $T=\binom{n+2}{2}$ types, one has actual row fraction $p$ and total charge $d$ with $p2^{-d}\ge 2^{-na}/T$. After the cover the type cost and its negative log fraction therefore total at most $na+\log_2 T$ before the cover's polynomial factor.

**Counting every sum.** For ternary markers the two counts of nonzero symbols on each of the two outgoing legs determine the counts on the common leg. Thus there are at most $(n+1)^4$ empirical triples. For the binary markers the count is at most $(n+1)^2$ for a fixed outer subset. Summing over its possible sizes costs another factor $n+1$. The entropy estimate already pays for the subsets of each size. Interpolate on one grid of size one plus the total degree. Including the cover, the remaining factor is bounded by

$$
T(nB+2)\max\left\{
(n+1)^4[1+3n(L-1)],
(n+1)^3[1+n(16(4L-3)+2(L-1))]
\right\}.
$$

The ceiling of its binary logarithm is 157 at $n=40{,}000$. Hence the loss is at most $a+157/40000$. This completes the first argument independently of the material below.

## 2. A shorter construction at 16,384 copies

### A. Retain a range of charges

Set $n=16384$. For both profiles, $\max d_j-\min d_j<2.56$, verified from the geometric distances and the priors. Use the probability law $\pi_j=p_j2^{-d_j}/m$ on the three classes. For $n$ independent draws let $D$ be the sum of the charges and $\mu$ its mean. Each variance is at most $2.56^2/4$ by bounding the squared deviation from the midpoint of the range. Thus $\Pr(|D-\mu|\le284)\ge2/3$ by Chebyshev's inequality.

Take 1,153 thresholds, spaced by $1/2$ from $\mu-284$ to $\mu+292$ inclusive. For each $D$ in this interval of concentration the first 16 thresholds $z\ge D$ contribute

$$
\sum_{z\ge D}2^{D-z}\ \ge\ \sum_{i=1}^{16}2^{-i/2}
=\frac{1-2^{-8}}{\sqrt2-1}.
$$

Write $p(z)$ for the **original** fraction of all row strings having no discarded class and charge at most $z$. Then $p(z)2^{-z}=m^n\mathbb E_\pi[1_{D\le z}2^{D-z}]$. Averaging over thresholds gives one with

$$
p(z)2^{-z}\ge 2^{-na}/U,\qquad
U=\frac{3}{2}\,1153\,\frac{0.415}{1-2^{-8}}.
$$

We used $\sqrt2-1<0.415$. The threshold can be imposed at $A$. For the ternary marker tensor keep words of total symbol charge at most $z$. Every required word is present because marker index never exceeds class, and the charges are increasing. Erasing a marker moved to $A$ cannot increase the charge. For the subset construction use the cap on the number of refinements given by $nd_0+(d_2-d_0)k\le z$. If the cap exceeds the subset size, use just the size of the subset.

### B. Bound the simultaneous sum over types

On the same output sites, restriction of a direct sum to a sum and [ordinary additivity](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L671-L691) give

$$
2^{H(\sum_i V_i)/\Delta}\le\sum_i 2^{H(V_i)/\Delta}.
$$

Use this first at the three vertices. For a type $v$ under prior $P$, its exact type-class size is $P_{\rm type}(v)$ times two to the power of its total cross-entropy. The hub wire charges for the three legs therefore give, in addition to the cross-entropy factor, a multiplier $p_A^a p_L^r p_R^r$ where the three $p$'s are the probabilities of the individual types and $a,r$ here denote the relative wire lengths from [Section 3](PROOF.md#3-price-of-the-binary-markers).

There are at most $T=\binom{n+2}2$ possible types per leg, also for the binary construction. Any two types determine the third because the counts of each nonzero symbol on the outgoing legs add to the common count. The sum of products $p_Ap_L$, $p_Ap_R$ or $p_Lp_R$ over the possible triples is therefore at most one. The sum of ones is at most $T^2$. Apply Hölder's inequality to these four terms with weights $a/2,a/2,r-a/2,1-a/2-r$. They are nonnegative and sum to one. This bounds the sum of the multipliers by $T^{2-a-2r}\le T^{13/16}$ for both hubs. The exact distance inequalities are checked in the script.

For the binary construction, let $\delta=C_1-C_0$. Sum over all outer subsets using the same ordinary sum inequality. For a cap $k$ the full factor is bounded by

$$
T^{13/16} 2^{\delta k}\sum_{S_1\subseteq[n]}2^{C_0|S_1|}
=T^{13/16} 2^{\delta k}(1+2^{C_0})^n\le T^{13/16}2^z.
$$

The ternary construction already has that bound. The powers of two here charge only the auxiliary constructions, before the evaluation grid and the cover.

### C. Twenty real evaluations suffice

Let $q=2^{20}$. Over the binary field the polynomial $X^{20}+X^3+1$ is irreducible. The checker divides by all 2,046 monic polynomials of degrees 1 through 10. A proper factorization would have a factor of such a degree. Use the field of $q$ elements as the residue ring of

$$
\mathcal R=\mathbb Z[X]/(P),\qquad P(X)=\prod_{i=1}^{20}(X-64i)+X^3+1.
$$

Indeed $P$ reduces to that polynomial modulo two. Each interval $(64i-1,64i+1)$ contains a real root because the product changes sign and its magnitude at the endpoints is at least $63^{19}>1281^3+1$. Hence the 20 roots are distinct. Every ring element has a unique integral polynomial representative of degree below 20. Its values at those real roots determine all coefficients by an invertible linear map. This works over either allowed ground field.

For ternary markers assign independent uniform field values to each local symbol at each site. Sum those values to form the first code and sum their squares to form the second. A pair of distinct remote words collides with probability $1/q$ by conditioning on one changed symbol. A union bound over at most three pairs gives failure probability at most $3/q$ per kept row.

For the product code assign independent uniform **nonzero** field values to the local symbols for $G$ and independent uniform field values for $F$. Any pair of products collides with probability $1/(q-1)$ by the same conditioning. Given distinct products on a triple, some site has a symbol occurring exactly once among the three words. In the determinant with columns $(1,G,GF)$ its additive variable has coefficient equal, up to sign, to its product times the difference of the other two products. This is nonzero. Thus conditional failure has probability $1/q$. A single-error row requires just a distinct product. Both methods have failure probability at most $4/(q-1)$ per row.

Choose integral representatives of the field values in $\mathcal R$ and evaluate the genuine cofactors over this ring. Repeated rows vanish exactly before division. The two-part division of the surviving entries is integral by the same argument as in the main proof. For each kept row string the probability that all its factors succeed is at least $V=1-4n/(q-1)>0$. By averaging there are fixed symbol functions that retain at least $V p(z)$ of all assignments. No independence between assignments is required. The common reader discards failures. The product at a surviving target is nonzero modulo two since the residue ring is a field. At $A$ choose one odd coefficient in its unique remainder of degree below 20, using the **same 20 real evaluations** for every output. Every wrong coefficient remains even. No count proportional to the number of input words is hidden in this evaluation factor.

### D. Final count

Use $\ln 2<0.694$ in the first-hit cover. All extra factors multiply to at most

$$
U\,T^{13/16}\,20\,(0.694 n B+2)/V \ \le\ 2^{66}.
$$

The checker raises both sides to the sixteenth power and clears denominators. The resulting coefficient $a+66/16384$ passes the integer comparison with the original padding. These are finite existence proofs. The resources needed to find or run the maps remain unknown.
