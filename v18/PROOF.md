# A product code with one additive refinement

## Result

Let $S$ be a finite subset of the closed triangle with vertices $A=(0,0)$ and $L,R=(1,\pm 7/16)$, containing all three vertices. Let $Y$ be a product of independent finite labels, each read at $A$ and at least one other point of $S$. A row at $A$ specifies the entire assignment. There are $M$ such rows. Write $y$ for that row's correct remote word. All other words are present in the ambient box, including words on which two copies of a label disagree.

Use the planar width $W$ (half the hull perimeter, or length on a segment), $\Delta=W(S)=\sqrt{1+(7/16)^2}+7/16$, and $w=\sum_i W(P_i)\log_2 q_i$ for label supports $P_i$ and alphabet sizes $q_i$. Write $\mathcal P$ for the supremum of ordinary evaluations on the whole plane over either the real or the complex field. Assume the pinned ATG results listed below. Set

$$
Q=2^{26},\qquad \epsilon=(Q^2-1)^{-1},\qquad
T=QZ=QY+E+Q^2J,\qquad E,J\text{ integral},\qquad
\|E\|_F^2\le M(1+\epsilon).
$$

**Claim.** For every such representative,

$$
\boxed{\mathcal P(Z)\ge w-1.500950823505726\,\Delta.}
$$

In particular the claim permits dense unbounded $J$ of either sign. It does not assume a distribution of the numerical errors, an XOR pattern, a correct predictor at any remote, or entrywise decoding. The price of an optimizer satisfying the additional decoding constraint obeys the same bound. A coefficient of $1.5$ is stronger.

### Mathematical inputs

This is a project derivation conditional on the [pinned ATG source](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex). The source revision is `d8a83e95f2784780115951f4e26343f0de305676`.

- [Restrictions, wires and sums](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L608-L691). At the same ordinary evaluation $H$, products add, nonzero scalar factors are free and local linear maps cannot increase the value. Summing $l$ tensors in common output spaces on $S$ costs at most $\Delta\log_2 l$ beyond the largest value. Auxiliary sites can be removed before summing.
- [Joint convexity](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L694-L706) and the [flat diagonal law](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L819-L832). The cost of sharing an index of dimension $k$ on $P$ is $W(P)\log_2 k$.
- [Existence of a modular flat](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1279-L1288) and [modular approximation of shared labels](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2012-L2064). For an integral tensor $U$ congruent to $Y^{\otimes n}$ modulo two, $\mathcal P(U)\ge nw$. Take base 2, denominator exponent 0, modular exponent 1, zero numerical correction and modular correction $Y^{\otimes n}-U$. This step needs the supremum. We bound the cost from above separately at each ordinary evaluation first.

The Euclidean steps charge auxiliary communication in an abstract tensor construction. The arithmetic step transfers the value of a shared-label tensor through an integral congruence. The tensor powers are formal powers of a fixed tensor. They make no identification with repetitions of a neural network.

## 1. What one row costs

A row is usable when $|E_y|<Q$. Let $p_j$ be the fraction of **all** rows that are usable with exactly $j$ off-target nonzero entries of $E$, for $j=0,1,2$. Call the remainder $p_3$, including every unusable row. Integrality gives

$$
p_0+p_1+p_2+p_3=1,\qquad p_1+2p_2+3p_3\le 1+\epsilon.
$$

Use only the first three classes. Give each remote site $s$ an integer digit function $a_s$ such that $a(x)=\sum_s a_s(x_s)$ is an injective mixed-radix code on the full remote box. Separately, give each local symbol a nonnegative integer exponent $b_s(x_s)$, all distinct across symbols and sites. In two independent indeterminates $u,v$ set

$$
G(x)=u^{a(x)}=\prod_s u^{a_s(x_s)},\qquad
F(x)=\sum_s v^{b_s(x_s)},\qquad
M(x)=(1,G(x),G(x)F(x)).
$$

The three row multipliers are as follows. The bad columns are denoted by $b,c$.

| Class | Multiplier at $x$ |
|---|---|
| 0 | $1$ |
| 1 | $G(x)-G(b)$ |
| 2 | $\det[M(b),M(c),M(x)]$ with these three rows |

An error column gives an exact zero over the integers. On the target, the double-row determinant has the three distinct powers of $u$ with exponents $a(b)+a(c),a(b)+a(y),a(c)+a(y)$. Their coefficients are signed pairwise differences of the corresponding $F$ values. Each difference is nonzero even modulo two because the local exponent ranges are disjoint and the two words differ. The determinant therefore has an odd coefficient. Class 1 follows directly from injectivity of $a$.

The common reader knows the row, so it can supply all three coefficients of the linear combination of $M(x)$ and divide by $2^{\nu_2(Q+E_y)}$. This divisor is at most $Q$ and divides the diagonal entry. Every lift contribution is a multiple of $Q^2$ before division. Thus each resulting polynomial has integer coefficients, every wrong column has only even coefficients and the target is nonzero modulo two. The separate summands can be rational. A zero only modulo two at a bad column would be inadequate, since $2/Q$ need not be integral.

## 2. Refine only a selected subset

Fix a rational retained class type $q=(q_0,q_1,q_2)$ supported on positive $p_j$ and take $n$ copies clearing the denominators. Keep just that row type at $A$. Expand the product of the multipliers. For each subset $S_1$ of positions where the second or third feature is used, every remote applies its part of $G$ exactly on $S_1$. Outside $S_1$ only the first feature is used.

Let $m=|S_1|$. On these $m$ positions choose between $G$ and $GF$. Only a double row can use the third feature. Hence the additional $F$ markers have count at most $k=\min(m,nq_2)$. Use an auxiliary tensor on $A$ and the remotes. Its common leg is a binary string of length $m$ with at most $k$ ones. For a zero, every remote has zero. For a one, exactly one remote has a one, and the tensor sums over all such choices with coefficient one. This tensor depends only on $S_1$ and the cap. It is independent of the data row.

At $A$, the subset and the common-leg string determine the feature at each position. Use its row coefficient, including zero when disallowed, and the denominators. Each remote applies $v^{b_s(x_s)}$ at its marked positions. This realizes the sum for the fixed subset. The case $m=0$ needs no marker. Summing over the subsets restores the entire product. In particular no remote has been given the true row type at each position for free.

## 3. Price of the binary markers

Write $y_*=7/16$ for the triangle height. Move only the auxiliary tensor by joint convexity. Each leg at an interior point is a convex combination of placements at the three vertices, implemented by at most two segments. Iteration bounds its value by the maximum over vertex placements. The data tensor stays fixed.

At a vertex placement it suffices to construct the same capped binary tensor with just the two outgoing vertices. Each outgoing one is expanded into the sum over its co-located original legs. At $A$ a position with no outgoing marker can either stay zero or mark one original leg now co-located with $A$. Restore the original cap on the full common word. Removing those co-located marks only decreases the count, so the intermediate cap excluded nothing needed. Every desired term has a unique compressed term and a unique expansion choice.

Group the two-vertex construction by empirical symbol distributions on the three legs. There are polynomially many such triples. At a hub $O=(o,0)$ prepare the coefficient array of a triple and send the three basis indices on wires to $A,L,R$. In units of $\Delta$, the wire lengths are

$$
a=o/\Delta,\qquad r=\sqrt{(1-o)^2+y_*^2}/\Delta .
$$

The log of each type-class size is bounded by its length times its entropy, which is at most its cross-entropy against any positive probability vector. Use the prior $P=(1-t,t)$ at $A$ and $B=(1-t/2,t/2)$ at each outgoing vertex, for $0<t<1/2$. Define

$$
C_j=a\log_2(1/P_j)+r\log_2(1/(B_0 B_j)),\qquad j=0,1.
$$

The common symbol $j$ sends $0,j$ in either order. The total charge for the triple is at most $m C_0+nq_2(C_1-C_0)$ because $C_1>C_0$. This remains a valid upper bound when the effective cap is $m$. The sum over type triples costs $O(\log n)$ more.

For fixed $m$, there are $\binom nm$ subsets, so the total additional charge per copy for the filter is at most

$$
\max_{0\le s\le1}\{\mathsf h(s)+s C_0\}+q_2(C_1-C_0)+o(1)
=\log_2(1+2^{C_0})+q_2(C_1-C_0)+o(1).
$$

Here $s=m/n$ and $\mathsf h$ is binary entropy. The maximum follows by using the Bernoulli prior $2^{C_0}/(1+2^{C_0})$. Summing over $m$ costs only $O(\log n)$ before normalization. This calculation charges the binary markers on $m$ positions, which is the reason the additional term is affordable. Charging them on all $n$ positions gives a different estimate.

## 4. Interpolation and restoration

Each filtered entry is a polynomial of degree at most $O(n)$ in each variable for a fixed input box. On a kept row select the lexicographically least exponent pair with odd coefficient at the correct word. Products of the least terms modulo two remain least with coefficient one. The common reader implements its own coefficient extraction by rational interpolation on one shared rectangular grid of $O(n^2)$ points. The sum rule costs $O(\Delta\log n)$ at every fixed evaluation. Extraction gives an integral tensor congruent to the restricted target modulo two.

If all labels have relative width at most $b\le1$, the cost of filling in missing rows is at most $bD(q\Vert p)$ per copy in width units. Indeed, the retained fraction is $n!\prod_{j=0}^2 p_j^{nq_j}/(nq_j)!$, whose negative log is $nD(q\Vert p)+O(\log n)$. Use the [V16 label cover](../v16/RELAY.md#1-a-covering-charge-by-label) with the uniform law on the retained assignments. The sum of the conditional entropy deficits is the negative log of the fraction. The cover uses a further tensor power at fixed $n$ and selects one preimage per output at $A$. The remote readers use only the permutations of their own labels. All maps after interpolation are integral. For $b=1$ the [full-width first-hit proof](../v16/AUDIT.md#common-reader-proof) alone suffices.

The resulting complete congruence gives the lower bound by the modular theorem. Divide by the powers in order and take limits. In particular there is no assumption of a finite upper bound on the lift or any small degree independent of the original alphabet sizes.

## 5. Two simultaneous bounds

For nonnegative per-class charges $D_j$ with charge $\sum q_jD_j$ before restoration, choose $q_j$ proportional to $p_j2^{-D_j/b}$ on the positive support. Then

$$
\sum_j q_jD_j+bD(q\Vert p)=-b\log_2\sum_{j=0}^2 p_j 2^{-D_j/b}.
$$

Take rational approximations on that support for the construction. Zero classes need no division. The energy inequality ensures that some retained class exists. Thus any certified componentwise lower bounds on $2^{-D_j/b}$ give a valid upper bound on loss.

For the new filter use $D_0=D_1=\log_2(1+2^{C_0})$ and $D_2=D_0+C_1-C_0$. Call the resulting efficiency lower bounds $g_j$. Independently apply the [V17 two-additive-polynomial proof](../v17/MARKERS.md#4-three-wires-and-a-weighted-count) with a new hub and priors $P=(1-x-z,x,z)$ and $B=(1-(x+z)/2,x/2,z/2)$. Its three charges are $a\log_2(1/P_j)+r\log_2(1/(B_0 B_j))$ using that hub. Call the corresponding efficiency lower bounds $e_j$. Set $g_3=e_3=0$.

For every fixed numerical residual the better efficiency is at least the average with any weight $\lambda\in[0,1]$. Put $m_j=\lambda e_j+(1-\lambda)g_j$. If $m_j\ge M_*+\eta(1+\epsilon-j)$ for all four classes and $\eta\ge0$, then

$$
\max\left\{\sum p_je_j,\sum p_jg_j\right\}\ge\sum p_jm_j\ge M_*.
$$

This is a numerical inequality between two complete proof bounds. It requires no joint realization or random mixture of the two algorithms. It applies off the saturated energy edge as well. In particular the discarded class must pass the fourth inequality.

For the eight-reader full-width case the parameters and certified efficiencies are

| Construction | Hub | Prior parameters | Clean | Single | Double |
|---|---:|---|---:|---:|---:|
| Two additive polynomials | 0.5212408 | $x=0.2841811,\ z=0.1057819$ | 0.7029443434097164 | 0.2596139458563753 | 0.1218922632742312 |
| Product with refinement | 0.4130359 | $t=0.1329786$ | 0.4739163152291976 | 0.4739163152291976 | 0.0806122988555254 |

The exact fractions in [the profiles](results/profiles.csv) give $\lambda\approx0.5627369466$, $M_*\approx0.35332045424$ and $-b\log_2 M_*<1.500950823505726$. The proof also works for the smaller geometries with the separate parameters in the same table. The conditional figures on particular test families do not enter this argument.

[Primary bounds](bounds.py) use integer squaring and outward rounding. [Independent verifier](verify_numbers.py) bounds logarithms by a positive series with a geometric tail. It checks a rational Bernoulli prior for the outer choice, the four energy inequalities, a matching probability point for these two fixed efficiency vectors and the final rounded bound. A matching point establishes tightness of the two-vector relaxation only. Neither that point nor the gap to $1.5$ implies an upper bound on the actual price.
