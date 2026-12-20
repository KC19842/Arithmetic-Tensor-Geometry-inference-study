# Bounds for a common reader

All bounds here are project derivations for review, conditional on the [ordinary price rules and the integral congruence theorem](AUDIT.md). Write $Y$ for a product of finite shared labels. Each is read at $A$ and at one or more other sites. Its $M$ rows at $A$ index all assignments, with distinct correct remote words $y(a)$. An arbitrary remote word is **consistent** if all copies of each label among remote readers agree. It is then $y(c)$ for some $c$, which can differ from $a$.

Use the full tensor box, $w=\sum_i W(P_i)\log_2 q_i$, $\Delta=W(S)$, $Q=2^{26}$ and $\epsilon=1/(Q^2-1)$. We assume

$$
 T=QZ=QY+E+Q^2J,\quad E,J\text{ integral},\quad
 \|E\|_F^2\le M(1+\epsilon).
$$

The exact decoder remains nearest integer followed by reduction modulo $Q$. Lower bounds only use the displayed assumptions. We never impose a support or magnitude condition on $J$, or treat $Z$ as diagonal. $\mathcal P$ is the supremum over ordinary whole-plane evaluations for real or complex tensors. Logs below are in bits. A singleton-width case is trivial for a nonzero input.

## 1. From a polynomial filter to price

Suppose $L$ local products on $T$ give a polynomial tensor $U(t)$ of bounded degree with integral coefficients **after summing**. On a set $C$ of rows, modulo two only the correct column survives, with an arbitrary nonzero polynomial in that cell. Kill all other rows at $A$. For $p=|C|/M>0$,

$$
 \mathcal P(Z)\ \ge\ w-\Delta\log_2(L/p). \tag{1}
$$

Indeed, use one common parameter in $n$ copies. In each retained row take the coefficient at the sum of the least surviving degrees in its factors. Products of their nonzero leading coefficients equal one modulo two. On all other columns the extracted coefficient is even. At $A$ this can be done with row-dependent linear combinations of **the same** $n\deg U+1$ evaluations at distinct nonzero rationals, by interpolation. The final tensor is integral. Evaluation and interpolation cost at most $(n\deg U+1)L^n$ local products. The degree can be enormous but is fixed before $n$ grows. Apply the first-hit translates in the [audit](AUDIT.md) to recover integral congruence to the entire product. Divide the price inequality by $n$ and let $n$ grow.

The same reasoning works with a fixed number of indeterminates and a monomial order compatible with multiplication. Rectangular interpolation costs a polynomial in $n$ for a fixed instance. A selector already built only on a set $D$ in the initial step costs $W(D)\log_2 L$ instead of $\Delta\log_2 L$. The subsequent covering selector still costs the full width. All local choices can depend on the particular representative. No complexity bound on finding them is intended.

## 2. A collision-free filter and its exact counting limitation

A usable row has $|E_y|<Q$. Let $d$ count its off-target nonzero residuals and put $d=\infty$ on unusable rows. Choose a mixed-radix code $e(x)=\sum_i e_i(x_i)$ injective on **all** remote words, with nonnegative integer digits. Write $h(x)=t^{e(x)}$. For $d<L$ multiply row $a$ by

$$
 \frac{\prod_{b\text{ bad in }a}(h(x)-h(b))}
 {2^{\nu_2(Q+E_y)}} .
$$

This polynomial in $h(x)$ has degree at most $L-1$. The coefficients, including division, are at $A$, and $h(x)^j$ is a product of local monomials. Zero unused coefficients and discard rows with $d\ge L$. Each bad cell is killed exactly. The divisor is at most $Q$, so all lift coefficients remain even. The target has a nonzero polynomial modulo two because every difference has distinct exponents. Thus (1) applies with $p_L=\Pr(d<L)$. The filter works even when the number of words exceeds the number of residues modulo $Q$.

Put $s=\max_{L=1,2,3}p_L/L$. Each row spends at least $\min(d,3)$ in squared energy, including a bad diagonal. Consequently

$$
 1+\epsilon\ \ge\ \sum_{L=1}^3(1-p_L)\ \ge\ 3-6s,\qquad
 \boxed{\mathcal P(Z)\ge w-\Delta\log_2(6/(2-\epsilon)).} \tag{2}
$$

[Exact enclosures](results/coefficients.csv) use the positive series $2\sum_{j\ge0}z^{2j+1}/(2j+1)$ for $\ln x$, $z=(x-1)/(x+1)$, with a geometric remainder. The coefficient rounded upward to 18 places is **1.584962500721156342**. The two-option collision-free value alone is $\log_2(3/(1-\epsilon))$. Most of the change from the published $317/200$ comes from retaining precision in the constant.

**Limitation.** One third each at $d=0,1,2$ spends exactly the budget of one per row. All three efficiencies equal $1/3$, and for $L\ge4$ they are at most $1/4$. More precisely the relaxation of the count constraint with the actual slack attains $(2-\epsilon)/6$ by putting that mass on each of $0,1,2$ and the remaining $\epsilon/2$ on 3. Integral counts in large powers of two can approximate the optimum from the feasible side. For the simpler unit-budget obstruction choose equal counts for 0 and 2, each the nearest integer to $M/3$. On one common label, take successive cyclic off-target shifts for the unit errors. A lift of any integral size preserves decoding at this precision. The [explicit examples](results/count_obstruction.csv) and [finite minimax calculation](results/count_minimax.csv) test the count. A rank drop, a small efficiency, and overlap of endpoint intervals would each be insufficient to refute the price inequality.

## 3. Recover consistent columns despite arbitrary lifts

Let $H$ be any set of $m$ rows in which all nonzero **numerical** residuals lie on consistent remote words. Write $s=m/M$ and $\delta=2^{-30}$. For $s>\delta$ we obtain

$$
 \boxed{\mathcal P(Z)\ge w-\Delta\log_2(2/(s-\delta)).} \tag{3}
$$

In particular a fraction of **71%** suffices for the proposed $3/2$ loss. If $s=1$, the coefficient is at most 1.000000001343614461. The proof also covers actual inconsistent entries arising from $Q^2J$.

**Finite precision rank.** Order the consistent columns first. On the rows in $H$, let $C=QY+E$ restricted to these columns, and let $r$ be the number of its integer Smith factors of valuation less than 52. All other factors, including zero, vanish modulo $Q^2$. The Smith decomposition is a calculation of a module rank. We use only its row operations on the tensor.

On the principal $m$-square submatrix indexed by $H$, write $C_H=Q(I+N)$ with $\|N\|_F^2\le L=M/(Q^2-1)$. The algebraic multiplicity $a$ of the eigenvalue zero of $I+N$ is at most $L$, since unitary triangularization of $N$ gives at least $a$ diagonal entries equal to $-1$. The nonzero coefficient of degree $a$ in the characteristic polynomial gives some nonzero principal minor of size $p=m-a$. Every such minor of $C$ is divisible by $Q^{2\max(0,p-r)}$, by the Smith decomposition and Cauchy–Binet. On the selected minor Hadamard and the arithmetic-geometric mean, or the singular values, give

$$
 Q^{2(p-r)}\le |\det|\le Q^p(1+\sqrt{L/p})^p .
$$

Thus $2r\ge m-L-\sqrt{LM}/(26\ln2)>m-\delta M$. Here $\ln2>2/3$ and $1/\sqrt{Q^2-1}<1/(Q-1)$. This adapts the determinant argument in [V13](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/blob/93a100bd2ea01b7ec0bcea56fa9c8bea5b7af36e/price_feasibility/THEOREM.md) to the number of factors visible below the lift threshold.

**What is local.** Apply the unimodular left Smith transformation to the selected **full** rows of $T$. In each of the $r$ rows divide by the two-part of its Smith factor. The consistent part of $C$ stays integral since the inverse right transformation is unimodular. The full lift stays even, including every inconsistent column. Modulo two we now have $r$ independent rows on the consistent words. No right Smith transformation is applied at the remote sites.

**From rank to the target.** Sort the remote words by the additive code $e$ of section 2. Row echelon reduction over $\mathbb F_2$ lifts to integer row operations at $A$. On the remote sites multiply by $t^{e(x)}$ locally. Each echelon row now has its pivot at a distinct correct word as its least odd coefficient. In $n$ copies take the coefficient at the sum of those pivot degrees. No larger odd degree can contribute. The result is a partial diagonal of density $(r/M)^n$ modulo two. Relabel pivot rows at $A$ using the corresponding assignments. The interpolation and covering argument yields $\mathcal P(Z)\ge w-\Delta\log_2(M/r)$, which gives (3). A large flattening rank without support control would not suffice.

[Small-module enumeration](results/small_saturation.csv) checks 1,250 matrices against the order-two part of the enumerated image. [Full-precision checks](results/saturation.csv) use 192 examples including dense inconsistent lifts and paired columns. These computations test the proof steps, with no assumption that a sample is typical.

## 4. Test agreement only among remote readers

Let $D$ be the set of remote sites reading a label also read by another remote. Put $\rho=W(D)/\Delta$ with zero charge if $D$ is empty. Form a binary vector $\sigma(x)$ by comparing a fixed reference copy of each such label with its other copies, using the XOR of injective binary encodings. This vector is zero exactly on consistent words and is the sum modulo two of local functions. A uniform binary vector $h$ makes $(-1)^{h\cdot\sigma(x)}$ a product of signs on $D$.

Apply the average of the identity and this sign product to $T$. This uses one selector bit on $D$. The averaged multiplier is an exact zero or one, with one on every correct cell. In a usable row with one inconsistent error, the probability of killing it is $1/2$. For two inconsistent errors it is at least $1/4$, since the nonzero syndromes are either equal or linearly independent over $\mathbb F_2$. Three can sum to zero, in which case killing all three can be impossible. The [finite test](results/parity_check.csv) includes this failure.

Write $p_j=\Pr(d=j)$ here for $j=0,1,2$ (individual classes, distinct from the cumulative probabilities in section 2). Let $c_j$ be the fraction of **all** rows with $d=j$ and at least one **consistent** off-target residual. The expected fraction now having no remaining off-target error is at least

$$
 p_0+\tfrac12(p_1-c_1)+\tfrac14(p_2-c_2)
 \ \ge\ \tfrac12+\tfrac14 p_0-\tfrac14\epsilon-\tfrac12 c_1-\tfrac14 c_2=:b .
$$

The second step uses $3p_0+2p_1+p_2\ge2-\epsilon$. Keep a realization at least as good as the mean, discard the remaining dirty rows at $A$ and divide usable diagonals as above. For positive $b$ this proves

$$
 \boxed{\mathcal P(Z)\ge w-\Delta(\rho+\log_2(1/b)).} \tag{4}
$$

For group 354's direct `g256` geometry, the detector width is at most $7/8$, while $\Delta=\sqrt{1+49/256}+7/16$. The same ratio upper bound applies throughout the common-reader panels. When $c_1+c_2/2\le0.09$, (4) suffices for $p_0\ge0.29$, and otherwise the two-product bound has efficiency at least $(1-p_0-\epsilon)/2>2^{-3/2}$. When every off-target residual is inconsistent one may split at $p_0=1/4$ instead. The worst resulting coefficient is less than 1.416. [Rational certificates](results/conditional.csv) test the constants against the downward width bounds.

These conditions refer to the unknown optimizing representative. The labels alone do not guarantee them. The replay uses (2), uses (3) when no label has two remote readers, and takes the strongest applicable [geometry-dependent bounds](RELAY.md). The proposed universal $3/2$ line is kept separate.
