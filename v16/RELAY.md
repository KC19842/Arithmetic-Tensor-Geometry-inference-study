# Going beyond the one-third obstruction

This is an additional derivation for review. It uses [the same hypotheses as the polynomial filter](PROOFS.md). It improves the bound on the direct eight-consumer geometry even when the residual classes, the bad words and the integral lift are unknown. The key step is to let one remote reader decide **where** to evaluate an interpolated polynomial. The common reader supplies its coefficients. The remote test may fire on wrong words.

## 1. A covering charge by label

Suppose we have integral congruence to $Y$ restricted to a nonempty set $C$ of assignments. Order the labels, and let $X$ have any law supported on $C$. The following charge suffices to restore the full target in the price lower bound,

$$
 \sum_i W(P_i)\big(\log_2 q_i-H(X_i\mid X_{<i})\big). \tag{5}
$$

Take a rational law and restrict $n$ copies to its exact joint type at $A$, with $n$ clearing denominators. For each already fixed prefix of the proper type, the set of possible next words in the conditional type class has size $2^{nH(X_i\mid X_{<i})-O(\log n)}$ by multinomial counts. Draw a list of independent uniform permutations of the full $q_i^n$-word alphabet. A list of size $2^{n(\log_2 q_i-H(X_i\mid X_{<i}))+O(\log n)}$ can cover every requested next word from every valid prefix at once. Indeed use the ratio of the full to conditional size multiplied by $1+n\ln(Mq_i)$, rounded up. The probability of missing a given pair is bounded by the exponential of minus this multiplier. A union bound over at most $(Mq_i)^n$ pairs suffices.

Proceed in order, choosing one preimage and permutation for each desired output. At $A$ this defines one selection of the whole tuple of selectors per output row. One input may feed several outputs, which is a linear map. Each remote uses only the selectors for labels it reads to apply the chosen permutations. A diagonal on $P_i$ pays for list $i$. This is an integer restriction of the supplied tensor times the selectors. The full output is congruent to $Y^{\otimes n}$, with no multiplicities on a correct cell. Apply the congruence theorem, divide by $n$ and take limits. Finite-alphabet continuity removes the rationality assumption.

In particular if each label has width at most $b\Delta$, uniform $X$ on $C$ costs at most $b\Delta\log_2(M/|C|)$. Write $p_0,p_1$ for the fractions with usable diagonal and respectively zero or one off-target error. Since $2p_0+p_1\ge1-\epsilon$, split at any $0<x<1-\epsilon$. Take the clean rows when $p_0\ge x$ and the two-product filter otherwise. The resulting coefficient is at most

$$
 \max\{b\log_2(1/x),\quad 1+b\log_2(1/(1-\epsilon-x))\}. \tag{6}
$$

The implementation chooses a rational split close to $(1-\epsilon)/(1+2^{1/b})$ and certifies the two terms separately. The full-site selector in the second term is still paid.

**A conditional version.** Pick a remote reader $B$. Write $z$ for its complete correct local word. Order its labels first. Suppose every label unseen there costs at most $b\Delta$ per bit, $0<b<1$. Let $u(z)$ be the conditional fraction of clean rows under the uniform assignment law. Put $e=\mathbb E u^b$. For $e>0$ the clean option costs at most $-\Delta\log_2 e$. Use (5) with the law of $z$ tilted by $u^b/e$, then uniform on clean completions given $z$. The first group of deficits costs at most $\Delta$ times the relative entropy of the tilted marginal from uniform. The second costs at most $b\Delta$ times the tilted mean of $\log_2(1/u)$. Adding cancels the terms in $\log u$.

## 2. Filter using an intermediate reader

Let $a=\|A-B\|/\Delta$ and $s=W(S\setminus\{A\})/\Delta$, or use upper bounds. Fix a Boolean function of the local word at $B$ for each copy. For a usable row let $y$ be the correct remote word and, if there is one off-target error, let $v$ be its word. Keep three classes.

| Class | Condition at the common reader | Bit at $B$ on $y$ | Bit at $B$ on $v$ |
|---|---|---:|---:|
| C | No off-target residual | 0 | — |
| F | One off-target residual | 1 | 0 |
| T | One off-target residual | 1 | 1 |

All other rows are discarded. Denote the class probabilities by $p_C,p_F,p_T$ as fractions of the original full alphabet. They may also be averages for a randomized local function as justified below. Fix type frequencies $(1-f-t,f,t)$. Put $m=nt$, $l=nf$, and assume they are integers. For a selected row sequence at $A$, let $I$ be its F positions and $K$ its T positions.

**A local construction.**

1. Supply the set $I$ by a label of size $\binom n l$ between $A$ and $B$. Require a one at $B$ on every position of $I$. Elsewhere let $K'$ be the actual set of ones at $B$, and require $|K'|=m$. This does not assume $K'=K$ on incorrect words.
2. Use a monomial $h(x)=v_0^{e(x)}$ on the remote word as in [the polynomial filter](PROOFS.md), with $v_0$ an indeterminate. At $A$ choose interpolation nodes $z_i=u_0^i$ for a second indeterminate $u_0$ and positions $1,\ldots,n$. On $K$ interpolate the values $h(v_i)$ at $z_i$ by a polynomial of degree below $m$ in a formal variable $z$. Multiply by a common denominator $D$ to obtain $P(z)$ with integral polynomial coefficients and $P(z_i)=D h(v_i)$ on $K$. A Vandermonde determinant suffices for $D$ and is nonzero modulo two as a polynomial. For $m=0$ take the empty operation.
3. Apply the multiplier
$$
           \prod_{i\in K'}\big(D h(x_i)-P(z_i)\big) . \tag{7}
$$
Divide at $A$ by the product of the $n$ usable diagonal two-parts. For the target $K'=K$ and the multiplier is nonzero modulo two as a polynomial. An F-position error fails the local bit test. A T-position error puts its own index in $K'$ and kills a factor in (7). These statements apply even if other positions contain arbitrary lifts. Every remaining off-target position was already divisible by $Q^2$. After all divisions, every coefficient is integral and the wrong words are still even. This proves the required congruence without knowing any wrong remote word at $B$ beyond its own coordinates.

**How to pay for (7).** Group its expansion by the number $j$ of monomials $h$ used. A selector shared by the remote sites gives a subset $J$ of $[n]$ of size $j$. Each remote contributes its factor of the product over $J$. At $B$ require $J\subseteq K'$. The remaining product of $m-j$ evaluations of $P$ is homogeneous of degree $m-j$ in the $m$ coefficients of $P$. It has at most

$$
                         \binom{2m-j-1}{m-j}
$$

coefficient monomials for $m>0$. A second $A$–$B$ label supplies the monomial index. At $A$ use the monomial in the actual coefficients, the factor $D^j$, the sign and the division. At $B$ use its expansion coefficient computed just from $K'\setminus J$ and the fixed nodes. Each individual evaluation has a local implementation. The sum over $j$ costs only a polynomial factor in the number of local products. For $m=j=0$ the monomial selector has size one.

The Vandermonde has $O(n^2)$ factors of degree at most $n$, so its degree is $O(n^3)$ per factor of (7). The cleared interpolant satisfies the same bound in the node indeterminate by Cramer's rule. A safe total degree bound is $O(n^4+n\max e)$ for a fixed instance. Extract a least odd monomial separately for each output row by interpolation on one common polynomial-size grid. The selector charges are additive at a fixed ordinary evaluation, and the extra interpolation and summation cost per copy tends to zero.

Write $h$ also for binary entropy when the argument is a probability, and $\mathcal L(x,y)=(x+y)h(x/(x+y))$ with $\mathcal L(0,0)=0$. The per-copy loss coefficient is bounded by

$$
\begin{aligned}
 &\sum_{i=C,F,T} r_i\log_2(r_i/p_i)+a h(f)\\
 &\quad+\max_{0\le x\le t}
       \{a\,\mathcal L(t,t-x)+s h(x)\},\qquad r=(1-f-t,f,t). \tag{8}
\end{aligned}
$$

Zero type frequencies have zero terms. Indeed the probability of the selected type is the multinomial coefficient times $\prod p_i^{nr_i}$. The first term is the full-width charge for the first-hit cover of this type. The remaining terms are the two $A$–$B$ labels and the remote subset label. If choosing the local bit function at random, draw a whole function independently per position. The *mean* retained fraction for the chosen type over the function lists is exactly the multinomial expression with the averaged probabilities. Some fixed list attains at least this fraction. The argument requires no independence across different rows of one copy.

## 3. A bound that requires no predictive assumption

Let $T_*$ be a rational switch just above $1/3$. If $e\ge T_*$ or $p_0+p_1\ge2T_*$, the conditional cover or the two-term filter proves a coefficient at most $-\log_2 T_*$. Otherwise $p_0\ge U:=1-2T_*-\epsilon$ and $p_1\ge1-2p_0-\epsilon$. We have $\mathbb E(u^b-u)=e-p_0<T_*-p_0$.

Here is a randomized prediction rule with explicit penalties for each kind of mistake. Put $\alpha=1/3,\ \beta=5/4$. At each word $z$ let the random bit be zero with probability

$$
             c(u)=\frac{\beta u}{\alpha(1-u)+\beta u}.
$$

The conditional lost masses among clean and single-error rows are $u(1-c)$ and at most $(1-u)c$. Respectively these equal or are bounded by $\alpha R$ and $\beta R$ with

$$
 R=\frac{u(1-u)}{\alpha(1-u)+\beta u}\le -u\ln u\le\frac{u^b-u}{1-b}.
$$

The last step uses $e^x\ge1+x$. To check the first, set $x=(1-u)/(1+u)$ in the positive series for $-\ln u$. It suffices that $(\beta+(2\alpha-\beta)x)(1+x^2/3+x^4/5)\ge1$ on $[0,1]$. On each of 128 equal intervals evaluate the first factor on the right and the second on the left to get a rational lower bound, at least $519694254131/515396075520>1$. The endpoints in $u$ follow directly.

Taking expectations, and using $\beta/(1-b)>2$ for these geometries, both lower estimates below take their worst value at $p_0=U$. Write $v=(T_*-U)/(1-b)$. Then

$$
 p_C\ \ge\ c_*:=U-\alpha v,\qquad
 p_F+p_T\ \ge\ d_*:=1-2U-\epsilon-\beta v .
$$

The [finite schedule certificates](results/relay_grid.csv) bound (8) for $p_C=1/3$, $p_F=\lambda/3$, $p_T=(1-\lambda)/3$ on 40 intervals covering $\lambda\in[0,1]$. Call each bound $C_i$ and write $r_i=f_i+t_i$. Apply its schedule at the actual share $\lambda=p_F/(p_F+p_T)$. Substituting the smaller masses if necessary gives the unconditional loss coefficient

$$
 \boxed{\max\left\{-\log_2 T_*,\
 \max_i\left[C_i-(1-r_i)\log_2(3c_*)-r_i\log_2(3d_*)\right]\right\}.} \tag{9}
$$

The [checker](relay.py) proposes rational schedules and then verifies each with outward log bounds. For a fixed type (8) is convex in $\lambda$, so the endpoints of each of 40 adjoining closed intervals suffice. The expression maximized over $x$ is concave. Its tangent at the recorded rational interior point bounds it above on the entire interval, and the tangent is largest at one of the two endpoints. The $t=0$ case is separate. No sampled maximum or floating-point search value is used as a certificate.

## 4. Direct geometry

Take $B$ to be the top endpoint among $n_w$ equally spaced consumers. The other labels are contained in the triangle from the source to the bottom and penultimate consumers. The parameters below round up. The verifier checks them against downward bounds for the full width.

| Consumers | $a$ | $s$ | $b$ | $C_*$ upper | Coefficient (9) upper |
|---:|---:|---:|---:|---:|---:|
| 2 | .805 | .391 | .805 | 1.480697 | 1.574588 |
| 4 | .741 | .520 | .893 | 1.478048 | 1.578522 |
| 8 | .714 | .573 | .945 | 1.481121 | 1.581518 |

[Exact rational bounds](results/relay_bounds.csv) specify the switch points. In particular, the eight-consumer coefficient is strictly below $\log_2 3$ without any assumption on the error profile. It is still above $3/2$. If the reader's bit already separates the clean and one-error classes with each selected mass at least $1/3$, (8) alone suffices for the target. This is a conditional result.

The proof applies to other geometries with the same parameter bounds. The replay uses the minimum of all valid upper bounds on loss, including (6), and retains stronger previous price floors. The labels supplied in this proof are mathematical selectors. There is no estimate here of hardware transfer cost.
