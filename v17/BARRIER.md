# Why adjusting the three-wire estimate cannot settle group 354

The [three-wire calculation](MARKERS.md) proves 1.509689625389694. Could a different choice of weights, hub location or retained type beat 1.505036494? **Within the following calculation the answer is no.** A valid 48-bit construction gives a lower bound of 1.509689625 on the charge. A different local correction on exactly those rows costs less than 0.51.

[Proof checker](barrier.py) · [Full partition](results/marker_barrier.csv) · [Changing the control](CONTEXTS.md)

## A realizable count distribution

The actual group 354 histogram has twelve 16-symbol labels of mask 129. Together they form a uniform $2^{48}$-letter control read at $A$ and both extremes. Put $N=2^{48}$ and $C=83774404571465$. In order, assign $C$ control values no error, $N-2C$ one unit error and $C$ two unit errors. Use an independent four-bit label of mask 65 and apply XOR offsets 1, or 1 and 2, only at $R_{-7}$ to obtain the distinct off-target words. There is no numerical diagonal error. The energy averages exactly one and every integral lift permits decoding. The class probabilities are $p=(c,1-2c,c)$ with $c=C/N$.

## Precisely which charge is bounded below?

Take the full-width cover at cost $D(q\Vert p)$ per copy for a retained row type $q$ (all logarithms are in bits). Use the triangular auxiliary tensor from [the marker proof](MARKERS.md) with both extreme vertices occupied. Use the following three-wire estimate after grouping types and price it at the largest estimated type cost. The two outgoing symbols divide the incoming nonzero markers between them. We allow even an optimal choice of hub for each type summand. The full two-term filter and the clean-only and three-or-more-term count options are available separately.

The original 48-bit label controls all classes, so restricting to a type of probability $p_n$ requires at least $1/p_n$ permutations of that control in any separate restoration by original-label permutations. The usual multinomial limit gives the cover cost for this class. We do not impose this separate cost on more general methods.

Set $x=q_1+q_2$ and $B=(1-x/2,q_1/2,q_2/2)$. Among the type summands is one with all allowed markers at their maximum, distributed equally between the two remotes. Even counts can be used, or round the split by one and take limits. At that summand the common-leg entropy is $\mathsf h(q)$ and both remote entropies are $\mathsf h(B)$. Every permutation of each of the three individual words occurs in its marginal support. Cross-entropy estimates using any other positive weights are at least these entropies, by nonnegativity of relative entropy.

The sum of wire lengths weighted by these entropies is convex in the hub and invariant under reflection across the horizontal axis. Averaging with the reflection and clipping to the horizontal interval from 0 to 1 can only decrease it. Write $\Delta=\sqrt{1+y^2}+y$, $y=7/16$, $s(o)=\sqrt{(1-o)^2+y^2}$. Even allowing the best estimates above, the charge is therefore at least
$$
 \inf_{0\le o\le1,\ q\text{ a probability triple}}
 D(q\Vert p)+\frac{o\mathsf h(q)+2s(o)\mathsf h(B)}{\Delta}.
$$
This is a lower bound for the stated accounting. The ordinary sum rule and three-wire construction themselves give upper bounds on spectral cost, so a lower bound on their estimate has no implication in the reverse direction.

## Checking the whole continuum

Write $G(x)=2h(x/2)-h(x)$ with binary entropy $h$. Then $2\mathsf h(B)=\mathsf h(q)+G(x)$. The function $G$ is convex because $G'(x)=\log_2((2-x)/(1-x))$ is increasing.

On each interval of hub coordinates use the tangent at its midpoint $m$,
$$
 s(o)\ge \frac{(1-m)(1-o)+y^2}{s(m)} .
$$
The implementation rounds the denominator up. The numerator is positive. Use an upper bound on $\Delta$ too. For fixed $q$ the resulting lower bound is affine in $o$, so it suffices to bound it at each endpoint for every $q$. Write $R$ for the lower tangent value divided by the upper $\Delta$, and $L=1-o/\Delta_{\rm up}-R>0$. The endpoint expression is
$$
 -\sum_i q_i\log_2 p_i - L\mathsf h(q)+R G(x).
$$

For any positive rational probability triple $t$ use $\mathsf h(q)\le-\sum q_i\log_2 t_i$. Let $z=(1+t_0)/2$. The tangent to $G$ at $1-t_0$ has values $g_0=\log_2(t_0/z^2)$ at zero and $g_1=g_2=\log_2(2/z)$ at one. A lower bound over the whole simplex follows by taking the least of
$$
 -\log_2 p_i+L\log_2 t_i+R g_i \qquad (i=0,1,2).
$$

All **29 adjoining intervals** pass the target 1.509689625. The file gives separate rational witnesses at both ends of every interval. A second calculation recomputes all 174 endpoint inequalities with the unrounded tangent and 75-digit arithmetic. The lower bound uses the outward rational log enclosures, independent of how the witnesses were proposed. The ordinary two-term count charge $1-\log_2(1-c)$ exceeds this threshold too. So do $-\log_2 c$ and $\log_2 3$.

## Why the price can still be high

Keep all clean and single-error rows. On a clean row divide by $Q$. On a single-error row use the unscaled integer $T$, whose only odd entry is the unit-error word. At $R_{-7}$ the control tells the reader exactly when to undo offset 1. This is a permutation of the full local basis and leaves every lift contribution even. The [first-hit cover and congruence argument](SECTORS.md#finite-proof-from-the-brief) now costs at most $-\log_2(1-c)<0.51$ widths for every lift. The much larger charge proved above concerns only the chosen estimates.
