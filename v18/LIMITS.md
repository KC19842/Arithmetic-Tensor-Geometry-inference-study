# Which method stops above three halves?

The [basic proof](PROOF.md) reaches the group 354 decision. Its ungraded entropy calculation stops just above $3/2$. This note pins down that limitation on a realizable input. The [directional proof](CROSSING.md) uses additional information about the error words and passes the same threshold. The limitation concerns a way of bounding a charge from above.

[Interval witnesses](results/method_intervals.csv) · [Rational checks](obstacles.py) · [Ablations](results/ablation.csv) · [Conditional examples](results/context_examples.csv)

## Holding the old weights fixed

Pair the ternary filter with each alternative indicated below. Every entry is an upper coefficient for arbitrary admissible representatives on the full-width eight-reader triangle. The two full-length alternatives charge the outer choice bit and a binary marker on all positions, with the same binary parameters as the subset proof. Each entry reports that pair alone, before falling back to older estimates.

| Ternary parameters | Two-term alternative | Full-length binary marker | Binary marker only on the chosen subset |
|---|---:|---:|---:|
| V17 | 1.509689625389694 | 1.524990547474185 | 1.502775369186654 |
| Jointly tuned for V18 | 1.511259983159634 | 1.533490212171071 | 1.500950823505726 |

The cutoff is approximately 1.505036494. Only the subset column passes it. The success of the first row in that column isolates the construction from the retuning. The next argument covers retuning of the two ungraded entropy estimates.

## A lower bound on those estimates

Use $N=2^{48}$ and $C=86{,}306{,}561{,}209{,}985$. Make the class a function of the full-width control with frequencies $p=(c,1-2c,c)$, $c=C/N$. Give a single a unit error at an XOR flip of the low bit on the lower copy of a mask-65 label. For a double use two separate off-target columns with offsets 1 and 2. The energy is exactly one per row on average. All lifts permit entrywise decoding. The endpoint can undo the single flip using the control. Keeping clean and single rows this way costs at most $-\log_2(1-c)<0.53$ as in the [V17 example](../v17/BARRIER.md#why-the-price-can-still-be-high).

Consider the following accounting only.

1. Choose an empirical class distribution $q=(q_0,q_1,q_2)$, and pay $D(q\Vert p)$ in the limit for a separate cover by permutations of the original labels. The control alone determines the classes. Each permutation covers at most the retained fraction of its words. Every label in the control has full width. The usual multinomial calculation gives this charge.
2. For the ternary construction use the three separate hub wires and price the largest empirical type estimate. For the subset construction pay the binary entropy of the outer subset fraction, then apply the three separate wires on that subset. Include every arrangement allowed by the count caps. In particular this calculation ignores possible cancellations and the locations of actual errors. Allow an optimal hub for each type and the better of the two methods.

**Claim.** This calculation costs at least $1.50095082350$ on the given $p$. The difference from the uniform upper coefficient is $5.726\cdot10^{-12}$. This comparison does not assert that the input has large actual loss. Its local inverse shows the opposite.

Write $y=7/16$, $s(o)=\sqrt{(1-o)^2+y^2}$, $a=o/\Delta$ and $b=s(o)/\Delta$. A balanced split of markers between the two endpoints occurs among the type summands. Rounding by one is harmless in the limit. By convexity of the three weighted distances and reflection, an optimal hub for that summand may be taken on the horizontal segment $0\le o\le1$. The marginal entropy on each leg is unavoidable **in the stated estimate**, since all permutations of each marginal occur. A cross-entropy majorant cannot lower it.

### Ternary estimate

For $x=q_1+q_2$, use the balanced term with outgoing law $B=(1-x/2,q_1/2,q_2/2)$. Write $\mathsf H$ for entropy and $h$ for binary entropy. The charge is at least the infimum over $o,q$ of

$$
 D(q\Vert p)+a\mathsf H(q)+2b\mathsf H(B).
$$

As in the [V17 continuum check](../v17/BARRIER.md#checking-the-whole-continuum), $2\mathsf H(B)=\mathsf H(q)+G(x)$ with convex $G(x)=2h(x/2)-h(x)$. On a hub interval replace $s(o)$ by its tangent at the midpoint and divide by an upper bound for $\Delta$. For fixed $q$ the resulting lower estimate is affine in $o$, so check the endpoints. At each endpoint write $b$ for this reduced remote length, $a$ for the corresponding lower central length and $L=1-a-b>0$. A positive probability triple $t$ gives a cross-entropy upper bound for $\mathsf H(q)$ and a tangent for $G$ at $1-t_0$. With $z=(1+t_0)/2$ the three coefficients to check are

$$
 -\log_2 p_i+L\log_2 t_i+b g_i,\qquad
 g_0=\log_2(t_0/z^2),\quad g_1=g_2=\log_2(2/z).
$$

Each coefficient passes the claim in 37 adjoining intervals.

### Subset estimate

Fix $\sigma=52608368477/10^{11}$ and let $u=q_1+q_2$. For the outer fraction choose $s=\min(u,\sigma)$. If $s=0$, clean alone costs $-\log_2 c$. Otherwise select an inner marker fraction $r=\min(q_2/s,1/2)$. Such terms are allowed since every chosen position can be nonclean and every marked position can be a double. Use the balanced split on this subset. The estimate includes at least

$$
 D(q\Vert p)+h(s)+s[a h(r)+2b h(r/2)].
$$

If $u<\sigma$, hold $q_2/u$ and the hub fixed. The expression is affine in $u$ because the binary entropy cancels that part of the divergence. It suffices to check $u=0$ and $u=\sigma$. For $u\ge\sigma$ the following two cases exhaust the possibilities.

- For $q_2\ge\sigma/2$ use $D\ge0$ and $r=1/2$. The estimate is at least $h(\sigma)+\sigma(1+y\sqrt{4h(1/4)^2-1})/\Delta>1.534$ by Cauchy's inequality on $(1-o,y)$. It would be incorrect to assume that binary divergence is increasing throughout this region.
- For $q_2\le\sigma/2$, grouping the first two classes gives $D(q\Vert p)\ge D_{\rm bin}(\sigma r\Vert c)$. It remains to lower bound
$$
 F(r)=h(\sigma)+D_{\rm bin}(\sigma r\Vert c)+
       \sigma[a h(r)+2b h(r/2)],\qquad 0\le r\le1/2 .
$$

We may restrict $o$ to $[0,2/3]$. The function $h(r)-1.22h(r/2)$ is concave and nonnegative at both endpoints. Since $1.22>2(1-2/3)/s(2/3)$ the hub derivative is nonnegative at $2/3$ and increases thereafter. As before replace the remote length by a tangent, using an upper denominator, then check the two hub endpoints. At either endpoint the reduced $F$ is convex in $r$, since

$$
 \frac{r(1-r)\ln 2}{\sigma}F''(r)
 = \frac{1-r}{1-\sigma r}-a-2b\,\frac{1-r}{2-r}.
$$

The right side decreases because $2b<4(1-\sigma)$ and $(2-r)/(1-\sigma r)\ge2$. At $r=1/2$ its value is at least $1/(2-\sigma)-(o+2s(o)/3)/\Delta>0.0026$. The numerator in the subtracted term increases in $o$, so the endpoint $2/3$ suffices. For each hub endpoint take the tangent in $r$ at the rational witness in the table and test its values at 0 and $1/2$. All 30 adjoining intervals pass.

The [checker](obstacles.py) uses floating point only to propose tangent locations. Rational enclosures verify all 342 endpoint inequalities, with a second 76-digit decimal calculation using the unrounded formulas. Clean alone, and the ordinary two-term charge $1-\log_2(1-c)$, both exceed this method threshold.

## A diagnostic that suggested the next proof

Use only the ungraded scores $v=e,g$ from the full-width profile. For the group 354 contexts, a separate application of the [conditional cover](CROSSING.md#3c-conditional-covering) gives the lower efficiency $\mathbb E_h(\sum_i p_i(h)v_i^{1/b})^b$ with $b=189/200$. Here $b$ denotes the label-width cap. Take the same convex combination of these two expressions as in the basic proof.

If these tests alone fail to reach $2^{-3/2}$, the following are necessary.

* $0.306030<p_0<0.307385$. Substitute the two endpoints into the separate linear lower bounds $v_1-(v_1-v_2)\epsilon+(v_0-2v_1+v_2)p_0$.
* The discarded fraction is below 0.0016 and $U<0.000933693491972$. These follow from the strict class-3 and unused-energy slacks in the mixed line.
* The optimal prediction of the four classes using $h$ alone has error below 0.0673. The mixed conditional efficiency exceeds its linear counterpart by at least $0.0034612(1-\max_i p_i(h))$. On each region with a fixed largest component the difference minus that lower bound is concave. In decreasing order any probability vector is a mixture of the uniform laws on its first $k$ entries, with weights $k(p_{(k)}-p_{(k+1)})$. Checking the [15 nonempty subsets](results/prediction_vertices.csv) suffices.

The [context table](results/context_examples.csv) implements the [V17 mixture](../v17/CONTEXTS.md#controlled-changes-of-dependence-on-the-actual-support) using eight selection bits. With probability $t$ use $h$, otherwise use $h$ XOR an independent uniform 48-bit private word. Class counts stay fixed. With the new frequencies the ungraded bound gives 1.482650 rounded up at $t=0$, 1.499917 at $t=249/256$ and 1.500062 at $t=250/256$. These diagnostics motivated splitting off errors that change $h$. The full grid theorem covers all of the mixtures.
