# What an unresolved numerical pattern would have to do

**Conditional result.** On group 354 alone, the unrestricted coefficient 1.509689625389694 can be improved to below 1.505 if either of two explicitly defined variances is small. A stronger variance condition gives a coefficient below 1.5. These conditions concern the optimizing numerical residual. The histogram cannot verify them.

[Variance bounds](results/context_rules.csv) · [Identical counts with changing dependence](results/context_examples.csv) · [Checker](contexts.py) · [Unrestricted argument](MARKERS.md)

## Which labels control the error classes?

Let $F$ be the collection of all labels read at both extremes. In group 354 these are twelve four-bit labels of mask 129. Write $h$ for a uniform value of this 48-bit word. All other labels have relative width at most $b=189/200$. The checker verifies this from the histogram. At fixed $h$ let $p_j(h)$ be the conditional fraction of usable rows with $j$ numerical off-target errors for $j=0,1,2$. As before, unusable means $|E_y|\ge Q$. All other labels are independent uniform for this calculation. Set
$$
 g(h)=p_0(h)+p_1(h),\qquad m(h)=\sum_{j=0}^2 e_j p_j(h).
$$
Here $e_j$ are the certified rational efficiencies of the eight-reader, $b=189/200$ row of [the profiles](results/marker_profiles.csv), exactly
$$
 (e_0,e_1,e_2)=(0.7084529414282532,0.2503722066574172,0.0760290156796995).
$$
Variances use the uniform law on $h$ and are population variances.

| A sufficient condition | Loss at most | Consequence for this representative |
|---|---:|---|
| $\operatorname{Var} g\le0.064$ | 1.504998725662959 | Below the padded cutoff |
| $\operatorname{Var} m\le0.016$ | 1.504998725662959 | Below the padded cutoff |
| $\operatorname{Var} m\le0.0039$ | 1.499993432737800 | Also below three halves |

A representative violating the 1.505 bound must therefore have **both** variances above the first two thresholds and global clean fraction strictly between 0.295339 and 0.30450. Other omitted information may still prove the bound. In particular, the converse of any row of this table is unjustified.

## Two conditional entropy bounds

Under the [same ATG inputs](PROOF.md#what-comes-from-atg) the loss coefficient is at most
$$
 \min\left\{ 1-\log_2 \mathbb E[g(h)^b],\quad
                  -\log_2 \mathbb E[m(h)^b]\right\},
$$
where a zero expectation gives an unavailable option. For the first expression use the two-term polynomial filter and retain the clean and single-error rows. For the second use the [marker tensor](MARKERS.md), whose cost is bounded by the average of $C_j$ over the chosen row law.

Here is a derivation that allows different classes and missing classes in every context. Apply the [V16 label-wise cover](../v16/RELAY.md#1-a-covering-charge-by-label) with all labels of $F$ ordered first. Select a rational joint type of assignments with marginal law $r$ on $F$ and conditional class law $q(h)$. Within a class and context choose uniformly. The frequencies at the common reader determine the single overall marker type. The geometric charge of the markers is bounded by $\sum_h r_h\sum_j q_j(h)C_j$ per copy in units of $\Delta$. No remote needs the conditional law.

The full-width labels cost at most $D(r\Vert U_F)$ in deficits, where $U_F$ is their uniform law. The remaining labels cost at most $b\sum_h r_h D(q(h)\Vert p(h))$. To see this directly, apply the cover to the uniform distribution on the selected joint type in $n$ copies, grouping each original label's $n$ letters as a single alphabet. Its projection to the full-width word is uniform on the marginal type, by symmetry. The joint and marginal log sizes divided by $n$ converge to their entropies. The chain rule for deficits gives the displayed charges. Take the covering limit for each fixed $n$ before letting $n$ grow.

For the marker argument take $q_j(h)=p_j(h)e_j/m(h)$ on positive contexts. Since $C_j\le-b\log_2 e_j$, the conditional charge including markers is at most $-b\log_2 m(h)$. Choose $r_h$ proportional to $U_F(h)m(h)^b$. This cancels the marginal divergence against the conditional charges and leaves $-\log_2\mathbb E m^b$. Omit zero contexts and approximate irrational types on their positive support by rationals. The same argument with an unconditional one-bit filter and conditional fraction $g(h)$ yields the first expression. This argument extends the [uniform slice construction](COVERS.md) by allowing arbitrary variation across the contexts.

## Reducing to one variance

For a nonnegative score $X$ with mean $\mu>0$ and variance $v$, use the law tilted by $X/\mu$. Under this law $X$ has mean $\mu+v/\mu$. Jensen's inequality for the convex function $x^{b-1}$ on positive values gives
$$
 \mathbb E X^b \ \ge\ \mu(\mu+v/\mu)^{b-1}.
$$
The right side increases in $\mu$ and decreases in $v$ for $0<b<1$, also apparent from $\mu^{2-b}/(\mu^2+v)^{1-b}$. The tilted law assigns zero mass to zero scores.

Let $c=\mathbb E p_0(h)$ and $\epsilon=(Q^2-1)^{-1}$. Outside the interval in the [table of rational thresholds](results/context_rules.csv), one of the original $b=1$ lines in [the uniform proof](MARKERS.md#5-uniform-bound-by-a-pair-of-linear-inequalities) suffices. In the interval $[c_0,c_1]$, use
$$
 \mathbb E g\ge1-c_1-\epsilon,\qquad
 \mathbb E m\ge e_1-(e_1-e_2)\epsilon+(e_0-2e_1+e_2)c_0 .
$$
For the target 1.505 use $[0.295339,0.30450]$. For 1.5 use $[0.29289,0.31185]$. With the respective lower mean $\mu_0$, upper variance $v_0$, target $T$ and fixed charge $d=1$ for $g$ or $0$ for $m$, the middle-region check reduces to the exact integer comparison obtained by clearing denominators in
$$
 2^{200(T-d)}\mu_0^{200} > (\mu_0+v_0/\mu_0)^{11}.
$$
The decision cutoff, including ceiling and padding, exceeds 1.505. None of these conditional witnesses is used to change a replay floor.

## Controlled changes of dependence on the actual support

Use the [48-bit count construction](BARRIER.md#a-realizable-count-distribution). Let $X$ be a separate uniform 48-bit letter on private labels of mask 8. A further independent four-bit letter there chooses the original control $h$ in $j$ of its 16 values and $h\oplus X$ otherwise. Determine the error class from the resulting control as before. Every member of this family has the **same** global frequencies $p$ and squared energy per row averaged over the box equal to one. The unaltered diagonal and off-target unit errors allow exact decoding with every integral lift.

With $t=j/16$, conditioning on $h$ gives class law $(1-t)p+t\,\delta_{\mathrm{class}(h)}$. The two conditional charges change with $t$. The table shows the better of the two, rounded upward.

| Probability of using $h$ alone | Upper coefficient |
|---:|---:|
| 0 | 1.481657 |
| 1/2 | 1.486232 |
| 7/8 | 1.499145 |
| 15/16 | 1.503208 |
| 1 | 1.509690 |

The [integer checker](contexts.py) computes each power using exponent 189 and a 200th-root comparison. A separate decimal evaluation checks the printed charges. This is a comparison of certificates. At $t=1$ the endpoint knows the control and can instead use the local correction costing less than 0.51. That correction is not justified by the same information when $t<1$.
