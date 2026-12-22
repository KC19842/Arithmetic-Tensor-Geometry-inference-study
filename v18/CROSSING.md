# Below three halves on the eight-reader grid

**Theorem for review.** Assume the [ordinary and modular ATG results](PROOF.md#mathematical-inputs). Keep the product of shared labels, common reader $A$, full ambient word box, and $T=QZ=QY+E+Q^2J$ of [the basic proof](PROOF.md#result). Put the eight readers at $(16,j)/16$ for $j=-7,-5,\ldots,7$. Allow one additional reader $(12,0)/16$ if its labels are shared only with $A$. For **every** admissible $E$ and every integral $J$,

$$
 \boxed{\mathcal P(Z)\ \ge\ w-1.499815694790056\,\Delta.}
$$

No part of this theorem requires an error distribution inferred from observations. The detector and the label widths below depend on the grid. The [1.500950823505726 bound](PROOF.md) needs neither grid-specific step. The two- and four-reader grids have different parameters.

[Directional efficiencies](results/directional.csv) · [Ten vertices](results/conditional_vertices.csv) · [Dual coefficients](results/dual.csv) · [Primary checker](crossing.py) · [Independent rational check](verify_crossing.py) · [Finite tests](stress.py)

## 1. Quantities used throughout

All prices below are in units of $\Delta$. Denote the efficiency of this particular representative by $R=2^{(\mathcal P(Z)-w)/\Delta}$. A construction costing at most $L$ proves $R\ge 2^{-L}$. Larger efficiency is stronger. We combine lower bounds on the **same number** $R$.

Let $p_0,p_1,p_2,p_3$ be the clean, single, double and discarded proportions from the basic proof. Write $c=p_0$ and

$$
 U=1+\epsilon-p_1-2p_2-3p_3\ge0.
$$

A single or double row is regular if its numerical diagonal is zero and its numerical errors are all $\pm1$. The total proportion of irregular singles and doubles is at most $U$, by charging at least one additional unit of energy to each.

A consistent remote word agrees on all repeated labels and therefore corresponds to a unique target. Let $B'$ count, as a fraction of the $M$ assignments, **distinct** consistent nonclean targets appearing as numerical errors of regular singles or doubles. A nonclean target means the source row of that target is outside class 0.

Write $h$ for the tuple of all original labels read at both endpoints, allowing an empty tuple. All other labels cost at most $b=189/200$ per bit of deficit. This follows by checking the [255 nonempty masks](results/grid_masks.csv) and the optional private reader. The set of remote readers of repeated labels lies on the vertical line and has width at most $7/8$. In group 354, $h$ has 48 bits. Class fractions $p_j(h)$ use all completions of a fixed $h$ under the uniform assignment law.

A single or double row **crosses** if at least one of its numerical off-target words is consistent and has a different $h$ from the target. Write $X_1,X_2$ for their respective fractions of all rows. In a crossing, the triple or pair of words varies at **both** endpoints. Define

$$
 I=\mathbb E_h\min\{p_0(h),p_1(h)+p_2(h)\},\qquad
 Z_* = X_1+\tfrac12 X_2+I.
$$

The next four estimates isolate the possible obstacles. All constants are rounded in the safe direction by the linked checkers.

## 2. Two bounds from the basic filters

Let $e,g$ be the two [full-width efficiency vectors](PROOF.md#5-two-simultaneous-bounds), extended by zero on class 3. Set $d=g_0-g_2>0$. Since $g_0=g_1\ge 2g_2$ and $p_2+2p_3\le c+\epsilon$,

$$
 R\ \ge\ g_0-d(c+\epsilon). \tag{1}
$$

Mixing the two bounds with the weight in [the original profile](results/profiles.csv) gives the lower line $M_*+\eta(1+\epsilon-j)$ on class $j$ with $M_*\approx0.35332045424$ and $\eta\approx0.24947839425$. We can strengthen the result to

$$
 R\ \ge\ M_*+\eta(U+B'/2). \tag{2}
$$

**Pivot proof.** Choose one witnessing row for every target counted by $B'$. Modulo two the unscaled witness row of $T$ contains just its one or two numerical errors. Order the **whole** ambient box by a mixed-radix code that is a sum of local digits. Its reversal also has this form. In at least one order, at least half the selected targets are first among the odd entries of their witness. This includes a target paired with an inconsistent word. Use that order for all rows.

Upgrade those distinct targets to class 0. At $A$ supply the chosen unscaled witness instead of the old input row when this output is requested. It needs only the constant multiplier. The original filters for other outputs are unchanged. A linear map may reuse an input, with different coefficients, for several outputs.

To remove later odd entries, also multiply every remote word $x$ by $t^{a(x)}$ for the chosen order, using a fresh indeterminate and local factors. In every product extract the coefficient at the sum of target codes at $A$, together with the ordinary filter coefficients. All filtered entries are integral. An odd term can only use the pivot or a larger word in every position, so equality of the total codes forces all pivots. The common grid has polynomial size for the fixed alphabet. Its normalized cost vanishes. This extends the [V16 pivot argument](../v16/PROOFS.md#3-recover-consistent-columns-despite-arbitrary-lifts) to a mixture of pivots and filtered rows.

Each upgrade raises the mixed efficiency by at least $\eta$, including an upgrade from class 3. Before upgrades the energy line gives $M_*+\eta U$. This proves (2).

## 3. Directional marker prices

We next prove

$$
 R\ \ge\ H_*+\mu Z_*,
 \qquad H_*\approx0.3532671357273,\qquad \mu=0.00334. \tag{3}
$$

Use the same two hubs and priors as the basic proof. In either construction let $C_j$ be its original **inner** marker prices, $P$ the common prior, $B$ the prior on one outgoing leg and $r$ its relative wire length. For the ternary construction set $z=1.056$, and for the binary construction set $z=1.102$. On the lower endpoint multiply the weight of outgoing symbol 1 by $z$, on the upper by $1/z$, then normalize each prior separately. Leave $P$ unchanged. Put

$$
 k=r\log_2[(1+B_1(z-1))(1+B_1(1/z-1))],\qquad
 \alpha=r\log_2 z,\qquad C'_j=C_j+k.
$$

Symbol 0 costs $C'_0$, and symbol 2 where applicable costs $C'_2$. For symbol 1 the two prices are $C'_1-\alpha$ and $C'_1+\alpha$. We also use the reverse assignment of priors. The checks prove $C'_0<C'_1-\alpha$ and, in the ternary case, $C'_1+\alpha<C'_2$.

**Passing these prices to each site.** Give a reader at height $j/16$ a grade $\ell_s=7+j$ and give the optional reader grade 7. The reverse grades are $14-\ell_s$. Group the auxiliary tensor by the counts of **each symbol on each physical leg**. The number of count arrays is polynomial in the power for fixed sites. At any vertex placement, outgoing counts determine the counts on the compressed common leg. The construction in [Section 3 of the basic proof](PROOF.md#3-price-of-the-binary-markers) gives the same tensor by expanding compressed symbols locally and imposing the specified leg counts. Erasing a marker moved to $A$ replaces its price by $C'_0$ and cannot increase the charge.

Use joint convexity with the actual barycentric weights, keeping the counts fixed. A vertical site is a mixture of the two endpoints with upper weight $\ell_s/14$. The optional site is a mixture with weights $1/4,3/8,3/8$ at $A,L,R$. Thus the price of a symbol 1 sent to $s$ is bounded by

$$
 C'_1-\alpha+\alpha\ell_s/7.
$$

The same formula holds for the reverse orientation using the reverse grades. This bound is on an auxiliary tensor with fixed counts. We never move the input data or supply the chosen recipient to $A$.

### 3a. Ternary markers with a graded first symbol

Use the three columns $(1,F,H)$ in the row determinant, with

$$
 F(x)=\sum_s t^{\ell_s}u^{a_s(x_s)}, \qquad H(x)=\sum_s v^{a_s(x_s)}.
$$

The nonnegative exponents $a_s(x_s)$ are injective across local symbols and sites. The variables $u,v,t$ are independent. Use $F(x)-F(b_1)$ on a single with bad word $b_1$. The determinant kills both bad words on a double by equality of rows over the integers.

On a single the lowest odd $t$-degree at the target is the smallest grade among changed sites. On a double it is the smallest grade among sites where the three words are not all equal. To see the latter assertion, expand in the $F$ column. At any varying site at least one symbol occurs exactly once among the three words. Its $u$ monomial has coefficient equal up to sign to the difference of the other two $H$ polynomials, nonzero modulo two because those words differ. Sites with all symbols equal contribute zero, and distinct exponents prevent cancellation.

Let $d_*$ be the minimum grade on which the **two bad words** differ. The target degree is at most $d_*$. The cofactor multiplying $H(x)$ is $\pm(F(b_1)-F(b_2))$, with all degrees at least $d_*$. This last fact keeps the first-symbol charge from being counted a second time on doubles.

In an expansion, let $j$ be the $t$-degree of a term, **including its cofactor at $A$**. The following are upper prices on that term.

| Class | Upper price |
|---|---|
| Clean | $C'_0$ |
| Single | $C'_1-\alpha+(\alpha/7)j$ |
| Double | $C'_2+(\alpha/7)(j-d_*)$ |

For a double using $H(x)$ the cofactor gives $j\ge d_*$. For an $F(x)$ term the price follows from $d_*\le14$ and $C'_1+\alpha\le C'_2$. A constant term also satisfies it because $C'_0\le C'_2-2\alpha$. These are statements about individual terms, so no positionwise knowledge is required at the remotes.

For each retained output product extract the coefficient at the sum of its lowest odd target degrees in $t$, then use least odd degrees in $u,v$ to preserve its target. Keep only count arrays whose **total** price is within the resulting bound. Every monomial contributing to this coefficient is included by the preceding table, even on wrong words. Equivalently, group the exact coefficient extraction by counts first and omit groups whose selected coefficient is identically zero. Each retained group uses ordinary interpolation on a common polynomial-size grid. This prevents a truncation of the determinant from leaking a numerical error before division.

Take the better of the two orientation bounds for a fixed retained law. It is at most their average. A changing site has average grade 7 over the orientations. A crossing single has minimum grade 0 in each. The resulting per-class charges are $C'_0$ on clean, $C'_1$ on ordinary singles, $C'_1-\alpha$ on crossing singles and $C'_2$ on all doubles.

### 3b. The graded refinement on a subset

In the [product construction](PROOF.md#1-what-one-row-costs) use $(1,G,GF)$ with the same graded $F$ and a separate variable for $G$. For a double the lowest odd $t$-degree is again the least grade among varying sites. A singleton local symbol contributes its $G$ times the difference of the other two $G$ values. This is nonzero modulo two by injectivity. The other classes do not use $F$.

For an outer subset of size $m$ use $mC'_0$ plus $C'_1-C'_0-\alpha>0$ per actual refinement and $\alpha/7$ times its grade. The number of refinements is at most the number of doubles. The sum of their grades is at most the extracted $t$-degree since all cofactor degrees are nonnegative. Apply the same count grouping and average the two orientation bounds. The resulting charges are

$$
 D_0=D_1=\log_2(1+2^{C'_0}),\qquad D_2=D_0+C'_1-C'_0.
$$

Subtract $\alpha$ on crossing doubles. As usual the $m$-subset sum accounts for the logarithm in $D_0$. All grade arguments are before the final interpolation. The exact vanishing and divisibility argument is the same as for the ungraded determinant.

### 3c. Conditional covering

The [directional table](results/directional.csv) gives rational lower bounds $v_i$ on $2^{-\mathrm{charge}_i}$ for each of these constructions in the order clean, single, crossing single, double, crossing double, discard. Here single and double as table rows exclude crossings. For the conditional proportions $p_i(h)$ on those six classes, each construction independently proves

$$
 R\ \ge\ \mathbb E_h\,\Phi_v(p(h)),\qquad
 \Phi_v(p)=\left(\sum_i p_i v_i^{1/b}\right)^b.
$$

Indeed, order the original labels of $h$ first and apply [the conditional cover](../v17/CONTEXTS.md#two-conditional-entropy-bounds). At fixed $h$ tilt the conditional class proportions by $v_i^{1/b}$ and use uniform assignments within each class. Tilt the marginal on $h$ by $\Phi_v$. The respective divergence costs have weights $b$ and 1. The charge and both divergences sum to at most $-\log_2\mathbb E_h\Phi_v$. Omit zero masses and approximate on the positive support by rational types. The orientation comparison was for an arbitrary retained law, so it applies before this minimization.

Mix the two efficiencies with ternary weight approximately $0.5627384119466511$. For the three ordinary classes and the discard, the mixed lower line is $H_*+\eta'(1+\epsilon-j)$ with $\eta'>0$. The [ten checks](results/conditional_vertices.csv) show that the mixed conditional functions dominate this line averaged over the six classes **plus**

$$
 \mu\left(p_{\rm single\ cross}+\tfrac12 p_{\rm double\ cross}
               +\min(p_{\rm clean},p_{\rm singles}+p_{\rm doubles})\right).
$$

Here the two plural quantities include crossings. On each side of the minimum the difference is concave, so it suffices to test the vertices. Cutting the simplex along that equality leaves the six unit vectors and the four midpoints between clean and one of the single or double classes. Discard lies on the cutting plane. Averaging and using the energy bound proves (3).

## 4. Parity followed by linear cancellation

Let $K\ge 2^{(7/8)/\Delta}$. We prove the complementary estimate

$$
 K R\ \ge\ \tfrac12+\tfrac14 c-\tfrac14\epsilon
              -\tfrac12(Z_*+U+B'). \tag{4}
$$

Apply the [V16 remote agreement test](../v16/PROOFS.md#4-test-agreement-only-among-remote-readers). A uniform binary linear functional of the disagreement vector gives a sign that is a product of local signs. The average of the identity and this sign product projects exactly onto passing words. Its selector reaches only the readers of repeated labels. It costs at most $\log_2 K$. Every consistent word passes. An inconsistent word is killed with probability $1/2$, two with probability at least $1/4$. No independence across rows is needed.

Set all crossing and irregular singles and doubles aside. Keep every clean row. For the remaining singles and doubles with **only inconsistent** errors, keep those with every error killed. For rows containing a consistent error, work separately by $h$. If $p_0(h)\ge p_1(h)+p_2(h)$, omit these rows. At the other $h$, select them when all their inconsistent errors have been killed. Call the latter selected set $D$.

Each row in $D$ has the form $Qe_y+E_{\rm pass}+Q^2J_{\rm pass}$ with every remaining numerical error on a consistent target at the same $h$. The rank of the error matrix on $D$ is at most the number of its distinct target columns. These columns consist of at most $MB'$ nonclean targets and at most the number of clean targets at the contexts where $D$ was allowed.

If this column bound is $L$, at least $\max(0,|D|-L)$ rows can be recovered at zero extra asymptotic charge. Take a basis of the integer left kernel of the surviving numerical errors. The kernel is a direct summand of the integer row module since its quotient is isomorphic to a free subgroup of an integer lattice. Thus its basis remains independent modulo two. Equivalently use the zero rows of a Smith reduction and the corresponding unimodular left operations. Only the left combinations are applied to $T$. Divide by $Q$ and reduce modulo two. The remaining vectors are independent on the original targets of $D$, with every lift even. Integer lifts of binary echelon operations and the pivot extraction of Section 2 recover that many distinct targets. The clean and the all-inconsistent rows kept separately have disjoint targets. The full-width first-hit cover restores the resulting target fraction.

For the count use $\max(0,|D|-L)\ge (|D|-L)/2$. A single with a consistent error is always selected in an allowed context and a double is selected with probability at least $1/2$. After the factor $1/2$ these contribute the same guaranteed rates $1/2,1/4$ as the all-inconsistent rows. In omitted contexts the lost contribution is at most $(p_1(h)+p_2(h))/2$. In allowed contexts the cost of clean target columns is at most $p_0(h)/2$. Together these cost at most $I/2$. Nonclean columns cost at most $B'/2$. Crossing and irregular exclusions cost at most $(X_1+X_2/2+U)/2$. Some fixed test achieves at least the average. Finally $p_0+p_1/2+p_2/4\ge1/2+c/4-\epsilon/4$ by the energy constraint. This proves (4), including when the right side is nonpositive.

## 5. Elimination

Multiply (1), (2), (3) and (4) respectively by $1/(4d),1/\eta,1/(2\mu),1$. Add them. The coefficients of $c,B',Z_*$ cancel and $U/2\ge0$ may be dropped. Thus

$$
 R\ge
 \frac{1/2-\epsilon/4+(g_0-d\epsilon)/(4d)+M_*/\eta+H_*/(2\mu)}
 {K+1/(4d)+1/\eta+1/(2\mu)}.
$$

The [exact rational lower bound](results/dual.csv) is approximately $0.3535985601491651$. Its square times eight exceeds one. The [independent calculation](verify_crossing.py) instead assumes a smaller $R$, derives implied bounds on the clean fraction, the overlap and the nonclean targets, and substitutes them into (4). It recomputes both tilted endpoint prices from their normalized distributions and checks the ten conditional inequalities with rational powers bounded by integer comparisons.

This closes the three-halves question for the stated grid under the cited mathematical inputs. It gives no counterexample or general answer for arbitrary geometries, and makes no claim of optimality or execution speed.
