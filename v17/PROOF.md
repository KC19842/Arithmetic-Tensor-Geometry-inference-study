# Two blocks of readers

This proof establishes the first unrestricted improvement and repairs the V16 width issue independently. The [marker argument](MARKERS.md) gives the strongest eight-reader bound in the final replay.

This note bounds a mathematical price. The argument permits unbounded integral lifts, inconsistent words and cancellations. The estimate depends on the costs of two smaller groups of sites. The [XOR example](SECTORS.md) uses a related argument with just one active group.

## Statement and assumptions

Let a finite planar set $S$ support a product $Y$ of shared labels. Every label has an alphabet of size $q_i\ge2$ and a support $P_i$ containing $A$ and at least one other site. A row at $A$ specifies an entire assignment. Its correct remote word is $y$. All other remote words are allowed in the ambient tensor, including disagreements between copies of a label.

Let $M=\prod_i q_i$, $W$ be half the perimeter of the convex hull (length on a segment), $\Delta=W(S)>0$, and $w=\sum_i W(P_i)\log_2 q_i$. Write $\mathcal P$ for the supremum of ordinary values over the whole plane, over the reals or complexes. Keep the [V16 model](../v16/PROOFS.md) with
$$
 Q=2^{26},\quad \epsilon=(Q^2-1)^{-1},\quad
 T=QZ=QY+E+Q^2J,\quad E,J\ \text{integral},\quad
 \|E\|_F^2\le M(1+\epsilon).
$$
The exact decoding condition remains available. This proof needs only the displayed assumptions.

Partition the remotes into two nonempty groups $L,R$. Take upper bounds
$$
 b\ge\max_i W(P_i)/\Delta,\qquad
 r\ge\max_{U=L,R} W(\{A\}\cup U)/\Delta.
$$
Use $b=1$ whenever desired. Let $c,d$ be the fractions of **all** rows with $|E_y|<Q$ and zero or one nonzero off-target entry of $E$, respectively. A row outside these classes costs at least two units of squared energy, a single-error row at least one. Thus $2c+d\ge1-\epsilon$.

For $0<x\le 1/2$ and $cd>0$ the new bound is
$$
 \mathcal P(Z)\ge w-\Delta\left[bD(x;c,d)+2r h(x/2)\right],\qquad
 D(x;c,d)=(1-x)\log_2\frac{1-x}{c}+x\log_2\frac{x}{d}. \tag{1}
$$
Here $h$ is binary entropy in bits. These are subprobability masses, so $D$ includes the cost of discarding rows. For $x=0$ use just $b\log_2(1/c)$ when $c>0$.

## What comes from ATG

For a fixed ordinary evaluation, tensor products add, local maps cannot increase the value and nonzero scalar multiplication is free. A shared diagonal of dimension $m$ on $P$ can provide one synchronized index to the sites of $P$ at price $W(P)\log_2m$. We use the [flat diagonal law](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L819-L832) and [local operations and sums](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L671-L691).

The arithmetic step uses the [modular approximation theorem for shared labels](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2012-L2064) and [existence of a modular flat](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1279-L1288). If $V$ is integral and $V\equiv Y^{\otimes n}\pmod2$, its price is at least $nw$. In the theorem take base 2, denominator exponent 0, modular exponent 1, zero numerical correction, and modular correction $Y^{\otimes n}-V$. Every tensor power below concerns a fixed formal tensor.

The code, the split polynomial, the subset count and the numerical constants below are project derivations. The cited theorems are inputs. No step relates wire price to execution time.

## Proof of (1)

**Filter.** For $U=L,R$, encode the entire local word tuple in $U$ by a mixed-radix integer $e_U$ that is a sum of site-local nonnegative integers. Translate one code range by a fixed constant so the two ranges are disjoint. Assign the translation to one site of its group. Set
$$
 g(z)=t^{e_L(z_L)}+t^{e_R(z_R)} .
$$
If $z\ne v$, at least one group differs. Its two exponents cannot cancel against the other group, so $g(z)-g(v)$ is nonzero even as a polynomial modulo two. In a one-error row with bad column $v$, multiply each entry in column $z$ by $g(z)-g(v)$. In a clean row use 1. Discard other rows. In both cases divide by $2^{\nu_2(Q+E_y)}$ at $A$.

The divisor is at most $Q$ because $0<Q+E_y<2Q$. The bad cell is killed exactly, and every pure lift remains even after the division. Every coefficient of the resulting polynomial tensor is integral. Modulo two, only the correct column survives in each kept row, with a nonzero polynomial there. This includes bad words that are inconsistent among remote readers.

**Two subset labels.** Take $n$ copies with exactly $k=nx$ single-error rows in the row sequence, with $x$ rational and $n$ a multiple of its denominator. At $A$ let $K$ be the set of these positions. Expand the product on $K$ by the three choices $t^{e_L}$, $t^{e_R}$ and $-g(v)$. Group terms by the counts $j,l$ of the first and second choices. Supply two shared labels.

* $A$ and the left group receive a $j$-subset of the $n$ positions.
* $A$ and the right group receive an $l$-subset of the $n$ positions.

The remotes multiply by their own monomials on their subset. Only $A$ needs to test that the subsets are disjoint and contained in $K$. It supplies the remaining $-g(v)$ factors, its row test and all denominators. No remote reader is asked to find $K$, infer a class or read a second site's word.

For fixed $j,l$ the labels cost at most
$$
 r\Delta\left(\log_2\binom nj+\log_2\binom nl\right)
 \le 2nr\Delta\,h(x/2)
$$
by concavity and $j+l\le k$. The two subset sizes can vary. One may sum over the polynomially many choices at polynomial overhead, as detailed next.

**Combining different label sizes.** Work at the same ordinary evaluation throughout. The manuscript's sum inequality adds at most $\Delta\log_2 m$ to the maximum evaluation of $m$ summands with common output spaces. Here the two labels may have different sizes in different summands. There are at most $(k+1)^2$ pairs of sizes. Each summand has the original output sites after all selector indices are contracted.

**Interpolation.** In each kept row take the coefficient at the sum of the least exponents with odd coefficients on its correct factors. Products over $\mathbb F_2[t]$ have this least exponent with coefficient one. Every wrong column has all coefficients even. With one indeterminate shared across the $n$ copies, the degree is $O(n)$ for a fixed instance. The coefficient map is implemented using a common list of distinct nonzero rational evaluations and row-dependent interpolation coefficients at $A$. The logarithmic price of the evaluations and count pairs is $O(\log n)$. Intermediate maps may be rational. The resulting tensor itself is integral and congruent to a partial target modulo two.

**Cover.** The retained fraction equals
$$
 p_n=\binom nk c^{n-k}d^k,\qquad
 \log_2(1/p_n)=nD(x;c,d)+O(\log n).
$$
By the [label-wise cover](../v16/RELAY.md#1-a-covering-charge-by-label) its restoration costs at most $b\Delta\log_2(1/p_n)$ in the price bound. Apply that argument to the fixed $n$-copy alphabet, with the uniform law on the retained assignments. The sum of conditional entropy deficits is exactly $\log_2(1/p_n)$ and each bit costs at most $b\Delta$. This uses a further tensor power for the covering argument, taken at fixed $n$. For $b=1$ the elementary [first-hit cover](../v16/AUDIT.md#common-reader-proof) suffices. Its single full label has dimension at most $\lceil (1+n\ln M)/p_n\rceil$. The common reader routes one preimage to each desired output row, preventing even multiplicities.

Apply the congruence theorem after the cover. All upper costs hold at each ordinary evaluation, so taking the supremum and dividing by the number of copies gives (1) in the limit. The explicit estimates use rational $x$. Continuity gives the remaining cases where the formula is finite.

## Removing the unknown error fractions

Fix a rational switch $c_0$, upper switch $c_1=7/20$, and active fraction $x$. If $c\le c_0$, apply the [full two-term rule](../v16/PROOFS.md#2-a-collision-free-filter-and-its-exact-counting-limitation) on all clean and single-error rows with the label-wise cover, using $c+d\ge 1-c_0-\epsilon$. If $c\ge c_1$, keep just the clean rows. In the middle use $d\ge1-2c-\epsilon$ in (1). The resulting function of $c$ is convex because both negative logarithms have positive affine arguments. Its maximum is attained at an endpoint.

Consequently the largest of the following four charges suffices.
$$
 1+b\log_2(1/(1-c_0-\epsilon)),\quad
 F(c_0),\quad F(c_1),\quad b\log_2(1/c_1),
 \qquad F(z)=bD(x;z,1-2z-\epsilon)+2r h(x/2).
$$

For the direct eight-reader grid use $A=(0,0)$ and the readers $(16,y)/16$ with $y=-7,-5,-3,-1,1,3,5,7$. Split them by the sign of $y$. Then
$$
 \Delta=(2\sqrt{305}+14)/32,\qquad
 r=(\sqrt{305}+6+\sqrt{257})/(32\Delta).
$$
With $b=1$, $c_0=0.33092245$ and $x=0.05199154$ the maximum is at most **1.579754657538804**. The choices were proposed numerically. [Rational bounds](certify.py) prove each charge separately via binary logarithm extraction with outward rounding. The [independent checker](independent.py) uses convex hulls, decimal square roots and decimal logarithms. The [certificate table](results/split.csv) gives all shapes. Each displayed component rounds up independently. The code uses exact rational enclosures before the final rounding.

## Geometric correction for 91 rows

Ninety-one archived histograms also contain a label from $A$ to $(12,0)/16$. This extra point lies in the full triangle but outside the vertical line of consumers. The width of all remote readers divided by the full width is then
$$
 (7+\sqrt{65})/(16\Delta)>0.615 ,
$$
so the 0.573 remote-width input of the eight-reader [V16 relay table](../v16/RELAY.md#4-direct-geometry) does not justify those particular applications of that table. Of these histograms 88 used that relay coefficient. The other three used a label cover. The pure eight-reader case and group 354 have no extra point.

Include the extra reader in the lower group. The boundary of its hull with $A$ visits $A,(16,-7),(16,-1),(12,0)$ in sixteenth units. Thus $r$ increases to $(\sqrt{305}+6+\sqrt{17}+12)/(32\Delta)$. For $b=1$ the new coefficient is at most **1.579991935812442**, strictly below the previously charged 1.581517709876290. This separately proves every affected numerical floor. The [91-row audit](results/extra_point.csv) lists the original and new charges. No modified relay estimate is required.
