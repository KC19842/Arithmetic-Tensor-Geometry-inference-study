# The hidden XOR example with every integral lift

**Conditional theorem.** For the numerical residual in [V16's second example](../v16/STRESS.md#no-single-reader-predicts-the-class), every integral lift satisfies
$$
 \mathcal P(Z)\ \ge\ w-1.4771048\,\Delta .
$$
The argument proposed in the V17 brief works. An integer filter below strengthens its finite bound to **1.4655048** at the same 5,000 copies. A limiting calculation gives **1.461280** rounded up. A separate [remote parity proof](PARITY.md) improves this to **1.300135** by keeping some double rows. The claim fixes the numerical residual. The optimizing residual in group 354 is unknown.

## Inputs

Use the product of shared labels $Y$, ordinary whole-plane price $\mathcal P$, label price $w$, and planar width $W$ of [the model](PROOF.md#statement-and-assumptions). Write $A=(0,0)$, $R_j=(1,j/16)$ for odd $j$ between $-7$ and 7, and $\Delta=W(\{A,R_{-7},R_7\})$. The common reader $A$ knows every assignment. At each row $y$ there is exactly one correct remote word. All remote words, including inconsistent ones, are possible columns.

The [ATG inputs](PROOF.md#what-comes-from-atg) are local monotonicity, product additivity, the value $W(P)\log_2 m$ of a shared selector on $P$, the ordinary sum bound, and the integral congruence theorem. The latter follows from [the pinned modular approximation theorem](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2030-L2064) and [modular flat existence](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1279-L1288). The proof uses these results as hypotheses. No external referee has checked the project deductions.

Let $T=QZ=QY+E+Q^2J$ with $Q=2^{26}$. The 16-bit high letters $X,H$ and their eight-bit low letters $u,v$ are read, respectively, at the remote pairs $(-7,5)$ and $(-5,7)$ and at $A$. Set $s=X\oplus H$ and $N=2^{16}$. Scan the [original generator](../v16/hidden16.py) with the two chosen readers $U=\{R_{-7},R_{-5}\}$.

| Sectors | Number | Treatment |
|---|---:|---|
| Clean numerical row | 21,299 | Keep |
| Paired high change | 9,176 | Keep, one selected site changes |
| One low change visible in $U$ | 6,882 | Keep |
| One low change outside $U$ | 6,880 | Discard |
| Two low changes | 21,299 | Discard |

The high changes alternate between the two duplicated labels. The remaining 13,762 one-error sectors rotate over four sites, beginning at $-7$. Exactly $2\cdot3440+2$ hit $U$. Write $C=21299$ and $V=16058$ for the clean and retained active counts. The private index changes the nonzero offset, never the classification. The paired clean rows have zero numerical residual even where the originally specified lift was nonzero. The energy per row averaged over the box is exactly one. Rounding $T/Q$ to the nearest integer and reducing modulo $Q$ recovers every entry for all $J$.

## Finite proof from the brief

**1. Cancel at the two selected readers.** In $n=5000$ copies keep the rows with exactly $k=1000$ active sectors and all others clean. The selected positions $I$ are known at $A$. Let $e(x)$ concatenate the two specified 24-bit words in a remote column $x$. This is a sum of site-local integers. For each active position $i$, let $v_i$ be its unique bad column and $y_i$ its correct one. The codes differ.

Multiply the entry in column sequence $x$ by
$$
 Q^{-n}\prod_{i\in I}\left(t^{e(x_i)}-t^{e(v_i)}\right).
$$
If any active bad column occurs, the coefficient vanishes identically. Otherwise all factors of $T$ are multiples of $Q$. Every surviving wrong sequence has at least one pure lift divisible by $Q^2$, so all its coefficients after division are even integers. On the target, the scalar left after division is a product of odd integers $1+QJ_i$. The lowest degree of the binomial product is $\sum_{i\in I}\min(e(y_i),e(v_i))$. Exactly one term attains it, with sign $+1$ or $-1$. Coinciding higher degrees do not matter.

Expanding the product requires a selector of size $L=\sum_{j=0}^k\binom nj$ on $\{A\}\cup U$. It supplies a subset $B$. Only $A$ tests $B\subseteq I$ and supplies the row constants, signs and divisor. Each selected reader applies its monomial on the positions of $B$. Other readers use identity maps. At most $D=k(2^{48}-1)+1$ common nonzero rational evaluations suffice. Using their interpolation weights at $A$ extracts the indicated coefficient separately for each row. The summed tensor is integral and congruent to the retained partial target modulo two. No integrality is imposed on intermediate terms.

**2. Restore all sectors.** There are $B_0=\binom nk C^{n-k}V^k$ retained sector strings. A uniform shift of $X^n$ by XOR reaches the retained set with probability $p=B_0/N^n$ for each output string. With $m=\lceil(16n+1)/p\rceil$ independent shifts the probability of any miss is at most $2^{16n}\exp(-mp)<1$. This union bound covers all other variables because eligibility here depends only on $s^n$.

Supply the shift index on $\{A,R_{-7},R_5\}$. Both remote copies of $X$ use the shift. At $A$ map the preimage for the first covering shift to each requested output row. One input may feed several outputs, which is a linear map. Every output has exactly one contributing preimage for the chosen shift. The remote maps are permutations on the entire word box. Thus translated wrong entries remain even, including on overlapping translates.

**3. Charge the operations.** Relative to $\Delta$, the activation and shift widths are
$$
 a=\frac{\sqrt{305}+\sqrt{281}+2}{2\sqrt{305}+14}<0.741,\qquad
 b=\frac{\sqrt{305}+\sqrt{281}+12}{2\sqrt{305}+14}<0.945 .
$$
At any fixed ordinary evaluation the cost is at most $n$ times the value of $Z$ plus $\Delta(a\log_2 L+b\log_2 m+\log_2 D)$. Take the supremum. Integral congruence to $Y^{\otimes n}$ gives the lower bound $nw$ for that supremum. The three bit ceilings are 3,604, 4,928 and 58. Therefore
$$
 (w-\mathcal P(Z))/\Delta
 \le (0.741\cdot3604+0.945\cdot4928+58)/5000
 =1.4771048 .
$$
[Exact table](results/brief.csv) · [Integer recurrences](fibres.py) · [Independent reconstruction](independent.py)

## Shorter integer proof

Only one site in $U$ changes on each retained active error. Encode a local high and low pair by
$$
 f(X,u)=1+2\big(u\oplus(X\bmod2)\big),\qquad g(x)=f(X_{-7},u_{-7})f(H_{-5},v_{-5}).
$$
A high change flips the low bit of the high letter because its XOR offset is $i\oplus(i+21299)$, which is odd. A low change replaces one low value by a different one with the same high letter. Either change alters one odd factor between 1 and 511. The other factor is odd and unchanged. Consequently $\ell=\nu_2(g(y)-g(v))$ satisfies $1\le\ell\le8$.

On an active row multiply by $(g(x)-g(v))/(Q\,2^\ell)$, and on a clean row divide by $Q$. The bad cell is killed. The target is odd, and pure lifts retain a factor divisible by $2^{26-\ell}$. The same subset selector and the same shift cover now work with no evaluations. This gives **1.4655048** at 5,000 copies. Even $n=400,k=80$ suffices, with charges of 285 and 410 bits and loss at most **1.4965875**. The technique adapts [V15's valuation argument](../v15/TRACES.md) with an explicit code for this example. If both selected factors change, swapping them can defeat this code.

## Limit and scope

With $x=k/n$ fixed up to $1/2$, binomial entropy estimates give
$$
 a h(x)+b\left[(1-x)\log_2\frac{1-x}{C/N}+x\log_2\frac{x}{V/N}\right].
$$
At $x=1/5$ this is at most 1.461435531884372. At $x=533/2500$ it is at most 1.461279855905698. [The ablations](results/controls.csv) show why the two different supports matter. For example, keeping the local activation while paying full width for coverage gives 1.515598 at $x=1/5$. [All affected subsets](results/subsets.csv) were checked. Only the two adjacent outer pairs pass at that fixed type.

The [V16 correlation argument](../v16/STRESS.md#no-single-reader-predicts-the-class) gives the stronger loss below 0.474 for its one specified sparse lift. It relies on that lift's small remaining norm. The present result permits **every** integral lift of the fixed numerical residual. The [context extension](COVERS.md) relaxes the fixed-residual condition. The [obstruction](LIMITS.md) explains why the new conditional result cannot simply be substituted for an unrestricted price bound.
