# Covers when the other symbols matter

[Finite proof](SECTORS.md) · [Integer checks](fibres.py) · [Costs](results/brief.csv) · [Live contexts](results/gated_rows.csv) · [Limitation](LIMITS.md)

## A sufficient condition

Let $X$ be one shared letter of size $N$ with relative width $b$. A context $z$ fixes all other letters. Each row of $T=QY+E+Q^2J$ has a correct remote word $y$. Keep two disjoint classes $C_z,V_z$ of $X$ values. The sets may vary arbitrarily with $z$. Assume that for **each** context their sizes are at least $C,V$ respectively. Use one fixed remote set $U$ with $W(\{A\}\cup U)=a\Delta$.

The [finite proof](SECTORS.md) needs zero numerical error off the target on clean rows and one visible error on active rows in its original form. The following weaker conditions suffice for the polynomial version.

* At each retained row $q_y=Q+E_y$ is nonzero modulo $Q^2$. Write $d=\nu_2(q_y)<52$.
* Call a wrong column critical if its numerical residual is nonzero modulo $2^{d+1}$. Clean rows have no critical column.
* In each active row all critical columns have the same projected word on $U$, different from the target projection. The projection uses fixed local functions. The critical word may vary by row. All other columns can be arbitrary multiples of $2^{d+1}$ in the numerical residual.

Divide by $2^d$ at $A$. On active rows additionally multiply by $g(x)-g(v)$, where $g$ is a product of site-local integer polynomials encoding the projected word injectively modulo two. The monomial encoding from the finite proof is one choice. All critical columns vanish. Other wrong coefficients are even after division, and the surviving target polynomial is nonzero modulo two. This argument requires no energy bound. Check energy and the decoder separately when proposing an admissible example.

## One cover for all contexts

For $n$ copies choose $k$ active positions. Each fixed string of contexts permits at least $\binom nk C^{n-k}V^k$ values of $X^n$. Indeed the sets for distinct active-position choices are disjoint. Use random independent translations in a cyclic alphabet or XOR translations in a binary alphabet. For any output row the probability of a retained preimage is at least
$$
 p=\binom nk (C/N)^{n-k}(V/N)^k .
$$
If $M$ is the **total** number of assignments, a list of $m=\lceil(1+n\ln M)/p\rceil$ shifts suffices. There are $M^n$ possible requested rows. The union bound is $M^n e^{-mp}<1$. A single list works for every context, including those whose eligible values are disjoint. The common reader picks one preimage by first hit. Each remote copy of $X$ uses the selected shift without seeing the context.

Let $L=\sum_{j=0}^k\binom nj$. If $g$ has degree at most $D_0$, $D=kD_0+1$ evaluations suffice. Using the same ATG inputs as the [finite proof](SECTORS.md#inputs), the loss coefficient is at most
$$
 \frac{a\log_2 L+b\log_2 m+\log_2 D}{n}.
$$
One may replace the last term in the numerator by $a\log_2 D$ because all evaluation-dependent maps are on $\{A\}\cup U$. A single selector of size $LD$ there supplies the two indices. This cheaper charge needs no assumption about the remote positions outside $U$.

In group 354 use $M=2^{96784}$, $C=21299$, $V=16058$, $N=65536$, $a<0.741$, $b<0.945$, $n=5000$, $k=1000$. Replacing $\ln M$ by 96,784 gives a 4,941-bit shift list. A fixed 48-bit projected word gives **1.4795618** even with full-width interpolation. Merely concatenating every input at the two readers would need 24,502 evaluation bits at this power and would fail this numerical target.

## A compact polynomial for all bits

There are $d_U=24492$ input bits at the two readers combined, counting copies separately. Number them by $0\le j<d_U$. At reader $s$ use the polynomial
$$
 g_s(x_s)=1+\sum_{j\text{ local to }s} x_{s,j}t^{d_U+j},\qquad g(x)=\prod_{s\in U} g_s(x_s).
$$
In degrees $d_U,\ldots,2d_U-1$ the coefficients of the product are precisely the input bits. Every cross term has degree at least $2d_U$. This gives injection modulo two even for inconsistent words. The polynomial is a single product of local maps at any fixed evaluation. At two sites its degree is at most $2(2d_U-1)$. Now $D\le97\,966\,001$ has a 27-bit ceiling and the local evaluation charge gives
$$
 \frac{0.741(3604+27)+0.945(4941)}{5000}=1.4719632 .
$$
This covers arbitrary critical changes visible in the complete two-reader word under the uniform per-context counts. If critical columns coincide only after a smaller projection, encode that projection instead.

As a separate check, the long concatenated code works at one million copies. For $x=1/5$, the elementary binomial bounds $\binom nk\ge2^{nh(x)}/(n+1)$ and $L\le2^{nh(x)}$ follow by considering the mode and the initial tail of a binomial distribution of parameter $x$. [Integer exponentiation](sectors.py) bounds the limiting expression with rounded widths by $7311/5000$. The ceiling of $\log_2(2(96784n+1)(n+1))$ is 58. Interpolation has at most $24492+\lceil\log_2(k+1)\rceil=24510$ bits. This gives the conservative coefficient $7311/5000+(0.945\cdot58+24510)/10^6=1.48676481$.

## Global counts can mislead

All examples below use the actual direct group 354 supports. Take high letters on masks 65 and 130 and separate low bits on both. Use four classes, clean C, one visible V, one other O, and two-error D. For a concrete residual, change a single low bit at $-7$ on V, one at $7$ on O, and use those two distinct wrong columns on D. Give each numerical error coefficient one. These are allowed inconsistent columns. Each construction has global counts proportional to $(21299,16058,6880,21299)$. The squared energy averages exactly one. The target numerical diagonal is zero, and nearest rounding and modular reduction give exact recovery for every lift.

**Changing letters suffices in the first example.** Assign classes by consecutive intervals of the 16-bit high letter on mask 130 alone. For a fixed value in D, no change in the letter on mask 65 can reach C or V. Translating the high letter on mask 130 instead works in every context, with the same relative width.

**No single original label suffices in the second example.** Use three bits $X$ of mask 65 and sixteen bits $H$ of mask 130. For $X=7$ every $H$ is in D. For the seven other values, allocate consecutive intervals in $H$ to C, V and O, leaving the rest in D. For each total $q$ from the first three global counts, give slice $X=i$ exactly
$$
 \lfloor8q/7\rfloor+\mathbf1_{\{i<8q\bmod7\}}
$$
values. This preserves the stated global fractions. There are **14,979** values of $H$ with no usable $X$. For $X=7$ there is no usable $H$. Varying an unrelated symbol cannot help. A larger joint alphabet including both high letters would require the union of their supports.

**Two separately priced covers succeed.** First move $X^n$ into the seven live slices at every position. The retained fraction is $(7/8)^n$ and $3n+1$ is sufficient for the logarithmic union factor. Then, in each live context, at least 24,341 clean and 18,352 visible values of $H$ are available. Use the second shift list with all 96,784 bits in the union bound. At $A$ choose both preimages in order, using the first successful pair. Each remote sees only the selector for its own symbol. These are fixed lists, so no remote needs another reader's output.

At 5,000 copies the two lists have ceilings of 978 and 3,978 bits. With the original 48-bit test and a full evaluation charge the coefficient is
$$
 (0.741\cdot3604+0.945(978+3978)+58)/5000=1.4823968 .
$$

The [toy construction](fibres.py) builds both lists explicitly on smaller alphabets and checks all 256 assignments. There are 208 assignments with multiple hits. The proof for the large box uses existence of the lists, with no assertion that they can be stored or queried efficiently.
