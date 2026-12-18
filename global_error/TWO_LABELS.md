# Exact global optimum for two labels on a line

This is a project derivation. We have no external review of the proof. It uses the ordinary [flat diagonal law](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L753-L764), [direct sums](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L622-L642), [entropy of readable blocks](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L693-L732) and, in one proof for the middle site, [exact modular congruence](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910). It is not a statement about execution time.

## Contract and result

At three labeled positions $A,B,C$ on a line, share one $d$-valued symbol on $AB$ and an independent one on $BC$. The tensor is
$$
Y=\sum_{i,j=0}^{d-1}e_i^A\otimes e_{ij}^B\otimes e_j^C.
$$
The symbol at $B$ holds the pair. Assume both lengths are positive. The two outer labels may occupy the same point. Set $s=2^q$ with $q\ge2$. Allow
$$
Z=Y+R/s+sM,\quad R,M\text{ integral},\quad
\|R\|_F^2\le K,\qquad 1\le K<d,\quad K<s^2.
$$
There is **one** numerical budget for the product. We allow coefficients of size $s$. The construction uses unit residuals, so an optional entrywise strict rounding condition $|R_i|<s/2$ preserves all the optima. Leaving out either correction leaves the optimum at $(|AB|+|BC|)\log_2 d$.

**Middle site.** When $B$ is between $A$ and $C$ the joint optimum also equals that exact price.

**End site.** When $B$ is at an end, exchange $A,C$ as necessary so $W=|BA|\ge L=|BC|$ and put $t=L/W$. The joint optimum of the ordinary supremum price is
$$
\boxed{J=W\log_2\left((d-1)d^t+(d-K)^t\right).}
$$
At $W=L$ this gives $W\log_2(d^2-K)$. The best conventional path with one index across each gap instead costs
$$
C_{\rm path}=L\log_2(d^2-K)+(W-L)\log_2 d .
$$
The formulas can select different placements. In the computation tables $L=0$ is a code for the middle-site case, with $W$ then equal to the full span. It does not denote a zero-length physical connection.

## Proof of the spectral optimum

**Rank bound.** View $Z$ as a matrix with rows at $B$ and columns indexed by $(A,C)$. Its integral part $I+sM$ has odd determinant. The perturbation $R/s$ has matrix rank at most $K$, since it has at most $K$ nonzero entries. The resulting matrix rank is at least $d^2-K$. Without the numerical error the matrix is invertible. Without the modular error the perturbation has operator norm at most $\sqrt K/s<1$, so again the matrix is invertible. Any invertible matrix here is equivalent to $Y$ by a basis change at $B$ alone.

**Middle site.** The $d$ cyclic permutations $i\mapsto i+c\bmod d$ give disjoint perfect matchings of the $d^2$ row indices at $B$. At most $K<d$ rows meet the numerical error. Choose a matching avoiding them. Restricting to those rows gives an integral tensor congruent modulo two to a single $d$-symbol label across all three sites after a local permutation. Its price is at least $W\log_2 d$ by exact congruence, which attains the original price because $B$ is in the middle.

There is also an elementary alternative for this case. The next reduction produces a coordinate pattern missing at most $K$ pairs. Keep only a surviving cyclic matching in the reduced pattern to obtain the same diagonal. This proof uses ordinary spectral properties and the odd determinant argument.

**Coordinate reduction for an arbitrary representative.** For distinct sites, use a basis change and projection at $B$ to make its slices an echelon basis for the row space of the matrix. Order the coordinates $(i,j)$ by distinct weights $di+j$. Rescale the $i$ coordinate at $A$ by $z^{di}$ and the $j$ coordinate at $C$ by $z^j$. At $B$ divide each slice by the power corresponding to its first pivot. For $z\ne0$ these are local invertible changes. The resulting tensor is polynomial in $z$ and its constant term has exactly the pivot pairs, one basis vector at $B$ for each. This keeps at least $d^2-K$ pairs.

For clarity, no continuity assumption about the spectral value is needed. The $n$-th tensor power is a polynomial of degree at most $n(d^2-1)$. Interpolate its constant term as a sum of at most $n(d^2-1)+1$ evaluations at nonzero real arguments. The direct-sum bound adds at most $W\log_2(n(d^2-1)+1)$ to the price of the power. Divide by $n$ and take the limit. Every ordinary price of the representative is therefore at least that of its pivot pattern.

**Price of a coordinate pattern when B is at an end.** Let $c_i$ count retained entries in row $i$ of the $A,C$ pattern. Omit empty rows. Each row block is a shared $c_i$-symbol label on $BC$ and has price $L\log_2 c_i$. Its row label is readable at $A$ and $B$, the endpoints of the entire span. The readable-block entropy inequality gives, for any row distribution $p$,
$$
H\ge W\,h(p)+L\sum_i p_i\log_2 c_i.
$$
Choosing $p_i\propto c_i^t$ gives $W\log_2\sum_i c_i^t$. The reverse inequality follows by taking a direct sum of the blocks over all sites, then mapping their $C$ registers to the common space. Thus the price is exact for every ordinary value. When the leaves coincide the two-site matrix formula applies directly.

Since $0<t\le1$, shifting one kept position from a less occupied row to a more occupied row that has space cannot increase the sum of powers. For at least $d^2-K$ kept positions, its minimum occurs for $d-1$ full rows and one row of size $d-K$. This proves the lower bound.

**Attainment.** For each $j<K$, take the rows and columns indexed by $(0,j),(1,j)$. Replace their identity block by
$$
\begin{pmatrix}1&s\\1/s&1\end{pmatrix}.
$$
These $K$ pairs are disjoint. Their common row direction at $A$ is $e_0+s e_1$. Choose that direction as one member of a fixed basis at $A$. For the other $j$ the row spaces at $A$ remain full. After a basis change at $B$ the resulting pattern has $K$ entries missing in a single row. It attains the bound. At coincident leaves it has ordinary matrix rank $d^2-K$.

## Unequal precisions for a single numerical step

Keep the modulus $2^q$ but replace the numerical step by $2^{-b}$, with $b\ge1$ and $K=1$. If $b<q$, every $B$ matrix is invertible. For a diagonal error multiply the affected row by $2^b$. Modulo two the scaled matrix is still the identity. For an off-diagonal error its cofactor in $I+2^qM$ is divisible by $2^q$, so the determinant update is an even integer. In either case a local inverse at $B$ gives the original price. With $b\ge q$ the construction works with $2^b$ in the large entry, provided that magnitude is allowed. Thus the precision threshold has a mathematical role. In particular one global step with $b=5,q=26$ cannot use this two-label mechanism.

## Conventional comparisons under the same restrictions

A path joining consecutive ordered sites pays each gap length times the base-two logarithm of the dimension across that gap. The cut next to $B$ requires dimension at least $d^2-K$ when $B$ is an end. The other cut requires at least $d$. Indeed, if the $A$ dimension were below $d$, the $B$ matrix rank could be at most $d(d-1)<d^2-K$. The construction above realizes both ranks. Two sequential exact matrix factorizations attain the cut ranks on a path. With central $B$ both outer ranks must be $d$. These observations prove the path formula and show the controls optimize their own objective.

A conventional method targeting the **same** spectral objective can pivot the matrix, fill complete rows and construct the displayed pairs. The type-count expression for the row pattern produces the same answer. The joint arithmetic permission changes what is feasible. The two-label optimizer does not require a new arithmetic theorem to implement. The ordinary geometry is needed to justify the spectral objective. Any disagreement with a path planner alone cannot establish an advantage under a shared hardware cost.

## Reversals and minimality

In each example $B=0$ and $C$ stays fixed. Only $A$ moves. Both single-error regimes agree with exact reconstruction.

| $d$ | $K$ | $C$ | $A_P$ | $A_Q$ | P, all prices | Q, exact | Q, joint | Q, joint path |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 3 | −2 | 3 | 5 | 6 | 4.754888 | 4.754888 |
| 2 | 1 | 3 | −3 | 4 | 6 | 7 | 5.692791 | 5.754888 |
| 2 | 1 | 7 | −6 | 9 | 13 | 16 | 12.966121 | 13.094738 |
| 16 | 1 | 708 | −721 | 722 | 5,716 | 5,720 | 5,715.999905 | 5,716.002233 |

The first example co-locates $A$ and $C$ in Q. The others keep every site distinct. In the last two, Q wins only under the joint spectral objective. All can use $q=26$. The binary examples already work at $q=2$.

For two binary labels, $K=1$ and **distinct integer sites**, [enumeration](results/triples.csv) visits all 720 labeled triples with minimum zero and span between 2 and 16. There are 135 cost classes and 9,045 class pairs. Classes with the same $W,L$ have identical costs in every regime. We found 235 strict reversals, 15 strict path versus spectral disagreements and 6 cases satisfying both. The first reversal needs maximum span 6, and the first reversal with the path ranking the other way needs 13. [Class comparisons](results/class_pairs.csv) give the three signs separately. These minimality statements concern this two-label graph and these contracts only.

For the separate family with Q co-located, take chain span $2L-1$ against parallel length $L$. Q wins jointly precisely when $d^{2L-1}>(d^2-K)^L$. The ratio increases with $L$. We check both adjacent integers for the first strict win. For $d=16$ this happens at $L=709$ with one step and at $L=46$ with 15 steps. These thresholds apply to that family.

![Smallest crossing in the parallel comparison for two numerical budgets](scaling.svg)

## Independent checks

[chain.py](chain.py) computes outward intervals for the prices. [exact.py](exact.py) verifies signs after exponentiation using integer powers and rational enclosures of $W$-th roots. All 9,045 class comparisons and all seven [displayed and extended examples](results/placements.csv) agree. The integer recomputation does not evaluate any logarithm.

The [finite lift check](results/finite_lifts.csv) takes all 65,536 matrices $M$ with binary entries, the zero residual and each of 32 signed unit residuals at $s=4$. The matrix determinant lemma is evaluated using integer cofactors, with all reported rank drops checked again by full determinant expansion. Of 2,162,688 matrices, 2,154,816 retain rank four. Among rank-three matrices 2,168 have a right kernel spanned by a product vector and 5,704 have a non-product kernel vector. The first kind attains the optimal missing-cell pattern by local basis changes. The other kind was counted without assuming optimality. This finite enumeration does not cover unbounded modular coefficients. The proof does. [Coordinate checks](results/edge_checks.csv) enumerate deletion patterns for $2\le d\le5$ and $1\le K<d$, checking the extremal row counts and a surviving matching in each.
