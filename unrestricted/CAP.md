# Two sharp coefficient thresholds

This calculation concerns the **unrestricted matrix problem**. Let $Q=2^{26}$ and $D=s^2$ be an even square with $4\le D\le4096$. Consider
$$
Z=I_D+F/Q+QH,\qquad F,H\in\mathbb Z^{D\times D},
\quad\|F\|_F^2\le DQ^2/(Q^2-1).
$$
The right side floors to $D$. Every small entry has magnitude at most $s/Q<1/2$. All such matrices therefore decode entrywise by rounding then reducing. Write $C=\max_{ij}|Z_{ij}|$.

| Target | Smallest possible $C$ |
|---|---:|
| Lose at least one rank | $Q-(s-1)/Q$ |
| Lose at least half the rank | $Q$ |

These are project derivations. They apply to a two-site identity of this dimension or to an identity block on an appropriate cut. A price change for an unrestricted many-site tensor is a different optimization problem.

## First drop

At $C\le Q-s/Q$ any off-diagonal wrap consumes at least $s^2=D$ grid units of squared error. With no off-diagonal wraps, the diagonal matrix $I+Q\operatorname{diag} H$ has smallest singular value at least one, while the numerical perturbation has norm strictly less than one. With one such wrap the entire error must be in that one entry, leaving a triangular matrix up to a simultaneous permutation with nonzero diagonal. Hence rank is full. Since coefficients are grid multiples, the next possible cap is $Q-(s-1)/Q$.

Write $k=s-1$. On the first $k+2$ coordinates take the following block of the **scaled** matrix $QZ$ and keep the other coordinates exact:
$$
\begin{pmatrix}
Q & Q^2-k & \mathbf1^\top\\
1 & Q & 0\\
\mathbf1 & 0 & QI_k
\end{pmatrix}.
$$
It kills $(Q,-1,-\mathbf1)^\top$, and deleting the first row and column leaves an invertible block. Its energy is $k^2+1+2k=D$. Thus the first threshold is attained. For $D=16$ it lies three grid units below $Q$. For $D=256$ the difference is fifteen units.

## Halving rank

Suppose $C<Q$ and $A=QZ=B+Q^2H$ has rank at most $r=D/2$, where $B=QI+F$. Each $H_{ij}$ has magnitude at most one. Each nonzero **off-diagonal** entry of $H$ forces the corresponding $F_{ij}\ne0$. There are at most $D$ such entries, so $\|H\|_F^2\le2D$. Diagonal wraps are permitted.

**Step 1.** The determinant of $B$ is positive by continuity along $QI+tF$. Its expansion using $A-Q^2H$ makes it divisible by $Q^{2r}=Q^D$. Its magnitude is at most $Q^D(1+s/Q)^D<2Q^D$, since $Ds/Q<1/2$ and the binomial series is bounded by the corresponding geometric series. Thus $\det B=Q^D$. Rank below $r$ is excluded even without a cap. At least one $r$-minor of $A$ is odd. Otherwise expansion along the $r$ columns from $A$ in every term with exactly $r$ correction columns would make the determinant divisible by $2Q^D$.

**Step 2.** Each cofactor of $B$ is divisible by $Q^{2(r-1)}$ by the same column count. Consequently $Q^2 B^{-1}$ is integral. The identity
$$
Q^2 B^{-1}=QI-F+F^2B^{-1}
$$
implies $F^2B^{-1}$ is integral of operator norm at most $D/(Q-s)<1$. Hence $F^2=0$. The odd minor survives reduction from $A$ to $F$ modulo two, so $F$ has rank at least $r$. Its square vanishes, giving $\operatorname{im}F=\ker F$ of dimension $r$.

**Step 3.** For any integral vector $u$ in the rational column span of $A$, one has $Fu\equiv0\bmod Q$. Indeed the columns of the odd minor form a rational basis. Restrict to the rows of that minor and solve for the coefficients by Cramer's rule. Their denominators are odd, and $FA\equiv F^2=0\bmod Q$. Clearing the odd denominator proves the claim.

Now
$$
Z(I-F/Q)=I-HF+QH=:T.
$$
Every column of $T$ is integral in that same span. Thus $F-FHF$ vanishes modulo $Q$. Its norm is at most $s+D\sqrt{2D}<Q$, so $FHF=F$. Consequently $THF=QH^2F$. The integral columns of $H^2F$ are in the same rational span, giving $FH^2F\equiv0\bmod Q$. Their product satisfies $\|FH^2F\|\le2D^2<Q$. We have $FH^2F=0$.

**Step 4.** The operator $FH+HF$ acts as the identity on $\operatorname{im}F$ by $FHF=F$, and on $\operatorname{im}HF$ by $FH^2F=0$. These subspaces are complementary since $HF$ is a projection with kernel $\ker F=\operatorname{im}F$. Thus $FH+HF=I$.

In each diagonal position of this identity the term $2F_{ii}H_{ii}$ is even. Some off-diagonal product must be odd. Since an off-diagonal wrap needs a numerical correction in the same cell, this forces a reciprocal pair $F_{ij},F_{ji}$ of nonzero entries touching every vertex $i$. At least $D$ entries are needed. Equality in the energy budget leaves exactly one nonzero per row, in disjoint reciprocal pairs. This contradicts $F^2=0$. A direct sum of $r$ conventional reciprocal pairs attains $C=Q$ and rank $r$.

## Scope and checks

Only the small-norm and coefficient inequalities through Step 3 constrain the range of dimensions here. The same proof works for other powers of two replacing $Q$ when the energy still floors to $D$, $s/Q<1/2$ and all displayed strict estimates hold. It fixes the fractional grid at the reciprocal of that modulus. For a different denominator, the rounding condition alone still forbids an off-support wrap below $Q-1/2$. At equality positive and negative half ties depend on the rounding convention. With halves up, $Q-1/2$ rounds to $Q$ and $-Q+1/2$ rounds to $-Q+1$. Nearest even accepts both. In the two proved thresholds no half tie can occur.

[cap.py](cap.py) checks the construction and size inequalities, computes all signs in a two-dimensional test and enumerates the dimension-four energy ball for the strict cap. For every supported residual there are two diagonal wrap choices per coordinate and one optional opposite wrap at each nonzero off-diagonal cell. Matrices with no off-diagonal wrap, or one residual of magnitude two, are counted by the triangular or norm argument. The remaining cases use determinant tests and exact rational rank when needed. [Threshold table](results/thresholds.csv) reports coefficients multiplied by $Q$.

The cap for an unrestricted V13 workload reversal somewhere in the last half-unit below $Q$ remains undetermined. Small block minima cannot be multiplied into a global lower bound. The [joint study](joint/README.md) analyzes the cap under an additional structure assumption.
