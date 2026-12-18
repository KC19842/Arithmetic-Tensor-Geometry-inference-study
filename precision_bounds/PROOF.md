# Bounds from minors of the squared numerical error

These are project derivations for dyadic matrices. The manuscript's [rank theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L424-L440) supplies the comparison bound. The two inequalities below use elementary matrix arguments. They have independent numerical checks and have not been externally peer reviewed. We make no priority claim.

## Model and notation

Use base-two logarithms. Let $D\ge1$, $b\ge q\ge1$, $s=2^b$, $Q=2^q$. Suppose
$$
Z=I_D+R/s+QH,\qquad R,H\ \text{integer matrices},\qquad
\|R\|_F^2\le s^2 vD,\qquad 0<v<1.
$$
Put $r=\operatorname{rank}_{\mathbb R} Z$. No rounding or invertibility assumption is imposed. The tolerance $v$ is the **squared** relative norm. All ranks below are over the rationals or reals unless explicitly qualified.

Define the scalar maximum
$$
\Phi(c)=\max_{0\le x\le1}x\log_2(c/x)=
\begin{cases}
c/(e\ln 2)&0<c\le e,\\
\log_2 c&c\ge e .
\end{cases}
$$
At zero take the continuous extension. Differentiate to obtain the maximizer $\min(1,c/e)$.

### Two necessary inequalities

1. The direct calculation with $R^2$ gives
   $$
   q(1/2-r/D)\le\Phi(2^{2b-q/2}v).
   $$
2. Set $z=v/(1-v)$. A bordered determinant gives
   $$
   \boxed{\quad
   q\left(1-\frac{2r}{(1-v)D}\right)
     \le \Phi(2^{2b-q}z)+\frac{\sqrt z}{\ln 2}.
   \quad}
   $$

Each can be combined with the manuscript's bound by taking the strongest exclusion. Neither is claimed to dominate it for every parameter. Both are valid when their left side is nonpositive, in which case they give no useful restriction.

### Why this reaches a tensor cut

Take the flattening of a product of shared labels across a cut with $D$ distinct crossing assignments. Keeping consistent rows and columns partitions its support into disjoint $D\times D$ identity blocks, as in [the manuscript](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L407-L445). The norm squared of the exact tensor is $D$ times the number of blocks. One block has squared numerical norm at most $vD$ by averaging. Restrict to that block. The grid and modular term survive, the matrix rank of the restriction cannot exceed the full cut rank and the numerical residual scaled by $s$ is integral. Thus both inequalities apply to the full cut rank too. This step does not equate inference repetitions with tensor powers.

## 1. The square calculation

Write $A=I+QH$. It has odd determinant. Let $P=A^{-1}R$ and $t=\operatorname{rank} R$. Denominators in $P$ are odd, so reduction modulo powers of two is well defined. Because $sZ=A(P+sI)$, the kernel of $P+sI$ has dimension $D-r$. It meets $\ker P$ trivially. Both kernels are killed by $P(P+sI)$, whose rank is therefore at most $t-D+r$.

Modulo $Q$ one has $P\equiv R$ and $s\equiv0$. It follows that $R^2$ is congruent to a matrix of rank at most $t-D+r$. Put $u=\operatorname{rank}R^2$. In the column expansion of any $u$-minor at most $t-D+r$ columns may come from that lower rank matrix in a nonzero term. A nonzero $u$-minor of $R^2$ therefore has absolute value at least $2^{q(u-t+D-r)}$ when the exponent is positive, with the inequality trivial otherwise. Clearing odd denominators leaves this divisibility unchanged.

The image of $R$ meets its kernel in at most $D-t$ dimensions, so $u\ge 2t-D$. This gives $u-t+D-r\ge(u+D-2r)/2$. If $u=0$ then $r\ge D/2$. Otherwise a $u$-minor has absolute value at most the product of the largest $u$ singular values of $R$ squared. By the arithmetic-geometric mean inequality this is at most $(s^2 vD/u)^u$. Compare the two bounds, take logs and put $x=u/D$. The result is
$$
q(1/2-r/D)\le x\log_2(2^{2b-q/2}v/x).
$$
Maximizing proves the first inequality.

## 2. The stronger determinant calculation

### Retaining an invertible principal block

Set $B_0=sI_D+R$. If zero has algebraic multiplicity $a$ in $B_0$, unitary triangularization shows $a s^2\le\|R\|_F^2$. Indeed those zero diagonal positions become $-s$ after subtracting $sI$. The coefficient of degree $a$ in the characteristic polynomial is nonzero. Up to sign it is the sum of principal minors of size $n=D-a$. Retain a nonsingular principal block $B=sI_n+F$ of that size.

Now $n\ge(1-v)D$ and $\|F\|_F^2\le s^2 zn$. The same block of $sZ$ has rank at most $r$ and is congruent to $B$ modulo $sQ$. The proof below works with this block even when $B_0$ is singular.

### Counting powers of two

Let $\lambda_1\le\cdots\le\lambda_n$ be the exponents of two in the Smith invariant factors of $B$. They sum to the exponent in $|\det B|$. For an invertible rational matrix the corresponding exponents may be negative. They can be computed by clearing denominators and subtracting the exponent of the clearing factor. Write $N_j(X)$ for the number of exponents below $j$. In a singular matrix, zero Smith entries count as infinite exponents.

We use the following elementary observation. Among rational matrices congruent to $X$ up to a difference whose entries all have two-adic valuation at least $j$, the minimum rank is $N_j(X)$. To see this, take a Smith diagonalization after clearing denominators. Unimodular changes preserve both the valuation condition and rank. Delete the diagonal entries with exponent at least $j$ to obtain one admissible matrix. The square submatrix of lower exponents must retain full rank under every allowed perturbation. Dividing each such row by its diagonal entry makes the resulting submatrix the identity modulo two. Consequently, if $\operatorname{rank}(X-Y)\le u$ then $N_j(X)\le N_j(Y)+u$, by adding $X-Y$ to a minimum-rank approximation to $Y$.

Put $T=b+q$, $\alpha=b-q\ge0$ and $r_0=N_T(B)\le r$. Define
$$
C=F^2 B^{-1}=B-2sI+s^2B^{-1},\qquad u=\operatorname{rank} C.
$$
For each $1\le j\le\alpha$, subtracting $2sI$ does not change the count for $B$. Since the exponents of $s^2 B^{-1}$ are $2b-\lambda_i$ in reverse order, the rank observation yields
$$
\#\{i:\lambda_i<j\}\le u+\#\{i:2b-\lambda_i<j\}.
$$

Sum over $j$. The left counts $\sum_{i\le r_0}(\alpha-\lambda_i)_+$. The right counts $\alpha u+\sum_{i>r_0}\min(\lambda_i-T,\alpha)$, since $2b-\alpha=T$. Rearranging gives
$$
\sum_{i\le r_0}\min(\lambda_i,\alpha)+
\sum_{i>r_0}\min(\lambda_i-T,\alpha)\ge \alpha(r_0-u).
$$
In particular
$$
\sum_i\min(\lambda_i,2b)
\ \ge\ T(n-r_0)+\alpha(r_0-u)
\ \ge\ T(n-r)+\alpha(r-u).
\tag{1}
$$
The last expression decreases with $r$. Using the actual count $r_0$ in the first step matters when more than $n-r$ invariant factors are divisible by $sQ$.

### Lower and upper bounds for the same integer

Choose any nonzero $u$-minor $C_{I,J}$, writing the determinant explicitly below. The empty minor is one. The number
$$
L=\det B\ \det(C_{I,J})
$$
is a nonzero integer. It is a bordered determinant by the Schur complement. Since $C=B-2sI+s^2B^{-1}$, all its minors have valuation at least $-\sum_i(\lambda_i-2b)_+$. To check this, diagonalize the inverse term by unimodular row and column operations. The other summand stays integral. In each determinant term each negative diagonal exponent can occur at most once. Inverting the unimodular operations takes integer combinations of the minors and preserves the bound. Thus $\log_2|L|$ is at least the left side of (1).

For the upper bound write $\sigma_i$ for singular values in nonincreasing order. Taking the operator norm on $u$-th exterior powers of $F^2 B^{-1}$ gives
$$
|L|\le
\left(\prod_{i=1}^u\sigma_i(F)\right)^2
\prod_{i=1}^{n-u}\sigma_i(B).
$$
Here the determinant cancels the smallest $u$ singular values of $B$ against the largest ones of the inverse. The first factor is bounded by $(s^2zn/u)^u$. For the second, $\sigma_i(B)\le s+\sigma_i(F)$. Using $1+x\le e^x$ and Cauchy-Schwarz gives
$$
\prod_{i=1}^{n-u}\sigma_i(B)
\le s^{n-u}\exp(\sqrt n\,\|F\|_F/s)
\le s^{n-u}\exp(n\sqrt z).
$$

Compare logarithms. With $x=u/n$ and the zero convention this gives
$$
q(1-2r/n)\le x\log_2(2^{2b-q}z/x)+\sqrt z/\ln 2 .
$$
Maximizing and using $n\ge(1-v)D$ proves the claimed inequality. In particular the inverse in this argument does not require conditioning the input or assuming the numerical error is small in operator norm.

## Applying the bounds at 26 bits

Use $q=26$, $v=1/(2^{52}-1)$ and target fraction $(15/16)^m$. For $m=11$ the original manuscript gives $b\ge27$. The square gives $b\ge32$. At $b=38$ in the stronger test the left side exceeds 0.432 while the right is below 0.133. Therefore $b\ge39$. The test is monotone in $b$. Below $q$ we use the original theorem. The grouped construction gives $b\le52$ for the minimum. No 39-bit construction is asserted.

[limits.py](limits.py) uses outward rational bounds, including the branch in $\Phi$. [integer_verify.py](integer_verify.py) separately checks the exclusions with no logarithms or floating point, using $e>8/3$ and $\ln2>2/3$. For $c>3$ it splits off the power of two and uses $-\log_2(1-2/Q^2)<8/Q^2$. The [integer certificates](results/integer_bounds.csv) record both sides as ratios. The [matrix tests](REVIEW.md) probe the structural proof separately.
