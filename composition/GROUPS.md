# Joint coding of repeated two-site labels

## Matched problem

At two sites the product of $m$ 16-symbol identities is $Y=I_D$ with $D=16^m$. The independent V9 construction aims for rank $r=15^m$. We ask for the smallest grid exponent $b$ for a real matrix of rank at most $r$. Write $Q=2^{26}$, $s=2^b$ and require

$$
Z=I_D+R/s+QH,\qquad R,H\ \text{integral},\quad
\frac{\|R/s\|_F^2}{D}\le\epsilon^2=\frac{1}{Q^2-1}.
$$

Decode each component of $Zv$ by nearest integer, halves up, then reduction modulo $Q$. Require the input $v$ back for **all** $v\in\{0,\ldots,15\}^D$. Coefficients and intermediate registers are uncapped. We chose the relative tolerance to include both the separated product and the grouped constructions. It is about four times the V7 single-label norm tolerance. The sensitivity to that choice is material.

**Tighter comparison.** At $b=26$ and the original relative target $1/(4Q)$, at most $D/16$ unit cells can be nonzero in $R$. Since $I_D+QH$ has odd determinant, the rank is at least $15D/16$. Applying the single-label completion to one factor and leaving the others alone attains this rank with a valid decoder. Consequently the original relative tolerance cannot realize $15^m$ for any $m>1$ at that precision.

## Direct use of the manuscript

The [ATG rank theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L407-L440) for norm and divisible errors applies across the two sites. It implies

$$
b\ge \left\lceil (1-\epsilon^2)\frac{D}{r}
\left(26-\log_2\left(1+\frac{\epsilon}{\sqrt{1-\epsilon^2}}\right)\right)-26\right\rceil .
$$

The theorem needs only the two-error decomposition. It applies even without the vector decoder. The code uses rational intervals for the square root and log and certifies the displayed integer lower limits. At $b=26$ the target at $m=10$ is above the lower bound. The target at $m=11$ is below it. Ratios decrease with $m$, so every larger target in this sequence is excluded too. The [trace proof](CUT.md) makes the same comparison on an actual cut of the auxiliary many-site tensors.

**Conventional lower bound with the decoder.** Replace each residual by its centered representative modulo $Q$ of smallest absolute value. The norm cannot increase. Decoding the basis vectors ensures these residuals lie in $[-1/2,1/2)$. For any input, build it by unit increments. A single step changes a residual component by at most $1/2$, so it cannot cross the gap between adjacent permissible rounding intervals spaced $Q$ apart. The accumulated error stays in the interval around zero. Taking 15 on just the positive and then just the negative entries of a row shows its absolute sum is at most $1/15$. Thus $I_D+R/s$ is nonsingular.

Expand the determinant of $B=sI_D+R=sZ-sQH$ by columns. Terms using more than $r$ columns from $sZ$ vanish. Therefore $(sQ)^{D-r}$ divides the nonzero integer determinant. The product of singular values is at most the root mean square of those singular values raised to power $D$. The Frobenius bound gives
$$
(sQ)^{D-r}\le |\det B|\le \big(s(1+\epsilon)\big)^D.
$$
This implies $b\ge\lceil(26-\log_2(1+\epsilon))D/r-26\rceil$. This matched conventional argument uses the decoder. It gives the same rounded bound as the manuscript on the tabulated cases, with different hypotheses. The additional bound on the number of small cells below sharpens both at short lengths.

## A concrete upper bound

Partition the $D$ positions into $r$ groups whose sizes differ by at most one. For a group of length $k$ take the rank-one matrix $Z_{ij}=Q^{j-i}$ using zero-based indices. Its largest magnitude and reciprocal of its smallest nonzero entry are both $Q^{k-1}$. Hence

$$
b_{\rm group}=26(\lceil D/r\rceil-1)
$$

suffices. All large entries are divisible by $Q$. In each row the sum of squared small terms is at most $1/(Q^2-1)$ and the absolute sum is less than $1/(Q-1)$. Both the matched norm target and all-vector decoding hold. This is ordinary positional packing in radix $Q$, followed by rescaling, rounding and reduction. No spectral machinery is required to construct it.

For $1\le m\le10$ all groups have size one or two. There are $D-r$ pairs. Each has one small cell, so at $b=26$ its total energy in grid units is $D-r$, the least possible by matrix rank. This establishes the exact feasibility threshold of ten at that precision.

## Exact minimum precision through ten labels

| Number of labels | Minimum $b$ | Attaining construction |
|---|---:|---|
| 1 or 2 | 25 | Independent length-three chains with singletons |
| 3 through 10 | 26 | Rank-one pairs with singletons |
| 11 | 27 to 52 | Lower inequality and a grouped construction, with a gap |

For the first two cases let $s=2^{25}$. On each of $D-r$ disjoint triples use
$$
Z=\begin{pmatrix}1&1/s&0\\0&1&1/s\\-s^2&0&1\end{pmatrix}.
$$
The first two rows are independent. The third equals $-s^2$ times the first plus $s$ times the second. The large entry is divisible by $Q$. The two numerical steps give total squared grid energy $2(D-r)$, within the stated allowance at 25 bits. All four-bit inputs decode. This pays for a smaller fractional grid with a large coefficient of magnitude $2^{50}$.

To rule out smaller $b$, set $K=\lfloor D\,2^{2b}/(Q^2-1)\rfloor$. For every case first check $K\ge D-r$, necessary by ordinary rank. Wherever that test alone leaves a smaller candidate, $b\ge1$ and $K<2^{2b}$. Then the [V7 component and determinant argument](../separability/RANK.md) requires $K\ge(D-r)\lceil 26/b\rceil$. [lower.py](lower.py) checks every smaller integer grid and verifies these hypotheses before applying the second condition. For larger $m$ we report a range, without assuming the grouped construction optimal.

## What the CPU implementation actually sends

Each grouped channel holds $\sum_{j=0}^{k-1}Q^j v_j$. A fixed ordinary unsigned field for that channel needs exactly $26(k-1)+4$ bits. Summing across groups yields $26(D-r)+4r$ bits. At $m=2$, rank drops from 256 to 225 while this field total grows from 1,024 packed bits to 1,706. Any lossless fixed-length joint code for the entire input needs at least $4D$ bits by counting, and radix-16 packing meets this bound. Channel count alone gives no compression.

[codec.py](codec.py) tests all 69,904 vectors on blocks of lengths one through four, including all 4,096 triples in the 25-bit construction. The larger two-site vector runs test 12 patterns per dimension, including all-zero, all-maximum, alternating, a digit ramp and deterministic random vectors. [Raw vectors summary](results/vectors.csv) records input hashes and error counts. For the literal product it evaluates every nonzero coefficient using arbitrary-precision integers. The grouped implementation uses shift and extraction operations. [Block checks](results/blocks.csv) verify the conventional packed representation too. There is no fixed-width overflow or hardware timing claim.
