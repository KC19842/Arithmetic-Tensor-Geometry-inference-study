# Keeping two-error rows in the hidden example

**Theorem for review.** Fix the [V16 hidden numerical residual](../v16/hidden16.py). Under the [ATG inputs](PROOF.md#what-comes-from-atg), for every integral lift $J$,
$$
 \mathcal P(Z)\ge w-1.300135\,\Delta .
$$
An explicit 5,000-copy calculation gives $1.3088452$ in place of $1.300135$. The bound uses only one low bit from each of four remote words. Its small coefficient relies on the specified relationship between the sector, the seed and the errors. The general price question remains open.

[Finite calculations](results/parity_cover.csv) · [Primary code](parity.py) · [Small projections](results/parity_projection.csv) · [Independent calculations](crosscheck.py) · [Standalone integer check](verify_lemma.py)

## 1. Two covers and one remote test

Keep the notation and definition of $T=QY+E+Q^2J$ from the [finite proof](SECTORS.md). Write $S_0=2^{32}$ for the number of values of the private seed. These bits are read at $A$ and $R_{-1}$. Let $D=\{R_{-7},R_{-5},R_5,R_7\}$. Three relative widths will be used.
$$
 \rho=W(D)/\Delta=(7/8)/\Delta<0.573,\quad
 b=W(\{A,R_{-7},R_5\})/\Delta<0.945,\quad
 g=W(\{A,R_{-1}\})/\Delta=\sqrt{257}/(16\Delta)<0.656.
$$
Here $\Delta=(2\sqrt{305}+14)/32$. The activation index no longer needs to reach $A$. The high-letter shift and the seed shift do reach $A$, each on its own support.

In each copy take the least significant bit of the low byte at each reader in $D$ and form their parity. A correct tuple has paired copies and parity zero. The [V16 remote sign test](../v16/PROOFS.md#4-test-agreement-only-among-remote-readers) uses the product of four local signs. Retain the following three classes. Discard the 9,176 consistent paired high changes.

| Class | Sectors | Condition on the seed |
|---|---:|---|
| C, clean | 21,299 | None |
| I, one low change | 13,762 | Offset odd |
| D2, two distinct low changes | 21,299 | Both offsets odd |

When the seed condition holds, **each** numerical off-target column has parity one. No independence of the two offsets is assumed. For I the offset is $1+(s\bmod 255)$. For D2 the original generator enumerates ordered distinct pairs of nonzero bytes in lexicographic order, with index $s\bmod(255\cdot254)$ starting at zero. Counting complete periods and the remaining prefix gives
$$
 u_1=2155905153/S_0,\qquad u_2=1077952632/S_0 .
$$
These are exact fractions of allowed seeds. They are independent of the correct low value and of the affected reader. The code checks the original offset functions against an independent list construction.

For $n$ copies take exact class counts $(c,i,d)$ with $c+i+d=n$. The active set $K$ consists of the $k=i+d$ nonclean positions. Before any seed condition the fraction of eligible sector strings is
$$
 p_H=\frac{n!}{c!\,i!\,d!}
 \frac{21299^{c+d}13762^i}{65536^n}.
$$
Among seed sequences the fraction for any fixed arrangement of these classes is $p_S=u_1^i u_2^d$.

First shift $X^n$ to obtain the required classes, and then shift the private seed string to meet the conditions. Eligibility of the arrangement in the first step is independent of the seed. The second shift never changes the sector. Use the first successful preimage at $A$ for each step. The remote sites perform only their own synchronized XOR permutations. This is the [successive cover argument](COVERS.md#global-counts-can-mislead).

For the first list, the sector universe has $2^{16n}$ elements. For the second list all that matters is a seed word and its sequence of requirements (none, odd single, odd pair). There are at most $2^{32n}3^n<2^{34n}$ such pairs. The same lists therefore cover the other coordinates too. With independent uniform translations, the exponential miss bound proves existence of lists of lengths
$$
 m_H=\left\lceil\frac{16n+1}{\eta p_H}\right\rceil,\qquad
 m_S=\left\lceil\frac{34n+1}{p_S}\right\rceil.
$$
The factor $\eta$ records how many arrangements the parity test can retain. We prove $\eta=1$ for the elementary test and $\eta=1/2$ for the smaller test. [The table](results/parity_cover.csv) also gives a conservative second list with $96784n+1$ in the numerator, covering even the full row universe.

## 2. Elementary test

Require the four-bit parity to be zero at every position. Expand the product of the $n$ averages of the identity and the sign product. The resulting mask is exactly zero or one. One shared index of $n$ bits on $D$ suffices. Each reader applies its sign on the positions specified by the index. The factor $2^{-n}$ can be supplied at one of the four readers.

Only $A$ needs to select eligible rows and divide by $Q^n$. Every surviving wrong column contains a pure lift and no numerical error, so its coefficients after division are even. On a correct word the scalar is a product of odd integers. Thus $\eta=1$. After the two covers the output is integral and congruent to $Y^{\otimes n}$ modulo two. Using the price rules and integral congruence theorem as in [the original proof](SECTORS.md#finite-proof-from-the-brief), the loss coefficient is at most
$$
 \frac{\rho n+b\log_2 m_H+g\log_2 m_S}{n}.
$$
For $(c,i,d)=(112,45,43)$ the bit ceilings are $200,87,144$. This already proves **1.456395** at just 200 copies. For $(2803,1123,1074)$ they are $5000,1701,3276$ and the coefficient is at most **1.3243002**.

## 3. Fewer tests while retaining arbitrary lifts

Take $k\le n/2$. Let $L_k=\sum_{j=0}^k\binom nj$. There exists a binary matrix $H$ with $r=1+\lceil\log_2 L_k\rceil$ rows such that at least half of the $k$-subsets $K$ have the following property. No other binary vector of weight at most $k$ has the same image under $H$ as the indicator of $K$. Indeed, draw the entries independently and uniformly. For each fixed $K$ and different vector, a collision has probability $2^{-r}$. A union bound gives probability at most $(L_k-1)2^{-r}<1/2$. Average over $K$ and fix a matrix with at least the mean success rate. If $r\ge n$ the identity is enough.

Use only these isolated $K$. Every $k$-subset has the same number of sector strings of the specified type, even after distinguishing I and D2. Thus at least $p_H/2$ of sector strings remain. This proves $\eta=1/2$. The common reader can test this condition from its own row. The same matrix is used in all rows.

Let $s$ be the parity word from the actual remote column sequence. Require $Hs=0$ over $\mathbb F_2$. This multiplier is
$$
 2^{-r}\sum_{z\in\mathbb F_2^r}(-1)^{z\cdot Hs}.
$$
The word $s$ is the sum of four local bit strings. Consequently each sign in the sum is a product of four signs and a selector of $r$ bits on $D$ suffices. There is no information about $K$ at the remote sites. The sum is an exact zero or one over the reals.

**The reason a dense lift is harmless.** If $s$ is zero, any surviving wrong column is a pure lift somewhere. Suppose instead that $s$ is nonzero and passes. Denote its support by $F$. The indicator of $K\triangle F$ has the same image under $H$ as the indicator of $K$. Isolation implies
$$
 |K\triangle F|>k,\qquad |F\setminus K|>|F\cap K|.
$$
Each position in $F\setminus K$ is clean but has a parity error, so it contributes a multiple of $Q^2$. Numerical off-target entries can occur only in $F\cap K$. All other factors contribute at least a multiple of $Q$. After dividing by $Q^n$ the product is divisible by $Q^{|F\setminus K|-|F\cap K|}$, hence even. This also holds for zero entries and for negative or arbitrarily large lifts. The target passes with an odd value. The strict inequality matters. One unit numerical error together with one $Q^2$ lift and a correct factor $Q$ gives 1 after division by $Q^3$ if a test admits both flips.

For $(c,i,d)=(3248,895,857)$, $n=5000$ and $k=1752$, the exact bit ceilings are $r=4668$, $\lceil\log_2 m_H\rceil=2278$ and $\lceil\log_2 m_S\rceil=2617$. The result is
$$
 \frac{0.573(4668)+0.945(2278)+0.656(2617)}{5000}
 =\frac{3272113}{2500000}=\mathbf{1.3088452}.
$$
Even charging the seed list for all assignments gives **1.3102884**.

## 4. Limiting calculation

Write $q=(c,i,d)/n$, $p=(21299,13762,21299)/65536$ and $x=q_I+q_{D2}$. The entries of $p$ are unconditional masses. For a fixed rational type and growing multiples of its denominator, the binomial and multinomial estimates in [the split proof](PROOF.md) give the coefficient
$$
 \rho h(x)
 +b\sum_j q_j\log_2(q_j/p_j)
 +g\left(q_I\log_2(1/u_1)+q_{D2}\log_2(1/u_2)\right).
$$
The factor two in the sector cover and the union factors have vanishing cost per copy. At $q=(64961,17905,17134)/100000$, [outward rational logarithms](certify.py) give at most **1.300134997437583**. This is a sufficient schedule with no assertion of global optimality. Using all $n$ parity checks and $q=(56055,22456,21489)/100000$ instead gives **1.315269632826676**.

The large projections and shift lists are proved to exist. They have no claimed efficient implementation. [Small cases](results/parity_projection.csv) enumerate all binary matrices for $(n,k,r)=(3,1,2)$ and $(4,1,3)$ and all one-dimensional kernels for $(5,2,4)$. The [three-copy contraction](parity.py) verifies 12,288 cells with two errors, unrelated dense lifts and real-valued character sums. The formal proof supplies the quantifier over every lift.
