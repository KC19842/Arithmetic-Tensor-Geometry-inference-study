# Three bits at a unit equilateral triangle

**Result for review.** The minimum ordinary planar spectral price under the V13 joint allowance is **5/2**. This handles arbitrary rational representatives of the specified shape, including cancellations and unbounded integer lifts. The argument below is a project derivation. We use [the ATG statements checked here](SOURCE_AUDIT.md) and [Strassen's tight three-tensor theorem, as stated in Vrana and Zuiddam, Theorem 1.37](https://ir.cwi.nl/pub/28609/28609.pdf#page=16). Neither source is being credited with the optimization result.

[Exact checks](triangle.py) · [Worked representatives](results/triangle/witnesses.csv) · [Entropy certificates](results/triangle/entropy.csv) · [Scope](#what-this-settles)

## Problem and upper bound

Write $a=(u,v,w)$, $b=(u,v)$ and $c=(u,w)$ for binary letters and let $Y$ be the indicator of the eight consistent triples in the $8\times4\times4$ box. Set $Q=2^{26}$. An admissible tensor satisfies
$$
 T=QZ=QY+E+Q^2J,\qquad E,J\in\mathbb Z^{8\times4\times4},\qquad
 \|E\|_F^2\le 8Q^2/(Q^2-1).
$$
Hence the residual energy is at most eight by integrality. Rounding $Z$ to the nearest integer and reducing modulo $Q$ returns $Y$ entrywise since $|E_i|/Q<1/2$. No bound on $J$ is used.

Let $\mathcal P$ denote the supremum over ordinary spectral values on the whole Euclidean plane over the reals or complexes. A nonzero scalar factor has no effect. At one fixed evaluation $H$, local linear maps cannot increase value, products add, and a common label of size $d$ costs $\log_2 d$ on an edge and $(3/2)\log_2 d$ on the triangle. Thus $\mathcal P(Y)=7/2$.

Replace the identity on $v$ by the rank-one matrix
$$
 \begin{pmatrix}1&1/Q\\ Q&1\end{pmatrix}.
$$
There are four copies, so the energy is four. The remaining common bit and the $AC$ bit cost $3/2+1$. Exchanging $v,w$ gives another optimizer. Splitting $u$ into a singleton and a pair instead costs $3$, since one edge remains in place of the common bit. These are ordinary reciprocal pairings.

## 1. A first-order rank test that sees the inconsistent cells

Flatten at a single site of dimension $d=8$ or $4$, and keep **all** opposite columns. In this paragraph $Y,E,T,J$ are matrices. The map $Y$ is onto and each column is zero or a coordinate vector. Put
$$
 r=\operatorname{rank}E,\quad P=\operatorname{im} E,\quad
 s=\dim\big((Y\ker E+P)/P\big).
$$
Then
$$
 \operatorname{rank} T\ \ge\ r+s\ \ge\ \max(r,d-r)\ \ge\ d/2. \tag{1}
$$

To prove the first inequality consider $E+tY+t^2J$. There is an $(r+s)$-minor with nonzero coefficient at $t^s$. Indeed, use constant invertible row and column maps over the rationals to put $E$ into the corner identity form with an $r$-square identity. The complementary block of the transformed $Y$ has rank $s$. Adjoin one of its nonsingular $s$-minors to that corner. The coefficient is its determinant. Multilinearity, or Cauchy–Binet twice, gives a nonzero coefficient on an original minor too. Every original minor of that size needs at least $s$ columns outside $E$. Thus all lower coefficients vanish and its degree-$s$ coefficient is independent of $J$.

In original coordinates that integer coefficient has magnitude at most
$\binom{r+s}{s}(\sqrt8)^r\le70\cdot4096<Q$
by column expansion and Hadamard's inequality. Evaluating at $t=Q$ and dividing by $Q^s$ leaves the nonzero coefficient modulo $Q$. This avoids treating $Q$ as a formal infinitesimal. The second inequality in (1) follows from $\dim Y\ker E\ge d-r$ and projection away from a space of dimension $r$.

If $r+s=d/2$, necessarily $r=d/2$, $s=0$ and $Y\ker E=P$. Equality in the dimension bound forces $\ker Y\subseteq\ker E$. Consequently
$$
 E=FY,\qquad F^2=0,\qquad \ker F=\operatorname{im}F=P,\quad \dim P=d/2. \tag{2}
$$
Indeed the map $F$ is induced on the quotient by $\ker Y$ and $\ker F=Y\ker E$. In particular $E$ is zero on every column on which $Y$ vanishes. This is a deduction about the numerical residual only. The lift is still arbitrary.

Let $a_*,b_*,c_*$ be the three flattening ranks of $T$. If $a_*=4$ then (2) holds at $A$. There is one more route to the same conclusion. Suppose $a_*=5$ and $b_*=2$. By (2) at $B$ the residual is the result of acting on $Y$ at $B$ alone. In coordinates it has entries
$$
 E_{(u,v,w),\,b,\,(u',w')}=(F_B)_{b,(u,v)}\,\mathbf1_{\{u=u',\,w=w'\}} .
$$
At $A$, both $E$ and $Y$ are therefore direct sums of two identical matrices indexed by $w=w'$, after reordering. The quantity $r+s$ at $A$ is even because both image and projected-kernel dimensions add on direct sums. It lies between four and five, hence equals four. The same reasoning exchanges $B,v$ with $C,w$. Thus it remains to cover exactly these alternatives, allowing overlap.

* $a_*\ge6$, or $a_*=5$ with $b_*,c_*\ge3$.
* Equation (2) at $A$.

## 2. An ordinary lower bound from tight supports

Here the input can be any real or complex tensor at the same points with the first set of ranks above. Call a support tight if there are integer weights, injective separately on each alphabet, summing to zero on each supported triple. For any distribution on such a support with three marginal entropies $h_A,h_B,h_C$ in bits,
$$
 \mathcal P(X)\ \ge\ (h_A+h_B+h_C)/2 . \tag{3}
$$

To see this, multiply $X$ by both cyclic rotations, grouping the three legs at each point. The product is tight by encoding its three weight lists in distinct digits of a sufficiently large base. The independent product of the rotated distributions has marginal entropy $h_A+h_B+h_C$ at **each** point. Strassen's theorem for tight three-tensors gives asymptotic log subrank at least that common entropy. In other words, local maps on powers of the product extract common diagonals at that rate. Each unit of log subrank costs $3/2$ at every ordinary evaluation. For one such evaluation the product costs at most $3\mathcal P(X)$, since precomposing a whole-plane evaluation with an isometry of the triangle is again allowed. Divide by three. This argument does not require any one evaluation to attain several suprema.

A degeneration by local integer powers of a parameter is enough. If after cancellation of negative powers the output is a polynomial $X(t)$ of degree $D$, with $X(t)$ a restriction of $T$ for $t\ne0$, then $H(X(0))\le H(T)$. Interpolate $X(t)^{\otimes n}$ from $Dn+1$ nonzero values and use the [ordinary sum inequality](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L671-L691). The overhead $(3/2)\log_2(Dn+1)$ divided by $n$ tends to zero.

In particular order the $BC$ cells lexicographically, implemented by distinct weights $M i+j$ with $M$ larger than the column count. Put a basis of the $A$ slices into echelon form in this order by a local map. Weight the rows and columns by $t^{Mi},t^j$ and each slice by the inverse weight of its first nonzero cell. At zero one obtains a graph with a distinct $A$ letter for every pivot edge. Such a graph is tight by assigning the negative cell weight at $A$. For $a_*\ge6$ the uniform distribution on edges gives $h_A=\log_2 a_*$ and $h_B+h_C\ge h_{BC}=\log_2 a_*$. Thus (3) exceeds $5/2$.

### Five independent slices

Let $U\subseteq B\otimes C$ be their five-dimensional span. The minimal supporting spaces on the two legs have dimensions at least three and at most four. Let $k_B$ be the maximum rank of $U\to C$ obtained by evaluating at $b\in B^*$, and define $k_C$ symmetrically. Then $5\le k_B k_C$. Choose $k_B$ fixed covectors on $C$ separating the image at a maximizing $b$. They continue to do so on a nonempty open set by a nonzero minor. If a matrix in $U$ vanishes at those covectors it vanishes at every $b$ in that set, hence is zero. Each of the $k_B$ evaluations has rank at most $k_C$. We may therefore exchange the sites and take $k_B\ge3$.

**Four pivots in one row.** If $k_B=4$, start with that row. The graph has four edges there plus one elsewhere. Put weights $1,2,2,2$ on the four, putting 1 in the column of the extra edge, and 3 on that extra edge. Normalize by 10.

**Three pivots and a two-dimensional kernel.** Otherwise take a maximizing $b$. Its kernel $U_b$ consists of two independent matrices. If their combined $B$ support has dimension at least two, some $c\in C^*$ gives independent vectors from those matrices. In fact, two independent linear maps that are dependent at every input have a common image line. If one map has rank at least two, compare two inputs with independent images and their sum to see that the proportionality factor is constant. Compare additional inputs with either of the first two and add each kernel vector to both to check the kernels. If both have rank one, test outside both kernels. This proves the assertion. We may also require $U(b,c)\ne0$, since both conditions are nonempty polynomial open conditions over an infinite field. Start with row $b$ and column $c$. Complete the row basis with two covectors separating the images of $U_b$ at $c$. Echelon reduction gives three pivots in the first row including the corner, and two more in that first column. Use uniform weights.

**Exceptional kernels.** If every maximizing $b$ gives one-dimensional $B$ support, write $U_b=d_b\otimes V_b$ with $d_b$ a line and $V_b$ a plane in $C$. There are at least three distinct lines, since $b$ annihilates $d_b$ and a finite union of proper hyperplanes cannot contain the open maximizing set. Choose three. They span exactly a plane $B'$ since three independent lines would contribute six dimensions. The first two kernels span four dimensions inside $B'\otimes C$. If the third increased that dimension, all five slices would be supported on $B'$, a contradiction. Expressing its line using both of the first two lines therefore shows that all three $V_b$ agree with a plane $C'$. We have
$$
 U=(B'\otimes C')+\langle N\rangle .
$$
Remove the $B'\otimes C'$ component of $N$ by subtraction. If $N$ has a nonzero cell outside both planes, order outside rows and columns first with that cell at the corner. The pivots are a $2\times2$ square plus a disjoint edge. Use uniform weights. Otherwise $N$ has nonzero parts in both off-diagonal rectangles since both supporting dimensions exceed two. Within each rectangle choose bases to make a nonzero entry at its first position. Scale away all other outside rows and columns by positive powers of $t$, retaining only the first outside row and column. In the square, further restrict to the four matrix units as the first four slices. In these coordinates the two remaining vectors in $C'$ and $B'$ can be made the first coordinate vectors by independent basis changes, restoring the square basis at $A$. The fifth slice now has exactly the two cells $(2,0),(0,2)$, indexed from zero. This support is tight, using weights $(0,3,7)$ and $(0,1,7)$ on $B,C$ and the negative cell sums at $A$. Give each square cell weight 2 and the two remaining cells weight 1 each, normalized by 10.

| Support | $h_A+h_B+h_C$ in bits, rounded |
|---|---:|
| Four plus one | 5.04966 |
| Three plus two through the corner | 5.06383 |
| Square and disjoint edge | 5.36578 |
| Square and a two-cell fifth slice | 5.04386 |

Each exceeds five. For integer masses totaling $L$ and marginal counts $m$, the exact test is $L^{3L}>2^{5L}\prod_{i,m}m^m$ where $i$ runs over sites. [The checker](results/triangle/entropy.csv) uses this integer inequality. This completes the first rank alternative.

## 3. At equality in (1), extract four cells without comparing remote bits

Now assume (2) at $A$. Identify the eight consistent columns with $X=X_0\oplus X_1$ via $Y$, where $X_u$ is a $2\times2$ array of coordinates $v,w$. Put $K=\ker F=\operatorname{im}F$ of dimension four. A permitted plane in a block is
$$
 x\otimes\mathbb Q^2\quad\text{or}\quad \mathbb Q^2\otimes x,\qquad
 x\in\{(1,0),(0,1),(1,1)\}.
$$
Here each displayed $x$ denotes its span. Each choice is implemented by a **local** contraction at one of $B,C$ within that site's own $u$ sector, leaving the other sector independently configurable. Both sites retain the sector label. Every opposite-sector cell is kept in the output until the congruence step.

**Plane lemma.** A linear map from a $2\times2$ block of rank at least two is injective on one permitted plane. Compose with two independent output coordinates to obtain two independent bilinear forms. If fixing the first input never gives two independent forms on the second, the pointwise dependence argument above gives a common image line. Fixing the second input nontrivially on that line then gives two independent forms on the first. In either direction the determinant is a nonzero homogeneous binary quadratic, which cannot vanish on all three displayed vectors.

We can choose a plane in each block and place their four standard columns into $S$ so that, with $D=FS$,
$$
 S(\ker D)\ \cap\ \operatorname{im}D=0 . \tag{4}
$$
Here are all cases, exchanging blocks if necessary. Let $p_i=\dim(K\cap X_i)$.

* If both $p_i\le2$, each $F X_i$ has dimension at least two and they span $K$. Choose two vectors from each making a basis. For example first take a basis of each space modulo their intersection and then distribute an intersection basis to fill each pair. With the first pair fixed, apply the plane lemma in block 1 modulo that pair. Now choose a plane in block 0 modulo the images of the plane just chosen. The four images are independent.
* If $p_0=4$, then $K=X_0$ and $F$ maps $X_1$ isomorphically onto $K$. Choose any permitted plane in block 1. In block 0 choose a plane disjoint from its image by applying the lemma to the quotient. Equation (4) follows.
* If $p_0=3$, let $L=F X_0$ be a line. Choose $z\in K\cap X_0$ outside $L$. As $F X_1+L=K$, the plane lemma gives a plane in block 1 with two independent images modulo $\langle z,L\rangle$. Its image together with $L$ spans a three-dimensional space $M$ avoiding $z$. Then $\dim(M\cap X_0)=2$, since $M$ and $K\cap X_0$ are distinct hyperplanes in $K$. Choose a plane in block 0 disjoint from $M$ by the lemma. Every vector killed by $D$ has zero block-1 component and $\operatorname{im}D\subseteq M$, proving (4).

After those local contractions the four consistent columns are $D+QS+Q^2J'$ and every other column is divisible by $Q^2$. Write $k=\operatorname{rank}D$. Select $k$ independent rows and a nonsingular $k$-column minor $N$ there. Keep these rows unchanged. For every other row subtract the combination of pivot rows clearing its $D$ part, after multiplying by $\det N$ to make the row operation integral. More explicitly its coefficient vector is
$$
 z_j=(\det N)e_j^\top-D_{j,I}\operatorname{adj}(N)R ,
$$
where $I$ denotes the pivot columns and $R$ selects the pivot rows. Divide those cleared rows by $Q$. All outputs remain integral. The rows modulo $Q$ on the four consistent columns now have representatives $RD$ and $z_j S$. On all other columns they are zero modulo $Q$.

Over the rationals these representative rows span four dimensions. Indeed the $z_j$ span the left nullspace of $D$, so a vector in their common test kernel with $RD x=0$ has $Sx\in\operatorname{im}D$ and $Dx=0$. By (4), $Sx=0$, hence $x=0$. Choose a nonsingular four-row representative matrix $G$.

The columns of $S$ are orthogonal of norm at most $\sqrt2$, so $\|D\|_F\le4$. Every $k$-minor of $D$ has magnitude at most $(4/\sqrt k)^k\le16$ by the arithmetic-geometric mean bound on singular values. This also bounds the coefficients of $z_j$ by Cramer's rule. Each column of $S$ has at most two ones. Entries of $G$ have magnitude at most 32, so
$$
 0<|\det G|\le64^4=2^{24}<Q .
$$
Multiply the selected output by $\operatorname{adj}(G)$ at $A$ and divide by the largest power of two dividing $\det G$. This is a local rational map. Its output is integral and congruent modulo two to the four-edge tensor with distinct $A$ symbols, two edges in each sector and zero opposite-sector cells. The result holds for **every** $J$. None of these maps projected onto equality of the two remote sector labels.

## 4. Why two differently oriented sectors still cost 5/2

Each sector of the congruence target has a binary wire from $A$ to $B$ or $C$. Take $2n$ tensor factors and retain at each site the sector words containing $n$ zeros and $n$ ones. On the target the words agree. Each site can reorder its own factors using its own word, storing the word index separately. The target becomes a product of a common label of size $\binom{2n}{n}$ and $n$ copies of each sector wire. The actual output is integral and congruent to this product modulo two, even if the original tensor had inconsistent entries. The operations after the congruence are integer maps.

Apply the [integral case of Modular approximation of shared labels](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2030-L2064) once to that whole product, using [modular flat existence](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1279-L1288). It follows that
$$
 2n\mathcal P(Z)\ \ge\ \tfrac32\log_2\binom{2n}{n}+2n .
$$
Divide by $2n$ and let $n$ grow. This gives the required $5/2$. Together with the reciprocal construction this proves equality.

## What this settles

The exact equilateral three-bit question has a matching lower and upper bound under the stated decoder, energy, precision, shape and ordinary supremum objective. The reasoning at rank five uses tightness **only after** reduction to explicit supports. The equality case uses the ATG modular theorem **only after** producing integral congruence. Neither ingredient gives a formula for arbitrary ordinary tensors. [Computational checks](CHECKS.md) exercise proof steps and finite examples. They do not replace the universal argument or constitute independent peer review.

Additional labels, unequal distances, different alphabets, changing the error budget or charging for a decoder can change the optimization problem. [The trace application](TRACES.md) tests those distinctions separately. There is no conversion here from an abstract price to physical communication, time or a repeated-inference tensor power.
