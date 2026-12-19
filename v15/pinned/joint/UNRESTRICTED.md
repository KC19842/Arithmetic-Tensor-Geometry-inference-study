# Exact unrestricted prices for two overlapping labels

These are project derivations under the [V13 contract](MONOMIAL.md) with **binary** shared labels. In particular the modulus and fractional precision are both fixed at 26 bits, and the squared grid energy bound is $M Q^2/(Q^2-1)$ for $M$ target words. Here we allow arbitrary representative tensors with the prescribed local dimensions. The auxiliary alphabet is deliberately smaller than the 16-symbol full panel. A small binary optimality theorem need not survive tensoring with further labels.

Use $\mathcal P$ for the supremum of ordinary spectral values. Every ordinary value is invariant under invertible local maps, nonincreasing under local linear restrictions and additive on tensor products. On shared labels it is given by the [flat diagonal law](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L819-L832). In particular the ordinary price of a matrix on two sites distance $l$ apart is $l\log_2\operatorname{rank}$ by reducing it to a diagonal.

## Main result

Place one bit on $ABC$ and one on $AB$, with three distinct sites. Write $l=|AB|$ and $W=W(ABC)$. The exact target has price $W+l$. For joint numerical and modular errors its minimum ordinary price over all representatives is

$$
\boxed{\min(W,2l).}
$$

Pairing the $AB$ bit removes that edge, attaining $W$. Splitting the common bit as $AB\mid C$ leaves two bits on $AB$, attaining $2l$. Both constructions have energy two, within the common budget of four. The proof of optimality below exhausts the numerical residuals. It covers **unbounded** integer modular lifts by necessary congruence conditions, without enumerating the lifts.

Index the four coordinates at each of $A,B$ by $i=0,1,2,3$, with shared bit $\lfloor i/2\rfloor$. Then
$$
Y_{ijc}=\mathbf1_{\{i=j,\ c=\lfloor i/2\rfloor\}},\qquad
T=QZ=QY+R+Q^2H.
$$
Call the three singleton flattening ranks $a,b,c_0$. Restricting the $A$ or $B$ flattening to columns where the other shared-bit copies agree gives a $4\times4$ identity target. We show below that $a,b\ge2$.

### Case 1. The rank at C is one

The rank-one cut result proved later applies to the cut $AB\mid C$ and gives $\mathcal P(Z)\ge 2l$. Concretely the matrix factor on $AB$ can be rescaled to an integer matrix congruent to the four-dimensional identity modulo two. Its rank is four.

### Case 2. The rank at C is two and at least one other rank is at least three

Assume $a\ge3$, interchanging $A,B$ if necessary. Some covector at $B$ gives two independent $A$ vectors in the two $C$ slices. Otherwise the slice maps $L_0,L_1:B^*\to A$ are pointwise dependent. If one has rank at least two the other is a scalar multiple. To see this, test two inputs with independent images and their sum, and compare any other nonzero image with one independent image. An input in the kernel must map to a multiple of each independent image under the other map, hence to zero. If both have rank one their images must be the same line, by choosing an input outside both kernels. Either alternative contradicts the stated ranks.

Add a second $B$ covector producing an $A$ vector outside the first pair's span. After restricting $B$ to two coordinates, the space of $2\times2$ slices obtained by varying an $A$ covector has dimension at least three. It contains a hyperplane. A hyperplane is specified by one nonzero matrix under the entrywise pairing. After changes of the $B,C$ bases this matrix is diagonal, so the two off-diagonal matrix units lie in the hyperplane. Select these units by two $A$ covectors and swap coordinates at one site. The result is a binary shared label across all three sites. Hence the original price is at least $W$.

### Case 3. The ranks are all two

Both the $A$ and $B$ projections of $T$ onto consistent opposite columns have the form
$$
B+Q^2 H',\qquad B=QI_4+R',\qquad \|R'\|_F\le2.
$$
The positive determinant of $B$ is between $(Q-2)^4$ and $(Q+2)^4$ by singular values and continuity from $QI_4$. This interval lies strictly inside $(0,2Q^4)$. Rank below two of the lifted matrix would force $Q^6$ to divide this determinant by column expansion, which proves $a,b\ge2$ in all cases. When the lifted rank is at most two, expanding in lifted columns instead gives divisibility by $Q^4$. Moreover, if all two-minors of the lift were even, terms with exactly two lifted columns would be divisible by $2Q^4$ by Laplace expansion. Terms with fewer lifted columns are already divisible by $Q^6$. This would contradict the determinant interval. Thus each consistent projection has an odd two-minor.

For either full $4\times8$ flattening to have rank two, all its three-minors in $QY+R$ must vanish modulo $Q^2$. With an odd two-minor, this test can also be implemented by checking just the Schur complement at an invertible two-pivot block modulo $Q^2$. The two tests are implemented separately in [overlap.py](../../../unrestricted/joint/overlap.py).

Because $M=4$, the integral grid energy is at most four. In the 32 cells, either place up to four signed units on distinct cells, or a single signed two. The total count is
$$
\sum_{k=0}^4\binom{32}{k}2^k+64=617153.
$$

| Squared grid energy | Residuals | Pass first flattening test | Pass both |
|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 |
| 1 | 64 | 0 | 0 |
| 2 | 1,984 | 48 | 16 |
| 3 | 39,680 | 192 | 0 |
| 4 | 575,424 | 96 | 0 |

The [sixteen survivors](../../../unrestricted/joint/results/survivors.csv) place one signed unit on an off-diagonal entry of each of the two original $2\times2$ blocks. Each admits an explicit lift, using the same sign and the reversed off-diagonal cell for its modular multiple. Other lifts are still allowed.

For **any** rank-compatible lift choose one row and one column from the location of each unit. The resulting $2\times2\times2$ subtensor has a two-slice matrix pencil whose determinant modulo two is $xy$. Indeed its two odd entries occupy opposite corners in opposite slices, and $Q$ is even. Thus in $a'x^2+b'xy+c'y^2$ the cross coefficient is odd and the discriminant $(b')^2-4a'c'$ is nonzero. Over the complex numbers the pencil has two distinct projective roots. The root matrices are nonzero of rank one, with independent factors on each side, since the determinant is not identically zero. A change of bases therefore gives the common binary diagonal. This restriction implies the lower bound $W$ also for real ordinary values by [spectral comparison and scalar extension](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L619-L634). The selected submatrix is a genuine local restriction to rows and columns, with no test for equality of remote copies. This completes the three cases.

## A rank-one cut with one crossing bit

Consider now **any** product of shared labels where exactly one binary bit crosses a cut $U\mid V$. Let $m,n$ be the numbers of assignments of labels internal to the two sides. Then $M=2mn$. The support of the matrix flattening consists of the rectangles $U_0\times V_0$ and $U_1\times V_1$ with $|U_i|=m$ and $|V_i|=n$. Assume $Z$ has rank one across this cut. We show that the ordinary price cannot be below the price of the product obtained by splitting the crossing bit at that cut.

Write the matrix as $u v^\top$ over the rationals. The supported rows and columns have nonzero factors by decoding. For a nonzero entry the two-adic valuation is at least $-26$. A target one has valuation at most zero. A target zero has valuation at least 26 or strictly negative. Each negative valuation consumes at least one unit of grid energy. These facts follow by centering the residual as in the [valuation argument](MONOMIAL.md).

Choose one column from each $V_i$. Exchange the two names if necessary so the valuation of the column factor in the second exceeds that in the first by $h\ge0$. For every supported row, the two entry valuations differ by $h$. A target one in the second column shows $h\le26$. If $h<26$, every row in $U_0$ has its second entry off target, with valuation below 26, hence strictly negative. The first valuation is then negative too. Every row in $U_1$ also has its first valuation negative. The two columns together cost at least $3m$ grid units. Pair all columns in $V_0,V_1$ by a bijection. If all pairs had $h<26$ this would cost at least $3mn>2mnQ^2/(Q^2-1)$. Some pair therefore has $h=26$.

Fix that pair and its order. In rows $U_0$ the larger valuation is nonnegative on a target zero, hence at least 26, forcing the smaller valuation to be zero. In rows $U_1$ the larger valuation is at most zero and the smaller at least $-26$, forcing the larger to be zero. In rows outside these groups both entries are zero or both are exact modular multiples. Indeed a negative smaller valuation would put the larger in $[0,25]$ on an off-target cell, impossible. Choosing a row from each group now gives a row valuation gap of 26. Applying the same endpoint reasoning to columns gives the analogous conclusions on the other side.

On $U$ scale the factor $u$ by the chosen $V_i$ column factor according to the crossing bit read at **one** of its copies on $U$. This is an invertible local diagonal map even on inconsistent words. The scaled vector is integer-valued and congruent modulo two to the product of the internal labels and the bit shared among its $U$ copies. Perform the analogous scaling on $V$ using the chosen rows. The rescaled product is integral and congruent modulo two to the split product. The [exact congruence case](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2030-L2064) with the [modular-flat existence theorem](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1279-L1288) gives the claimed lower bound. This applies the theorem once to the whole product and requires no assumption that different tensors attain their supremum on the same evaluation.

If at least two independent bits cross, pin every other bit, including all internal bits, to a common value per bit. A uniform random choice keeps a consistent word with probability $4/M$ and an inconsistent one with probability at most $4/M$. The average remaining grid energy is at most $4Q^2/(Q^2-1)<5$. Choose a pinning of energy at most four. Keeping only consistent rows and columns **within each side of the cut** gives a four-dimensional identity target. The determinant argument in Case 3 forces rank at least two, also implied by the [ATG rank bound](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L457-L475). Grouping sites on either side here gives a matrix rank test only. Therefore on any connected binary hypergraph, any rank-one cut identifies a single split whose price lower-bounds that representative.

## A separate unrestricted result for one bit shared at many sites

Let $D=\operatorname{diam}(S)$ and $m_*=\min_{A\sqcup B=S}(W(A)+W(B))$ over nonempty parts. For one shared bit on at least two sites,
$$
\min(D,m_*)\ \le\ \inf_Z\mathcal P(Z)\
\le\ \min(W(S),m_*).
$$
A rank-one cut gives the lower bound $m_*$ as just proved. Without any such cut, the tensor yields a binary wire by local restriction between **any** designated pair of sites. To see this, contract it against one variable covector per site. The resulting polynomial is multihomogeneous of degree one in each site's variables. If every contraction of the other sites leaves matrix rank at most one on the chosen pair, all its two-minors vanish identically over the infinite field. The matrix has rank one over the fraction field of the other variables. Factor it into a polynomial column times polynomial row by removing the polynomial gcd from a nonzero column. Every other column is a rational multiple of that primitive column, and its denominator must divide all entries of the primitive column, hence is a unit. The contraction polynomial thus factors into two polynomials separating the chosen sites. The lowest and highest degrees in each site's variables add under multiplication, so each factor is homogeneous in that site's variables and only one factor can involve them. This is a tensor product across a nontrivial cut, a contradiction. The longest wire now yields $D$.

The upper bound uses the original bit or a reciprocal pair. The bounds coincide whenever $m_*\le D$, including three sites and the V6 direct-label geometry with all consumers spanning less than the source distance. They also coincide on every line since $W(S)=D$. In the plane the saving is always at most $D$. Indeed $W(S)-m_*\le D$ by a joining wire, and $W(S)\le \pi D/2$ by the planar mean-width formula. The remaining gap when $m_*>D$ on a noncollinear set is not resolved here.

## Scope of the counterexample search

The two-overlapping-bit theorem compares all admissible tensors to the best split, including modular completions, auxiliary-variable methods and tensors outside the monomial family. Every legal output from a more elaborate representation must still pass the same proof if evaluated as a tensor of the same shape under this decoder. Arbitrary communication protocols optimizing another objective are a separate matter. We found no violation of the diameter saving bound in these classes. The argument leaves arbitrary higher-dimensional connected tensors unresolved.
