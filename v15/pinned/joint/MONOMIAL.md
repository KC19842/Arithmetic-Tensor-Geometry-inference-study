# Pairing is optimal in a class with arbitrary auxiliary bits

This project derivation compares ordinary geometric prices under the V13 dyadic contract, including exact cell decoding. It covers every pattern of sharing, including cycles and multiple sources, within a specified class of representatives. It makes no efficiency or priority claim.

## Model and result

Use $Q=2^{26}$. Let $Y$ be a product of shared labels at finitely many distinct Euclidean sites. Each label has a power-of-two alphabet. Write each as separate bits with the same support. Let $m$ count the bits, $M=2^m=\|Y\|_F^2$, and $P_i$ be the sites reading bit $i$. Shared labels are nonempty and may be singletons. Write $W$ for normalized mean width. Each binary shared label costs $W(P_i)$ by the [flat diagonal law](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L819-L832). Thus $w=\sum_i W(P_i)$.

We minimize the ordinary spectral price $\mathcal P(Z)$. Require the same local index sets and

$$
Z=Y+R/Q+QH,\qquad R,H\text{ integral},\qquad
\|R\|_F^2\le M Q^2/(Q^2-1).
$$

Nearest-integer rounding and reduction modulo $Q$ must recover every entry. Take $R$ to be the centered residual from this decoding. Its norm cannot increase and $|R_x|\le Q/2$. Either convention at ties is allowed if decoding succeeds. The lower bound uses support inclusion, so it does require decoding or an equivalent hypothesis.

The class consists of **any product of shared labels of the prescribed local dimensions, followed by invertible monomial maps at the sites**. A monomial map permutes the site's entire joint alphabet and scales each basis vector by a nonzero number. The permutation may be nonlinear in the local bits. The scaling factors need not be rational, though the final tensor must lie on the grid. The new sharing pattern, number of auxiliary variables and alphabets are free. Each new alphabet divides a power-of-two local dimension, so can again be written as bits. This class includes changes in how different labels are grouped across sites. General linear combinations of basis vectors and arbitrary weights on the new support lie outside the argument.

Define the best gain from splitting one bit as
$$
g=\max\left(\{0\}\cup
\left\{ W(P_i)-W(A)-W(B) : P_i=A\sqcup B,\ A,B\ne\varnothing\right\}\right).
$$

The optimum in this class is **$w-g$**. With a common magnitude cap $1\le C<Q$ the optimum is **$w$**. A cap $C\ge Q$ suffices to attain $w-g$. If $g>0$ this gives the sharp threshold for improvement within the class. Also $g\le\operatorname{diam}(S)$ because joining two shared bits by a wire from any $a\in A$ to $b\in B$ and enforcing equality locally makes the original bit. For a 16-symbol label splitting one bit is exactly eight reciprocal pairs. Optimize over **every** bipartition, including consumer-side splits.

### 1. A valuation bound forbids two additional bits

Write $C_0=\operatorname{supp}Y$, $C_1=\operatorname{supp}Z$ and $N=|C_1|$. Decoding implies $C_0\subseteq C_1$. Both supports are products of independent bits up to local relabeling. Their uniform words induce the **same uniform marginal** on each site's local alphabet. Each nonzero $Z_x$ is a product of local nonzero scale factors depending only on the local index. It follows by counting the multiplicity of every factor that
$$
\left(\prod_{x\in C_0}Z_x\right)^N =
\left(\prod_{x\in C_1}Z_x\right)^M.
$$
This is an identity of nonzero rationals even when the individual local factors are irrational or complex. Take the two-adic valuation on both sides. The average valuation on $C_0$ equals that on $C_1$, and if $N>M$ also equals that on $C_1\setminus C_0$.

On $C_0$ every valuation is at most zero. Indeed, when $R_x=0$ the entry is an odd integer. Otherwise the nonzero residual has valuation below 26 and the whole entry has valuation in $[-26,-1]$. On the additional words, an exact multiple of $Q$ has valuation at least 26 and all other entries have valuation at least $-26$. If $e$ additional words have nonzero residual, their total valuation together with all other additional words is at least $26(N-M-2e)$. Consequently
$$
N-M\le 2e\le 2\|R\|_F^2\le 2M Q^2/(Q^2-1).
$$
Both support sizes are powers of two, so $N=M$ or $N=2M$.

If $N=2M$, the error costs at least $M/2$ squared grid units. If the cap is below $Q$, every additional word has nonzero residual. Their average valuation is at most $-1$. At most $M/(Q^2-1)$ original words can then have nonzero residual. Their side's average is at least $-26/(Q^2-1)>-1$, a contradiction. This is where the magnitude cap enters.

### 2. Projected support sizes identify a single split

For any set of sites $U$, let $h_j(U)=\log_2|\pi_U C_j|$ for $j=0,1$. Because the labels are independent, this is the number of bits whose supports meet $U$. In particular it is integral. If $N=M$ the supports coincide and all projected counts agree. The cut computation in Step 3 then gives equality of prices.

Suppose $N=2M$. Each projection of a uniform word is uniform. The fraction of the full projected words covered by the smaller code is at least one half by counting their equally sized fibers. Thus $d(U)=h_1(U)-h_0(U)$ belongs to $\{0,1\}$. The value 1 persists at supersets. In fact when coverage is half, membership in $C_0$ is already determined by the projection to $U$, and any finer projection also has half coverage.

Read each original bit $i$ as a function of the local index at any site of $P_i$. On $C_0$ these readings agree at every copy. If all of them agreed throughout $C_1$ we would have $C_1\subseteq C_0$, because consistency is the full definition of the original support. Choose one bit where there is disagreement. Split $P_i=A\sqcup B$ into one class of identical functions on $C_1$ and its nonempty complement. Any sites $a\in A,b\in B$ disagree somewhere. The two-site projected support grows strictly. Hence
$$
d(U)=1\quad\text{whenever } U\cap A\ne\varnothing
                    \text{ and } U\cap B\ne\varnothing.
$$
This use of projections is a count of words. We never apply a consistency projection to a tensor as a free local map.

### 3. Integrate a pointwise cut comparison

The number of bits crossing the cut $U,\bar U$ in support $j$ is
$$
h_j(U)+h_j(\bar U)-h_j(S).
$$
The original count minus the enlarged count is therefore $1-d(U)-d(\bar U)$. If one instead splits the chosen original bit into independent bits on $A,B$, the reduction in the same count is
$$
1-\mathbf 1_{\{U\text{ meets both parts}\}}-
   \mathbf 1_{\{\bar U\text{ meets both parts}\}} .
$$
Step 2 shows that the latter dominates the former for **every** cut. Individual reductions can be negative.

For a direction vector $G$, integrate over thresholds of the scalar projection onto $G$. A bit crosses thresholds for a total length equal to its projected range. Averaging over standard Gaussian $G$ and multiplying by $\sqrt{2\pi}/2$ gives $W$ by symmetry and the flat diagonal law. The price comparison follows because each product has the same ordinary value at all flat evaluations, and the local monomial maps are invertible. This identity between price and integrated cut counts is used only for products of shared labels.

### 4. Attainment

If $g=0$ use $Y$. Otherwise replace the selected bit by independent shared bits $a,b$ on $A,B$, weighting the block by $Q^{a-b}$. These weights are local scalings at one site per part. On matching bits the coefficient is one. Among the $M$ additional words half are $Q$ and half are $1/Q$. This meets the grid and norm, costs $M/2$ squared grid units, and decodes exactly. The ordinary price is $w-g$.

## Limits

The result is conditional on the representative belonging to the stated family, with both support and coefficient restrictions. It gives no general lower bound on arbitrary tensors. A direct sum of unrelated paired blocks of different lengths may fail uniformity or scale factorization across the whole tensor. A simple warning is the rank-one two-by-two block
$$
\begin{pmatrix}1+1/Q & Q-1/Q\\1/Q&1-1/Q\end{pmatrix}.
$$
It costs four grid units. Appending two unmodified singleton blocks gives an admissible rank-three representative for the four-symbol two-site identity under cap $Q-1/Q$. This support has size six and lies outside the class. No contradiction arises.

[Support checks](../../../unrestricted/joint/results/supports.csv) enumerate incidence possibilities and verify each admissible split on every discrete cut. [Local relabelings](../../../unrestricted/joint/results/permutations.csv) independently test actual inclusions for the smallest cases. These tests are diagnostics for the proof.
