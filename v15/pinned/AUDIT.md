# Audit of V13 and a bound for several local maps

**Verdict.** The V13 proof supports its one-site claim under the stated shape, grid and Frobenius assumptions. I found no step requiring a change to the archived decisions. Its strongest claim for unrestricted representatives relies on a special support structure. A lower bound for an arbitrary map acting on all legs at a single site does not extend automatically to maps acting across sites.

The [extension below](#a-product-of-local-maps) sharpens the geometric constant and permits separate maps at several sites. It establishes exact optimality of a conventional paired construction in a class with up to seven marked 16-symbol labels. The proof uses a joint determinant estimate for local changes of coordinates. A separate [finite proof](#a-finite-proof-for-a-common-set-of-copies) bypasses the information-theoretic argument in a special case.

This is an internal mathematical rederivation and code review. No external review or priority claim is implied. The archived source is [V13 at de8da00](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/de8da008e272f74be6f073e78a0d308b22036dfb/price_feasibility).

## Scope of the V13 proof

Let $Y$ be a product of shared labels on a finite planar site set $S$. Each label has alphabet size 16 and occurs at two or more distinct sites. Write $W(P)$ for the normalized mean width, equal to the length of a segment and to half the hull perimeter of a planar polygon. Let $\Delta=W(S)$ and $w=4\sum_P W(P)$ with multiplicities. I use $H$ for an ordinary spectral price on the **whole plane** and entropy in bits unless otherwise indicated.

The [Euclidean flat law](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L39-L94) fixes the price of the shared labels for every such $H$. The [ordinary sum inequality](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L673-L691) is valid for tensors with common output spaces on $S$. By contrast, the [ATG two-error inequality](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2030-L2064) bounds the **supremum** of ordinary flat prices. An estimate of that supremum cannot in general be applied separately to each ordinary price. Its modular-flat hypothesis is supplied by [the ATG existence theorem](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1279-L1288).

Fix $Q=2^{26}$, $v=1/(Q^2-1)$, $\delta=2^{-30}$. The contract requires
$$
Y=Z+E+G,\quad QZ\text{ integral},\quad G\in Q\mathbb Z
\text{ entrywise},\qquad \|E\|_F^2\le v\|Y\|_F^2 .
$$
Entrywise decoding adds a further requirement in the experiments. The lower bounds below cover the larger class without that requirement. A fixed total squared error of a few grid units would change the problem.

### Subset rank and two independent sets

In [THEOREM.md](../../price_feasibility/THEOREM.md), the rows at the selected site index $D$ assignments. Consistency of all other copies is automatic for $Z=(A\otimes I)Y$. For the error calculation choose the block of one fixed assignment of all remaining labels on which the squared error is at most $vD$. This follows by summing errors on disjoint blocks. This is a **matrix argument only**. Projecting an unstructured tensor onto agreement across separate consumers would need its own price bound.

For $J$ of size $m$ the rank $r(J)$ of the corresponding complete columns dominates the rank of the principal submatrix. Put $L=vD$. For $m>L$ apply the [ATG rank bound](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L457-L475) to the smaller identity at squared relative error $L/m$. Then
$$
m-2r(J)\le L+\frac{\sqrt{L(m-L)}}{26\ln 2}
\le D\left(v+\frac{3}{52(Q-1)}\right)<\delta D .
$$
For $m\le L$ use $r(J)\ge0$. There is a single common block and a common error budget. The argument never charges error $vm$ to an arbitrary subset.

The determinant alternative also checks out. A zero eigenvalue of multiplicity $a$ in $Q(I-E_J)$ contributes at least $a$ to the squared Frobenius norm of $E_J$, by unitary triangularization. A nonzero principal minor of order $p=m-a$ exists by the characteristic polynomial. Its determinant contains a factor $Q^{2\max(0,p-r(J))}$ and has magnitude at most $Q^p(1+\sqrt{L/p})^p$. Taking logs yields the same final constant since $p\le m\le D$ and $p\ge m-L$. This gives a route independent of the ATG rank theorem.

The [matroid union rank formula, Theorem 6.10](https://math.mit.edu/~goemans/18453S17/matroid-intersect-notes.pdf#page=11) gives two disjoint independent sets on a union $C$ of size
$$
M=\min_J(D-|J|+2r(J))\ge (1-\delta)D.
$$
Moving one vector outside the smaller span preserves independence in both parts until their sizes differ by at most one. V13 discards at most one vector. When $\delta D<1$ the original union is full by integrality, hence even. Otherwise the deletion costs at most another $\delta D$. Two independent sets of the same size $h$ need not be bases of the original ambient space. A common projection to dimension $h$ works because the product of two nonzero determinant polynomials cannot vanish identically over the reals.

### Balancing, tags and exact recovery

The potential in V13 has the correct determinant factor for two bases. For a normalized column average $P$, the derivative along $\exp[-t(P-I/h)]$ is $-2\operatorname{tr}(P-I/h)^2$. The second derivative bound follows from a variance over eigenvalues in $[-1,1]$. Hadamard's inequality supplies a finite lower bound. These facts yield approximate isotropy even if a finite minimizer does not exist. Continuity of entropy is used at fixed finite dimension. Normalizing columns with different factors is legitimate for estimating rank. It need not be a local operation on a collection of remote labels.

I checked both routes in [CODING.md](../../price_feasibility/CODING.md).

* In the route through [Devetak and Winter, Theorem 1](https://arxiv.org/pdf/quant-ph/0209029#page=3), a classical prefix at the decoder can be handled by taking the corresponding diagonal block of each measurement effect. Along the correct branch, positive square roots of the successive effects are contractions. Telescoping the difference from the untouched input gives norm loss at most $\sum_i\sqrt{p_i}$, where $p_i$ is the error on the original input with the true prefix. The average failure is at most $2\sum_i\sqrt{\mathbb E p_i}$. No independence between stages is needed.
* In the direct route, the global typical projector gives an eigenvalue ceiling and each conditional projector gives a rank ceiling. The exponent in the error from colliding words is $(H+a)+(s+a)-(S-a)-(H+s-S+4a)=-a$. In the bin normalization step $V^*V\ge T_w$ suffices for $\sqrt{V^*V}\ge\sqrt{T_w}\ge T_w$. The square-root comparison uses operator monotonicity, not commutativity of the tests. The partial isometry is zero on the kernel. The residual failure term in the measurement is required.
* The sum of correct probabilities over distinctly indexed unit columns is at most their span dimension by taking traces against the projection onto the span. Turning *average* success into rank $(1-o(1))M^N$ requires the uniform law on $C^N$. Individual tag coordinates need not be uniform or independent. For nonuniform words use the high-probability subset argument below.

Each V13 tag is a function of symbols present at its encoder. A basis-controlled contraction with an auxiliary wire appends the tag at the selected site without removing the old terminal's symbols. The analysis may use complex vectors and measurements, but the tagged columns before normalization are real, and their real and complex ranks agree. One can take the final row operations over the reals. The costs of tags are spectral wire costs. The measurements provide a dimension estimate and are never invoked as a free executable protocol.

For rank $r'$ among $D'$ columns, independent signs on one copy per label kill every off-diagonal entry of the row-space projection in expectation. Shared permutations applied at every copy of each label act transitively on tuples. The average projection is $(r'/D')I$. On the orthogonal complement of an accumulated span, the trace of a compressed projection is bounded by the number of new dimensions. This gives exact full span after at most $\lceil(D'/r')(\ln D'+1)\rceil$ choices. The stacked matrix has a left inverse. Partition that inverse by summand and apply each part at the selected site. Their sum recovers the target **exactly**. The remaining charge is the ordinary sum inequality on the output support.

Fix the tensor, the chosen basis transformation, and a positive rate slack. Take the block length to infinity, then send the slack and balancing error to zero. No bound on conditioning, convergence speed or finite block length is obtained. These tensor powers prove an inequality on a fixed tensor. They have no assumed correspondence to a sequence of neural queries.

## A product of local maps

This is an additional project derivation. It uses the V13 coding lemma with nonuniform marginal distributions and the Euclidean [copying proposition](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/ew.tex#L47-L58). It replaces the balancing and projection steps by an entropy estimate for a product of changes of coordinates.

**Hypotheses.** Mark at most one occurrence of each shared label. Split the marked indices into bundles, each at one site. On each bundle $i$ apply an arbitrary linear map $A_i$ preserving its shape. Other indices are unchanged, including any unmarked indices colocated with a bundle. Require the resulting $Z$ to obey the global contract. Distinct labels in the same bundle may be mixed arbitrarily. The maps on different bundles act as a tensor product. The physical supports of their labels can overlap in any way.

For a marked occurrence at $o$ on support $P$ define its marginal width $m(P,o)=W(P)-W(P\setminus\{o\})$. Let $m_*$ be the largest of these, or zero with no marks. For each ordinary spectral price,
$$
w-H(Z)\le m_*+\Delta\log_2(D/M)\le m_*+2^{-29}\Delta,
\tag{1}
$$
where $D$ is the number of marked assignments and $M$ is the size of a maximum union of two independent sets defined below. In particular, for at most seven marked labels, the optimum saving is **exactly** $m_*$. This includes a single arbitrary map at one site and many choices of independent maps at several sites. It permits cycles in the supports, provided no label is acted on twice.

**Step 1. A common set of independent columns.** In a matrix reshape place all marked occurrences in the rows and all others in the columns. With consistent copies and one fixed assignment of untouched labels the block is $I_D$ for $Y$ and $A=\bigotimes_i A_i$ for $Z$. The same averaging and subset-rank argument gives a set $C=C_1\sqcup C_2$ of size $M\ge(1-\delta)D$, each part independent in $A$. This reshape is used only for algebra. No wire is moved by a geometric assumption. Write $D_i$ for the bundle dimensions so $D=\prod_iD_i$, and let $p_i$ be the marginal law of coordinate $x_i$ when the full assignment $x$ is uniform on $C$.

**Step 2. Local entropy estimate.** Write $u_{i,x_i}$ for a local column of $A_i$. It is nonzero on the support of $p_i$ by independence of the selected product columns. Choose invertible real maps $T_i$, normalize each $T_i u_{i,x_i}$ to a unit vector $b_{i,x_i}$, and put
$$
\rho_i=\sum_{x_i}p_i(x_i)b_{i,x_i}b_{i,x_i}^*.
$$
For every $\eta>0$ the $T_i$ can be chosen so that the sum of the base-two entropies satisfies
$$
\sum_i S(\rho_i)\ge \log_2(M/2)-\eta .
\tag{2}
$$
Here the joint law on $C$ can be highly correlated.

To prove (2) use natural logarithms for this step only. Form $B_j$ from the normalized product columns in $C_j$ and put $r_j=|C_j|$. Omit any empty part. The potential
$$
F=\sum_j\ln\det(B_j^* B_j)
$$
is finite and at most zero by independence and Hadamard's inequality. For fixed $\varepsilon>0$ let
$$
R_i=(\rho_i+\varepsilon I/D_i)/(1+\varepsilon),\qquad
R=\bigotimes_i R_i,\qquad L=-\ln R .
$$
Replace $T_i$ by $R_i^{-t/2}T_i$, holding the $R_i$ fixed for this step. Before renormalization the change for each part is governed by $\ln\det(B_j^* e^{tL} B_j)$. This is convex in $t$ by diagonalizing $L$ and expanding by Cauchy–Binet as a log of a positive sum of exponentials. The derivative at zero is $\operatorname{tr}(\Pi_j L)$ for the orthogonal projection onto the columns of $B_j$. For an orthonormal basis of that space, scalar Jensen applied to the spectral measure of each vector and then to the basis average gives
$$
\operatorname{tr}(\Pi_j L)
\ge -r_j\ln\!\left(\frac{\operatorname{tr}(\Pi_j R)}{r_j}\right)
\ge r_j\ln r_j
$$
since $R$ is positive with trace one. Thus the unnormalized increase for $t\ge0$ is at least $tM\ln(M/2)$ by convexity of $r\ln r$. The two sets need not have equal sizes.

Renormalization subtracts $\sum_{x\in C}\ln\langle b_x,e^{tL}b_x\rangle$ for $b_x=\bigotimes_i b_{i,x_i}$. Its derivative at zero divided by $M$ is
$$
\sum_i\operatorname{tr}\big(\rho_i(-\ln R_i)\big)
\le\sum_i\big(S_{\rm nat}(\rho_i)+\ln(1+\varepsilon)\big).
$$
This follows eigenvalue by eigenvalue on each positive eigenspace of $\rho_i$. Each log term has second derivative a variance bounded by $\|L\|^2$. Uniformly in the current $T_i$ this norm is at most $\sum_i\ln((1+\varepsilon)D_i/\varepsilon)$. If (2) failed at a fixed positive gap, choose $\varepsilon$ so the total regularization term is smaller than half the gap in nats. Then a sufficiently small fixed $t>0$ would increase $F$ by a uniform positive amount at every step, contradicting its upper bound. This proves (2).

**Step 3. Recover one bundle at a time.** Let $h_i$ be the classical entropy of $p_i$ in bits. Split the symbols of bundle $i$ into groups with identical sets of *other* copies. Apply the [V13 tag argument](../../price_feasibility/CODING.md) to each bundle separately with the law $p_i$ and the normalized states just constructed. Its separate tags have total rate at most $h_i-S(\rho_i)+\eta$ for the bundle, by the chain rule. For any fixed $a>0$, under $p_i^{\otimes N}$ the words of probability at most $2^{-N(h_i-a)}$ have total probability tending to one. Restrict the success sum to those words. The unweighted trace bound therefore gives tagged rank at least
$$
(1-o(1))\,2^{N(h_i-a)}.
$$
This is the needed nonuniform variant. Column normalization on these words and local invertible transformations do not change the rank. Additional words, including those never sampled, cannot decrease it.

Each terminal in $P\setminus\{o\}$ sees every symbol of its group. It can locally append the same tag to its own marked-copy data. This operation preserves price since deleting the extra local tag recovers the input. The hypotheses of the copying proposition now hold on those terminals. Appending the tag at $o$ costs at most $m(P,o)$ times its log alphabet size. Drop the spare terminal tags and retain the one at $o$. The bound uses consistency guaranteed by the tensor product on the unmarked copies. No equality projection is made on arbitrary data.

For bundle $i$ apply the signed-permutation span argument above to $D_i^N$ columns. In the large block limit the ordinary sum cost per copy is at most $\Delta(\log_2 D_i-h_i+a)$. The tensor for each bundle is an independent tensor factor, even if sites coincide. Work with a fixed $H$ and add these inequalities using multiplicativity of its exponentiated value. Restore all untouched labels. For $s$ nonempty bundles,
$$
w-H(Z)\le m_*\left(\sum_i h_i-\log_2 M+1+(s+1)\eta\right)
               +\Delta\left(\log_2 D-\sum_i h_i+sa\right).
$$
Use $\log_2 M\le\sum_i h_i\le\log_2 D$ and $0\le m_*\le\Delta$. Taking $a,\eta$ to zero gives (1), since $-\log_2(1-\delta)\le2\delta$. The argument is trivial with no marks.

**Sharp cases.** If $\delta D<1$, integrality forces $M=D$. At a mark realizing $m_*$, use the V13 reciprocal matrix on each of eight disjoint pairs. Each block after factoring out the marked site retains a shared binary diagonal on the other sites up to an invertible local scaling. The eight blocks occupy disjoint alphabets at every site of $P$. Their direct sum has price $3W(P)+W(P\setminus\{o\})$, saving exactly $m_*$. The squared relative error is $1/(2Q^2)$, every entry decodes correctly and all unchosen bundles are identity maps. This proves optimality whenever $M=D$ is guaranteed for all competitors, in particular when $D\le16^7$. For larger $D$, the possible improvement within the class is at most $2^{-29}\Delta$. The same conclusion holds if one optimizes over admissible choices of marks using the corresponding largest achievable marginal width.

The theorem leaves unrestricted joint maps on separated sites and tensors with off-consistency entries open. Even an unrestricted tensor on two disconnected pair edges can couple the two rows at their separate centers. A rank calculation on the reshaped matrix does not supply the factorization assumed here.

## A finite proof for a common set of copies

Suppose a single bundle contains all labels with **the same** other terminal set $I$, and the subset rank test guarantees $M=D$. The two independent sets partition all the words. Give each word the bit identifying its set. Every terminal of $I$ holds the complete word. Locally record that bit, append it to the bundle site $o$ by the copying proposition, and delete the spare copies. The tagged columns of the source map are now independent. Indeed the two classes live in distinct tag coordinates, and inside each class independence was proved by matroid union. A single left inverse at $o$ recovers every word. The only price charge is $W(I\cup\{o\})-W(I)$. This gives exact paired optimality without column balancing, entropy estimates or a distributed source code. For a singleton $I$ the tag is an ordinary two-site wire. For larger $I$ the copying proposition itself uses asymptotic spectral arguments.

For heterogeneous supports whose other terminal sets have a nonempty intersection, the same proof pays the marginal cost for that intersection. It may be larger than the best individual marginal. If no terminal sees all coordinates, the color of an independent set may be a genuinely global function. Treating it as a locally available bit would skip the main distributed issue. The [V13 tag tests](../../price_feasibility/results/tags.csv) illustrate a setting in which one locally computed bit in one copy cannot recover the full rank.

## Checks on the scoring and challenge claims

The review included [CHECKS.md](../../price_feasibility/CHECKS.md), [CHALLENGE.md](../../price_feasibility/CHALLENGE.md) and [prices13.py](../../price_feasibility/prices13.py) together with the imported width, panel and rounding formulas.

| Item | Audit finding |
|---|---|
| Coordinates | The radii in $1/16$ coordinates are converted using lower floors and upper ceilings. For every archived plan the outer warps are present and the shared site lies inside the hull. The global-to-outer distance is the diameter. This shortcut is specific to those layouts. |
| Excess cost | The chosen center is the global point. The staged origin contributes $3/4$ and every warp contributes its full distance from the global point. Subtracting the lower width endpoint gives an upper bound. Since $\alpha<2^{-23}$ and $h_2(2^{-23})<25\cdot2^{-23}$, the signs of both entropy relaxations in the code are conservative. |
| Achieved cost | The code uses the best source or prefill label among its stated candidates. It computes $W(P)-W(P\setminus\{o\})$ because the other copies are collinear. The paired witness and the lower certificate serve different roles. |
| Ranking | The median is monotone in all components. For a median multiplied by a signed hardware difference the code chooses the smaller or larger endpoint product as appropriate. Identical histograms are ties by an actual relabeling of the same optimization problem. The tie conclusion assumes the same deterministic rounding rule. Bounding each rounded value by half a millionth of slack also encloses the unrounded comparisons. |
| Coefficient cap | For the challenge, there is exactly one target one per source row and all labels meet the source. With correct rounding and magnitudes strictly below $Q-1/2$ a target zero cannot wrap. Divide each row by the rounded nonzero integer in the target position. This preserves the ordinary price and cannot increase the numerical error. The numerical lower bound needs no grid after division. At an endpoint the convention for ties matters, and the same row argument need not work for a general hypergraph. |

The two-label example's first placement is a matrix. If its rank were at most 127, its scaled determinant lower bound would exceed its norm upper bound, forcing a contradiction. Its minimum price follows from rank 128. The second placement needs only a feasible construction to certify the reversal. Using the full price theorem to state an exact minimum there is a stronger claim with additional dependencies.

For an independent sign check, replace each $r_h=\sqrt{1+(h/16)^2}$ by
$$
2^{-68}\left\lfloor\sqrt{(256+h^2)\,2^{128}}\right\rfloor.
$$
Each replacement loses less than $2^{-68}$. In the [challenge difference](../../price_feasibility/CHALLENGE.md) and its one-site shift the sum of absolute coefficients is below 200,000, so even their worst combined truncation is below $7\cdot10^{-16}$. I obtained zero switches in 21 one-label comparisons and two in 91 two-label comparisons. The latter compare numerator pairs $(4,4)$ against $(3,5)$ and $(6,6)$ against $(5,7)$. On the 592,961 admissible endpoint histograms I recovered the 24 [archived positives](../../price_feasibility/results/challenge.csv), with counts 1, 5, 7, 5 and 6 for 21 through 25 copies. The smallest absolute exact gap exceeds 0.00251 and the smallest shifted gap exceeds 0.00522. The [stand-alone V13 verifier](../../price_feasibility/crosscheck.py) uses a different precision and loop order.

Recounting [the archived sign strings and candidate lists](../../price_feasibility/results/pairs.csv) gives 6,653 open price signs and 4,823 open combined signs, with 377 and 196 open winners. These are bounds on what the old proof resolved. They are not observed performance differences. The unrestricted claim in the challenge rests on a lower bound for **every rival**, including the unrestricted star at $\mathrm{g64}$, and a feasible upper bound for $\mathrm{g256}$. The latter's exact unrestricted optimum is unnecessary. Only the positives and two controls were tested ten ways. The smaller example and the histogram search have separate minimality domains.

## Relation to earlier work

* The [Euclidean flat law](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/ew.tex#L161-L166) supplies the price language and the precise marginal cost of adding a common label. The [ATG manuscript](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L457-L475) supplies arithmetic rank constraints. Neither citation alone implements a physical channel.
* The [matroid union formula](https://math.mit.edu/~goemans/18453S17/matroid-intersect-notes.pdf#page=11) accounts for the two independent sets. V13's balancing belongs to the theory of [radial isotropic position](https://arxiv.org/abs/2005.04918). In the projected space the half-sum of the two basis indicators lies in the basis polytope. Membership alone can be on its boundary, so an exact finite optimum cannot be assumed from a relative-interior criterion.
* [Bürgisser, Franks, Garg, Oliveira, Walter and Wigderson](https://arxiv.org/abs/1804.04739) develop approximate tensor scaling and moment-polytope algorithms. These give a broader invariant-theoretic context for normalization by local changes of coordinates. The log-volume argument here only needs a sum of marginal entropies and constructs no polynomial-time algorithm at the trace dimensions.
* [Devetak and Winter](https://arxiv.org/abs/quant-ph/0209029) give the single-source conditional rate. Repeated conditional decoding plus a trace estimate yields the rank step. [Christandl, Vrana and Zuiddam](https://arxiv.org/abs/1709.07851) connect quantum entropies to spectral points. In V13 the entropy bounds a dimension and is not identified with an ordinary flat price.
* [Harvey, Karger and Murota](https://people.csail.mit.edu/karger/Papers/detnetcode.pdf) use matrix completion to construct multicast codes. That work treats a network with explicit communication constraints. The tag proof instead buys spectral resources and takes a block limit. Neither argument transfers a finite communication advantage to the other model.

The individual ingredients have substantial precedent. The direct uses of matroid partition, scaling, source coding and ordinary spectral rules should be credited as such. The derivation of the combined estimate here is a project argument. This focused search did not establish priority or a theorem identifying the optimum over unrestricted hypergraphs.

## Questions for independent review

1. Can the discarded fraction be eliminated for the full $Q=2^{26}$ lattice, even when $D$ is very large?
2. Is there a finite, purely algebraic replacement for the distributed step when no terminal knows the tuple of marks?
3. Can the entropy estimate survive two maps acting on different copies of the same label? The product-column factorization in Step 1 then generally fails.
4. What is the least price of enforcing partial consistency for a given support pattern without assuming a common label in advance?
