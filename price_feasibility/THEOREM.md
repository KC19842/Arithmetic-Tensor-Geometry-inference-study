# How much price can one site save?

This project argument links a matrix rank obstruction to an ordinary geometric price. It uses a result on data compression as a dimension estimate. It has computational checks and no external proof review. The [ATG manuscript](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L424-L440) gives the starting rank bound. The passage to price below is an additional derivation.

## Claim

Let $Y$ be a product of 16-symbol shared labels on a finite planar set $S$. Let $w=\sum_i4W(P_i)$, where $W$ is half the convex hull perimeter, with segment length for two points. Take $Q=2^{26}$, $v=1/(Q^2-1)$, and suppose

$$
Y=Z+E+G,\qquad QZ\text{ integral},\qquad G\in Q\mathbb Z
\ \text{entrywise},\qquad
\|E\|_F^2\le v\|Y\|_F^2.
$$

Allow **any** linear map at a single site $o$, acting jointly on all its indices and keeping their output shape. Thus $Z=(A_o\otimes I)Y$. The choice of site can depend on the candidate. Write $d$ for the diameter of $S$ and $\Delta=W(S)$. For every ordinary value $H$ on the plane, and hence for their supremum $\mathcal P$,

$$
\boxed{H(Z)\ \ge\ w-d-2^{-28}\Delta.}
$$

The $d$ term can be replaced by the largest distance from $o$ to the nearest other copy of any incident label. For numerical error alone, $H(Z)\ge w-2v\Delta$. For modular error alone the lower bound is $w$. None of the lower bounds needs an entrywise decoder.

**Important unrestricted case.** If all labels are two-site edges sharing a center, group the indices at the center as rows and all remaining indices as columns. Each column assignment occurs once. In these coordinates $Y=I_D$, so every tensor of the prescribed shape is obtained by a map at the center. The bound then covers arbitrary representatives. This applies to `g64` on the [new challenge](CHALLENGE.md). For a label with two consumers, a map at the source must leave those copies consistent. The same unrestricted conclusion does not follow in general.

## Ordinary rules used

Every ordinary planar value is additive on tensor products, nonincreasing under local linear maps and values a shared label on $P$ at $W(P)\log_2 N$ for alphabet size $N$. A sum of $k$ tensors at sites in $S$ has value at most the largest summand value plus $\Delta\log_2 k$. See the [Euclidean price result](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L10-L53) and [ordinary sum rule](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L592-L638). We use these rules over the reals. The dimension argument below may use complex matrices to prove rank bounds on real matrices since extending the scalar field preserves matrix rank.

We can omit labels internal to the other sites by additivity and restore their prices at the end. Let $D=16^n$ for $n\ge1$ incident labels. Write their product as
$$
Y_o=\sum_{x\in\Omega}e_x\otimes e_{\operatorname{copies}(x)},
\qquad |\Omega|=D.
$$
The other sites record every component of $x$ at least once. The transformed tensor replaces $e_x$ by the column $a_x=A e_x$. Restrict the global error decomposition to consistent assignments on the opposite side and one fixed internal assignment. Averaging over the latter gives a block $I_D=A+E_0+G_0$ with $\|E_0\|_F^2\le vD$. The arithmetic conditions survive restriction. An unused site can only multiply the tensor by a scalar, which is nonzero under the given tolerance and leaves its value unchanged.

## 1. The rank of every subset matters

Put $\delta=2^{-30}$. For each set of column indices $J$ of size $m$ let $r(J)$ be their rank. We claim

$$
2r(J)\ge m-\delta D.
\tag{1}
$$

Take the principal submatrix on $J$ and put $L=vD$. When $m\le L$ the result is immediate. Otherwise apply the [ATG rank theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L424-L440) to the identity of size $m$ with squared relative error $L/m$. Its submatrix rank is at most $r(J)$. Using $\ln(1+t)\le t$ gives
$$
2r(J)\ge m-L-\frac{\sqrt{L(m-L)}}{26\ln2}
\ge m-D\left(v+\frac{\sqrt v}{26\ln2}\right).
$$
The parenthesis is below $2^{-30}$ by $\sqrt v<1/(Q-1)$ and $\ln2>2/3$. The same global budget is used on **every** subset. There is no assumption of equal error per column.

**Independent determinant argument.** On that same principal block set $B=Q(I_m-E_J)$, an integer matrix congruent to $QA_{J,J}$ modulo $Q^2$. If zero has algebraic multiplicity $a$, triangularization gives $a\le L$. The characteristic coefficient of degree $a$ is a nonzero signed sum of principal minors of size $p=m-a$. Choose one nonzero such determinant. At least $p-r(J)$ columns in its multilinear expansion must come from multiples of $Q^2$. Its absolute value is therefore at least $Q^{2(p-r(J))}$. The Frobenius bound on this submatrix and the arithmetic-geometric mean for singular values give an upper bound $Q^p(1+\sqrt{L/p})^p$. Taking logarithms and using $p\ge m-L$ proves (1) with the same final constant. This gives a conventional way to obtain the rank input.

## 2. Cover almost all columns by two bases

The [matroid union theorem, Theorem 6.10](https://math.mit.edu/~goemans/18453S17/matroid-intersect-notes.pdf#page=11) applied twice to the column matroid gives the maximum total cardinality of two disjoint independent sets as
$$
\min_{J\subseteq\Omega}(D-|J|+2r(J))\ge (1-\delta)D.
$$

Balance their sizes by moving an element from the larger to the smaller whenever the size difference exceeds one. An element outside the smaller span exists by independence. At worst discard one column. If $\delta D<1$, integrality already gives full coverage and $D$ is even. Otherwise the extra loss is at most $\delta D$. We obtain a subset $C$ of size $M=2h\ge(1-2\delta)D$ with two independent halves of size $h$. Project the source to dimension $h$ so both halves are bases. Such a real linear map exists because the product of their two projected determinants is a nonzero polynomial in the map entries.

## 3. Balance the projected columns

Call the projected vectors $u_x$. For any desired accuracy there is a common invertible transformation after which the equally weighted, individually normalized columns have average density matrix arbitrarily close to $I_h/h$. Here is a direct proof.

Minimize approximately over invertible $T$ the expression
$$
f(T)=\frac{1}{2h}\sum_{x\in C}\ln\|Tu_x\|^2
       -\frac1h\ln|\det T|^2 .
$$
Applying Hadamard's inequality to each basis bounds it below by a finite constant. Write $b_x=Tu_x/\|Tu_x\|$, $P=M^{-1}\sum_x b_x b_x^*$ and $X=P-I_h/h$. For $T(t)=\exp(-tX)T$ the derivative at zero is $-2\operatorname{tr}X^2$. The second derivative is at most 4 for every $t$. Indeed in an eigenbasis of $X$ each log squared norm has second derivative four times a variance of eigenvalues in $[-1,1]$, and the determinant term is affine. Thus at $t=\operatorname{tr}(X^2)/2$ the decrease is at least $(\operatorname{tr}X^2)^2/2$. Along any minimizing sequence $P$ therefore tends to $I_h/h$. By continuity its base-two entropy tends to $\log_2 h$.

Column normalization is used only to estimate dimension. Multiplication of nonzero columns by scalars preserves their rank. No operation requiring a remote joint assignment is charged as a local map.

## 4. Add at most one bit of two-site wires per copy

Choose one other occurrence for each incident label. Group the chosen symbols at their respective sites as $X_1,\ldots,X_\ell$. Their tuple determines $x$. Let $x$ be uniform on $C$ and let $B$ denote the unit vector state $b_x$ at the source. Its conditional states given $x$ are pure. With base-two entropy,
$$
\sum_i H(X_i\mid B,X_1,\ldots,X_{i-1})
=H(x\mid B)=\log_2 M-S(P)\ \longrightarrow\ 1 .
$$
Here $S(P)=-\operatorname{tr}(P\log_2 P)$. This use of $H(\cdot\mid\cdot)$ denotes conditional entropy, distinct from the ordinary geometric value.

The [coding lemma](CODING.md) supplies functions of the individual $X_i^N$ taking at most $2^{N R_i}$ values each, with total rate as close to one from above as desired. Attaching these classical tags at the source makes the columns indexed by $C^N$ span at least $(1-o(1))M^N$ dimensions. The lemma includes the joint decoding and rank arguments. It uses [Devetak and Winter, Theorem 1](https://arxiv.org/pdf/quant-ph/0209029#page=3) and gives a second derivation.

To implement a tag **as a tensor restriction**, add a wire of that alphabet size from the chosen terminal to $o$. The terminal keeps its old output, contracting the wire against the basis functional indexed by its tag. The source retains its wire leg. Invalid or unused words can be assigned arbitrary tags. The original real columns with the tags have at least the stated rank, since projection and transformation at the source cannot increase rank. Added price per tensor copy is at most $d\sum_i R_i$. The measurement in the coding argument is only a dimension certificate. There is no measurement in this tensor restriction or inference algorithm.

## 5. Turn a dimension estimate into an exact restriction

For a tensor of the above column form with $D'$ assignments and source rank $r'$, we can recover the full sharing tensor as a sum of at most
$$
K=\left\lceil(D'/r')(\ln D'+1)\right\rceil
$$
local restrictions. Take the projection onto its row space in assignment coordinates. At the other terminals apply the same random permutation of a label's symbols at every copy, independently across labels. Also apply independent random signs on the symbols of one copy of each label. These changes are local and preserve consistency. Averaging conjugates of the projection first kills off-diagonal entries and then makes the diagonal constant $r'/D'$.

If the already spanned space has codimension $c$, the expected trace of the new projection on its orthogonal complement is $cr'/D'$. This trace is bounded by the dimension gained since projection eigenvalues are at most one. A choice gains at least that much. After $K$ steps the remaining codimension is at most $D'\exp(-Kr'/D')<1$, hence zero. The stacked rows now have a left inverse in assignment coordinates. A linear map on each summand's source leg, followed by summation, produces **exactly** the full identity on all assignments.

Apply this with $D'=D^N$, $r'\ge(1-o(1))M^N$. The sum rule costs at most $\Delta\log_2 K$. After dividing by $N$ and taking limits its extra charge is at most $\Delta\log_2(D/M)$. First keep the balancing and coding slacks fixed, then let them go to zero. This proves
$$
w-H(Z)\le d+\Delta\log_2(D/M)
\le d+4\delta\Delta .
$$
The last inequality follows from $-\log_2(1-t)\le2t$ at $0\le t\le1/4$. The tensor powers in this argument prove an inequality about a fixed formal tensor. No repeated neural invocation is identified with a tensor power.

## Comparisons without the coding argument

Step 5 alone, applied to powers of the full matrix, bounds loss by $\Delta\log_2(D/\operatorname{rank}A)$. Formula (1) thus gives at most $\Delta(1+4\delta)$. This is the weaker `rank_only` control. It leaves 20 price comparisons open in the earlier panels. For numerical error alone, the kernel of $A$ has dimension at most $vD$ because $I_D-A$ acts as the identity there. This gives loss at most $2v\Delta$. For modular error alone $A$ is congruent to the identity modulo two, so is invertible. The unrestricted modular assertion also follows from the [shared-label theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1891-L1909).

These are statements about spectral price. The asymptotic proof supplies no claim about finite circuit size, register use, compiler decisions or speed.
