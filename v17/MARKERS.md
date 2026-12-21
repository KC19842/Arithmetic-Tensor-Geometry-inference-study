# A uniform bound from two additive polynomials

**Result for review.** In the [common-reader model](PROOF.md#statement-and-assumptions), put the common reader at $A=(0,0)$ and all other sites in the closed triangle with vertices $A,L=(1,-y),R=(1,y)$. Assume both extremes occur. For $y=7/16$ this argument proves
$$
 \mathcal P(Z)\ \ge\ w-1.509689625389694\,\Delta
$$
under the cited ATG hypotheses, with **every admissible numerical residual and every integral lift**. Here $\Delta=\sqrt{1+y^2}+y$. This bound is close to the required group 354 threshold of about 1.505036494. It does not suffice for that decision or for the universal three-halves question.

[Profiles](results/marker_profiles.csv) · [All geometries](results/marker_shapes.csv) · [Rational certification](markers.py) · [Independent checks](marker_check.py)

## 1. Three choices per row

Use $T=QY+E+Q^2J$, $Q=2^{26}$, and $\epsilon=1/(Q^2-1)$ as in the [two-block proof](PROOF.md). The row fractions $p_0,p_1,p_2$ count usable rows with respectively zero, one or two wrong columns carrying nonzero numerical error. Usable means $|E_y|<Q$ on the correct column, here denoted $y$ when no confusion with the height is possible. Charge discarded rows three units. The energy bound implies
$$
 p_1+2p_2+3(1-p_0-p_1-p_2)\le 1+\epsilon .
$$
The two-block proof could ignore all rows with two errors. Here we recover those rows at the cost of one more possible action at a single reader.

Choose an injective integer code $e_s$ for each remote local word, in disjoint finite nonnegative exponent ranges for distinct sites. For an arbitrary remote column $x$, including inconsistent copies, set
$$
 g_0(x)=1,\qquad g_j(x)=\sum_s t^{j e_s(x_s)}\quad(j=1,2).
$$
Each nonconstant choice marks **one** reader in each summand. Modulo two, $g_1$ is injective as a polynomial and $g_2=g_1^2$. Over the integers $g_2$ may differ from $g_1^2$.

* On a clean row the multiplier is $1$.
* With one bad column $v$ use $g_1(x)-g_1(v)$.
* With two bad columns $v,w'$ use the determinant with rows $(1,g_1,g_2)$ at $v,w',x$, in that order.

The last determinant vanishes exactly over the integers at either bad column by equality of rows. At the target its reduction modulo two is a Vandermonde determinant. All three $g_1$ polynomials are distinct, so their pairwise differences have nonzero product in $\mathbb F_2[t]$. Substituting $g_2$ for $g_1^2$ in a factored scalar polynomial without recomputing its cofactors would only give a zero modulo two. That is insufficient before division by a power of two. The [checker](marker_check.py) includes this failed variant.

For a row of class $d$ the multiplier is a linear combination of $g_j$ for $0\le j\le d$. The common reader supplies the coefficients and divides by the two-part of $Q+E_y$, which is at most $Q$. The resulting polynomial tensor has integral coefficients. Every wrong entry has even coefficients and every kept target has a nonzero polynomial modulo two. This is the [same valuation and coefficient extraction](PROOF.md#proof-of-1) as before. No remote reader needs to know a bad column, the correct assignment or a class.

## 2. An auxiliary tensor for all marked terms

Take $n$ formal copies and restrict at $A$ to a rational type $q=(q_0,q_1,q_2)$ of retained row classes, with integral counts $nq_i$. For a position assigned marker $j$, the auxiliary tensor has symbol $j$ at $A$. If $j=0$ all remotes have zero. Otherwise exactly one remote has $j$, the rest zero, and we sum over the choice of that remote with coefficient one.

In the product of these auxiliary tensors keep at $A$ only marker strings $a$ with at most $nq_2$ symbols 2 and at most $n(q_1+q_2)$ nonzero symbols. This condition is independent of the input row. It says that $a$ is dominated coordinatewise by *some* arrangement of the type $q$. Call the resulting tensor $U_q$. Locally $A$ tests the actual row type, uses the coefficients above, and disallows markers exceeding the row class at each position. Site $s$ multiplies by $t^{j e_s(x_s)}$ where its marker is nonzero. Contracting $U_q$ thus implements the full polynomial filter at any fixed evaluation of $t$.

Interpolation uses one common grid of size $O(n)$ because the one-copy degrees are finite. The row-dependent coefficient at the sum of the least odd degrees is selected at $A$. Local maps and the ordinary sum rule charge $H(U_q)+O(\Delta\log n)$ beyond $nH(Z)$ at each fixed ordinary evaluation $H$. The extracted tensor is integral and congruent to the partial target. Only the auxiliary tensor will be moved in the next step. The data tensor and the geometry used in the lower bound stay fixed.

## 3. Reducing the price of the auxiliary tensor to three points

Use [ATG joint convexity, lines 694–706](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L694-L706). Hold all indices but one fixed and express the remaining point as a convex combination of the three vertices, using two segments if needed. Its evaluation is at most the largest evaluation for the three vertex placements. Repeat for each original remote index. The two extreme sites need not move. Indices meeting at a vertex are grouped under the ordinary rules.

At each resulting placement, the auxiliary tensor is a local image of the same construction with just two remote sites $L,R$. To see this, first merge the markers at each vertex. Expand a nonzero symbol at $L$ or $R$ into a sum over the original readers assigned there, one marked reader at a time. At $A$, if a symbol has gone to $L$ or $R$, copy that symbol to the original common leg and put zeros on all extra legs there. At a position with no outgoing symbol, choose either all zeros or a nonzero symbol on the common leg and on one co-located remote leg. Reimpose the two count caps on the original common leg. Erasing those latter choices could only have decreased the counts. Each original term arises exactly once. This treats the extra point $(12,0)/16$ as well as the interior points of the vertical line. [Enumeration](results/marker_regroup.csv) checks the reconstruction on small placements.

## 4. Three wires and a weighted count

On just the vertices, group auxiliary terms by the three empirical symbol distributions $u,v,w'$ at $A,L,R$. Their number of possible triples is at most $(n+1)^9$. Prepare each summand at a point $O=(o,0)$, then send its three basis indices along ordinary wires. Concretely, contract the product of three diagonals between $O$ and the vertices with the coefficient array at $O$. Only the respective type classes are needed on the wires. Write
$$
 a=o/\Delta,\qquad r=\sqrt{(1-o)^2+y^2}/\Delta,\qquad 0\le o\le1.
$$
By the [ATG wire rule](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L637-L669), a type class of distribution $u$ needs at most $n\mathsf h(u)$ bits at its wire length. Hence the charge divided by $n\Delta$ for one summand is at most
$$
 a\mathsf h(u)+r(\mathsf h(v)+\mathsf h(w')).
$$
Choose positive decreasing probability triples $P,B$. Use $\mathsf h(u)\le-\sum u_j\log_2P_j$ and the corresponding inequalities with $B$ on both remotes. A symbol $j$ on the common leg gives remote symbols $0,j$ in some order, also when $j=0$. The bound becomes $\sum u_j C_j$ where
$$
 C_j=a\log_2(1/P_j)+r\log_2(1/(B_0 B_j)).
$$
These costs are increasing. The two count caps therefore give $\sum u_j C_j\le\sum q_j C_j$. The sum rule for the polynomial number of types costs $O(\Delta\log n)$. No timing interpretation is used.

## 5. Uniform bound by a pair of linear inequalities

Assume each original label has relative width at most $b\le1$. The retained fraction is the multinomial mass with parameters $p_j$ at type $q$. The [V16 label-wise cover](../v16/RELAY.md#1-a-covering-charge-by-label) charges at most $b\Delta$ per bit of deficit, or use the elementary first-hit cover when $b=1$. Apply the [integral congruence theorem](PROOF.md#what-comes-from-atg), divide by the total power and take limits. The loss coefficient is bounded above by
$$
 \sum_j q_j C_j + b\sum_{j:q_j>0}q_j\log_2(q_j/p_j).
$$
Use types supported where $p_j>0$. For positive certified lower bounds $e_j\le 2^{-C_j/b}$ take $q_j$ proportional to $p_j e_j$. The resulting bound is at most $-b\log_2\sum p_j e_j$. Rational approximation suffices, and the recorded $e_j,p_j$ are rational. The [two-term filter](../v16/PROOFS.md#2-a-collision-free-filter-and-its-exact-counting-limitation) independently supplies $-b\log_2(e(p_0+p_1))$ with $e\le2^{-1/b}$. Use the better bound.

Set $c=p_0$. The energy inequality implies $p_1\ge1-2c-\epsilon$ and $p_2\ge2-3c-2p_1-\epsilon$. The recorded profiles verify $e_1\ge2e_2$ and $s=e_0-2e_1+e_2>0$. Consequently the two efficiencies are bounded below respectively by
$$
 e_1-(e_1-e_2)\epsilon+s c,\qquad e(1-c-\epsilon).
$$
The maximum of these lines is smallest at their intersection. A [separate dual calculation](marker_check.py) takes a convex combination of the two original score vectors with weights $e/(e+s)$ and $s/(e+s)$, and checks a supporting line on all four energy classes. Both ways give exactly the same rational bound. The main certificate uses outward square roots and binary logarithms. Decimal recomputation uses 76 digits and separate geometry formulas.

| Readers | $y$ | Label cap $b$ | Upper coefficient |
|---:|---:|---:|---:|
| 2 | $4/16$ | 1 | 1.546855656544665 |
| 4 | $6/16$ | 1 | 1.522625159091668 |
| 8 | $7/16$ | 1 | 1.509689625389694 |
| 8 | $7/16$ | 0.945 | 1.487975388911803 |

For eight readers and $b=1$ the witness uses $o=0.555313$, $P=(0.561665,0.347626,0.090709)$ and $B=((1+P_0)/2,P_1/2,P_2/2)$. The case $b=0.945$ covers all labels that omit at least one extreme in this grid. Group 354 includes labels containing both extremes and therefore needs $b=1$. The minimizing count vector for these two lines is an obstruction to this numerical certificate alone. It supplies no upper bound on the price of an actual representative.
