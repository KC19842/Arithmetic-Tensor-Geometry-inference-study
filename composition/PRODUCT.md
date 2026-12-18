# How a product can use a single decoder

## Restricted model

Take $m$ labels of alphabet size $d\ge2$, each corrected by the [V7 completion](../separability/PROOF.md). Keep their diagonal coefficients at one. On two special symbols the block seen across the selected split is

$$
\begin{pmatrix}1&a_i\\ a_i^{-1}&1\end{pmatrix}.
$$

For an individual label on many sites this notation uses the two constant words on each side. All other entries stay as in the sharing label. Multiply the factors as actual tensors. Require **one** final decoder, nearest integer followed by reduction modulo $Q=2^q$ with $q\ge2$. Every product coefficient must lie on one grid $2^{-b}\mathbb Z$. These are algebraic hypotheses, independent of how real inference data are reused.

## Exact precision requirement

Both $a_i$ and its reciprocal appear in the product with coefficient one from all other factors. Each must be dyadic. The only nonzero dyadic rationals with a dyadic inverse are signed powers of two. By exchanging the two special symbols write $|a_i|=2^{e_i}$ with $e_i\ge0$.

Every nonzero product entry has magnitude $2^{\sum_i c_i e_i}$ with $c_i\in\{-1,0,1\}$. Every such choice occurs. The all-zero choice is a target diagonal. Every other choice must decode to zero. For each signed sum its negative occurs as well. Thus the exact condition is

$$
\left|\sum_i c_i e_i\right|\ge q\qquad(c\ne0).
$$

If a sum has smaller absolute value, the nonnegative orientation is an integer of magnitude between 1 and $Q-1$, so it fails. Conversely a sufficiently large positive exponent gives a multiple of $Q$, and a sufficiently negative exponent rounds to zero. In particular using the same exponent twice gives an off-diagonal product of magnitude one.

The criterion says that all $2^m$ subset sums are mutually separated by at least $q$. They lie in $[0,\sum e_i]$ and the all-negative product forces $b\ge\sum e_i$. The largest coefficient has magnitude $2^{\sum e_i}$. Consequently the smallest possible fractional precision in this family is
$$
\boxed{b_{\rm product}=q(2^m-1)},\qquad e_i=q\,2^{i-1}.
$$
The construction attains the bound. At equality the sorted subset sums must be every multiple of $q$ up to the total. The smallest missing multiple forces each next exponent, so the ordered choice is unique. [search.csv](results/search.csv) checks 46,964 increasing tuples over 13 small settings. Every candidate was checked both by direct rounding of signed products and by subset spacing. The search omits repetitions and exponents below $q$ because each is already impossible.

**Scope.** This lower bound applies to products of reciprocal blocks with untouched diagonals. It is not a lower bound on arbitrary joint codes. With $q=26$ the first four minima are 26, 78, 182 and 390. The required number of fractional bits for 351 simultaneous corrections already has 108 decimal digits.

## Error and exact reconstruction

For the power-of-two schedule let $c_m(t)$ be the number of nonzero entries of magnitude $Q^t$ divided by $d^m$. The diagonal has weight $c_m(0)=1$. Conditioning on the smallest power gives
$$
c_m(2u)=c_{m-1}(u),\qquad
c_m(2u+1)=\frac{c_{m-1}(u)+c_{m-1}(u+1)}d.
$$
Induction from a unit mass at zero gives $c_m(t)\le1/(d-1)$ away from zero. Positive exponents are modular terms. The squared relative Frobenius norm of the remaining numerical terms satisfies
$$
\epsilon^2=\sum_{t\ge1}c_m(-t)Q^{-2t}\ \le\ \frac{1}{(d-1)(Q^2-1)}.
$$

For $d=16$, one corrected label in V7 had $\epsilon^2=1/(16Q^2)$. When $m>1$ the tight spacing schedule exceeds that target. Already the choices giving exponent −1 include the smallest negative step on its own and the two smallest steps with opposite signs. Using $q+1$ for the spacing instead of $q$ suffices for the original tolerance, with $b=(q+1)(2^m-1)$. The one-bit guard is a sufficient construction. We claim no minimality for that tighter tolerance. [density.csv](results/density.csv) uses exact weighted integer counts for $m=1,\ldots,9$.

When all labels are two-site identities, the same spacing works for **every four-bit input vector**, with $q=26$. In one fixed output row each factor has at most one available off-diagonal choice with a fixed sign of its exponent. Two different off-diagonal selections therefore have exponents differing by at least $q$. Summing all absolute numerical coefficients in that row gives at most $1/(Q-1)$. Products with an input vector have numerical deviation at most $15/(Q-1)<1/2$ after ignoring the divisible terms. One final rounding and reduction recovers the entire input.

The argument for arbitrary placements covers entrywise decoding. The proof for contraction with a full vector is specific to the two-site matrix model. Neither argument shows that the neural score can be computed by applying one decoder after an arbitrary network of products.

## Which price is being attained?

Each nonzero rescaling of a two-symbol factor preserves its ordinary geometric price. The explicit blocks have a known price for every ordinary spectral functional by the direct-sum law and local changes of basis. Grouping sites and multiplying the actual factors therefore adds these known prices. Arbitrarily large precision can realize the sum of the V9 independent prices in this family under the stated tolerance. This is an existence construction with unbounded coefficient growth. It does not prove the independent price is the global optimum. See [the grouped alternative](GROUPS.md) and [the source-cut test](CUT.md).
