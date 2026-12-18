# Storage bounds for the decoded identity

This note asks what the [V7 rank result](../separability/RANK.md) means for a specific storage interface. The model is finite. A word means 32 payload bits allocated to one vector. We count individual fields before rounding their total up to whole words. No physical memory transfer time is inferred.

## Contract and statement

Let $d=16$, $s=32$, $Q=2^{26}$ and $M=sQ=2^{31}$. There are $16^{16}=2^{64}$ possible inputs $x\in\{0,\ldots,15\}^{16}$. Choose a real linear factorization $N=UV$ with **integer product** $N$. The sender forms $z=Vx$, with $r$ coordinates. The receiver reconstructs these coordinates exactly and forms $Uz$. Assume

$$
\left\lfloor\frac{Nx+16\mathbf1}{32}\right\rfloor\bmod Q=x
$$

entrywise for every input. The rank result in V7 precludes $r<14$. The [original arithmetic rank theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L424-L440) supplies that lower bound after the decoder reduction. The bit estimates below are our separate elementary derivation. They explore three storage contracts.

1. **Interval.** Each channel is represented on a uniform lattice that contains its values. Remove any common scale, offset the minimum and store the entire integer range in a fixed-width field. For a primitive integer coefficient row $v$ the cost is $\lceil\log_2(1+15\|v\|_1)\rceil$. Primitive means that the coefficients have greatest common divisor one. This contract assumes the coefficients are commensurate. All constructions here are integral.
2. **Independent codes.** Each field must recover its own channel exactly without access to the other fields. Any fixed-width encoding of its finite set of values is allowed. Cost is $\lceil\log_2|\{v x\}|\rceil$. Real coefficient rows are allowed.
3. **Joint code.** Any fixed-width lossless code of the full intermediate vector is allowed. Separate fields need no longer correspond to individual channels.

No side channel, data-dependent field length, shared source cache or lossy reconstruction of $z$ is included. We charge no space for the encoder and decoder themselves. This is favorable to the more complicated methods.

| Linear channels | Interval, all budgets | Independent codes, all budgets | Interval at minimum energy | Independent codes at minimum energy | Joint |
|---:|---:|---:|---:|---:|---:|
| 16 | 64 | 64 | 64 | 64 | 64 |
| 15 | 86–90 | 82–84 | 90 | 84 | 64 |
| 14 | 108–116 | 98–104 | 116 | 104 | 64 |

An interval brackets the minimum. It is not a confidence interval. At unrestricted error energy the exact bit optimum within these intervals is left open. The **whole-word** optima are determined in both separate-field models. They are 2, 3 and 4 respectively, versus 2 throughout for joint coding. The lower endpoints hold without an imposed energy bound. The upper endpoints use the minimum feasible energy.

## Lemma 1. Small channel alphabets

Every nonzero row has at least 16 possible values. A row with at most 128 values has commensurate coefficients. Otherwise two coefficients with irrational ratio already give 256 distinct values. Scale such a row to a primitive integer vector. Flipping the sign of a coefficient translates its possible values because replacing a digit $x$ by $15-x$ is a permutation. Sort the absolute nonzero coefficients for counting purposes.

Write $a$ for their maximum and $t$ for their count. Excluding one maximum, the remaining coefficients generate the cyclic group modulo $a$, by primitivity. Add these generators one by one. If a generator increases the subgroup by a factor of $m$, its 16 digit multiples occupy at least $\min(16,m)$ distinct cosets of the previous subgroup. Thus the reachable residues number at least $\min(16,a)$. Adding the maximum supplies 16 distinct integers per residue. For a field of at most $w\le7$ bits we conclude

$$
a\le \lfloor 2^w/16\rfloor \le8.
$$

The other $t-1$ terms have at least $1+15(t-1)$ distinct integer sums. For two finite integer sets the sumset has size at least the sum of their sizes minus one, as seen by walking monotonically through the two ordered sets. Every residue modulo $a$ now occurs. Adding $0,a,\ldots,15a$ increases each occupied residue class by at least 15. Hence $1+15(t-1+a)\le2^w$. This also covers a singleton primitive row with $a=1$.

The resulting finite search is small. For each sorted primitive tuple, begin with the singleton set containing zero and add the digit multiples of each coefficient. The largest squared Euclidean norms are

| Maximum bits | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|
| Number of feasible tuples | 1 | 2 | 7 | 52 |
| Maximum squared norm | 1 | 2 | 10 | 50 |
| Attaining coefficients | (1) | (1,1) | (1,3) | (1,7) |

[Bit-set enumeration](bounds.py) uses both inequalities. [Independent set addition](independent.py) checks the full box of 12,323 sorted primitive patterns with $1\le a,t\le8$. See [the tuples and counts](results/small_alphabets.csv).

For interval fields one can instead use $L=\lfloor(2^w-1)/15\rfloor$. The squared norm of a primitive vector with one-norm at most $L$ is at most $1+(L-1)^2$. A nonsingleton attains the largest possible sum of squares by concentrating all but one unit on a single coefficient, and a singleton has magnitude one.

## Lemma 2. A determinant obstruction for a subset of fields

Testing the decoder on basis vectors gives $N=B+MH$ with $B=sI+R$, integral $H,R$ and residual entries in $[-16,15]$. Over the full input range the magnitude of any coordinate of $Rx$ is at most 3840, much less than a wrap. The decoder therefore forces $-16\le(Rx)_i\le15$. Setting the input to 15 on the positive positions of one row and zero elsewhere shows that its positive sum is at most one. Repeating this for the negative positions bounds their absolute sum by one. Every row of $B$ thus has squared norm at most $33^2+1=1090$. Strict diagonal dominance gives nonsingularity.

Assume $V$ has full row rank $r=16-h$. A dependent row can be removed, moving its linear combination into $U$ and dropping its field. Our lower bounds increase as the remaining rank decreases, so this assumption suffices for lower bounds on implementations with redundant fields.

Select $k$ linearly independent rationally rescaled primitive rows from $V$. Every row of $N$ and every selected row is in the row span of $V$. Together these integer rows have nullity at least $h$. There exist $h$ common integer null vectors independent modulo two. For example normalize a rational kernel basis at a maximal nonzero minor with the fewest factors of two, then clear odd denominators, as in the [rank argument](../separability/RANK.md). Rationality is needed only for the selected rows and the product.

Extend the $k$ selected rows to an invertible $16\times16$ matrix $T$ with rows from $B$. Each of the $h$ vectors goes to zero modulo $M$ under $T$. Complete them to a square matrix with odd determinant using coordinate columns. The first $h$ columns of its product with $T$ are divisible by $M$. This implies $M^h\mid\det T$. Hadamard's inequality gives

$$
M^{2h}\le |\det T|^2\le 1090^{16-k}\prod_{i=1}^k\|v_i\|_2^2.
$$

Take every field whose available norm bound is below 1090. The rest may be omitted from the selected set. Thus for any width tuple $(w_1,\ldots,w_r)$,

$$
2^{62h}\le1090^{h}\prod_{i=1}^r f(w_i),
$$

with $f$ chosen from the following table.

| Coding rule | 4 | 5 | 6 | 7 | 8 | ≥9 |
|---|---:|---:|---:|---:|---:|---:|
| Interval | 1 | 2 | 10 | 50 | 257 | 1090 |
| Independent | 1 | 2 | 10 | 50 | 1090 | 1090 |

A saturated entry means that we can use a row of $B$ instead. It places no norm restriction on a large field. For the relaxed inequality any larger width can be reduced to the first saturation width. The lower bound is the minimum sum of widths passing this necessary test. [All 59,262 width multisets](results/width_search.csv) across the six cases are summarized by total width. A second computation uses dynamic programming on labeled fields. It starts at $1090^h$ and maximizes the product for each reachable total width after each row. Both methods use exact integers and agree at every total width. A passing tuple need not be attainable.

## Lemma 3. Exact lower bounds at minimum energy

Put $K=\|R\|_F^2$. The V7 sparse-error theorem implies that $h$ rank drops require $K\ge6h$. At equality the [component and height proofs](../separability/RANK.md) force $h$ disjoint directed paths of length six and $p=16-7h$ isolated vertices for $h=1,2$. Briefly, one independent null direction needs a seven-vertex component with at least six residual edges. At $K=12$ merging two directions would force an oriented tree on 13 vertices. Its longest-path cofactor cannot satisfy the necessary divisibility. The two paths may have arbitrary signs and symbol permutations.

The product and encoder then both have rank $16-h$ and share a nullspace. Choose an integer kernel matrix $X$ of $h$ columns independent modulo two. Write $X_i$ for the matrix of the $h$ rows at path position $i=0,\ldots,6$, and $X_*$ for the isolated rows. The congruence $BX=0\bmod M$ gives

$$
X_i\equiv D_i s^i X_0\pmod M,\qquad X_*\equiv0\pmod Q,
$$

where each $D_i$ is a diagonal sign matrix. All rows except the initial rows vanish modulo two, so $X_0$ is invertible modulo every power of two. The matrices $X_5/s^5$ and $X_6/s^6$ are integral with odd determinants since $s^6=2^{30}<M$.

Call a row small at up to seven bits for independent codes or up to eight for interval fields. Every such primitive row has all coefficient magnitudes below $s$, by Lemma 1. Because $vX=0$, reducing modulo $Q$ and canceling $X_0$ gives a separate signed base-32 relation on each path. Reducing successively modulo $32$ and dividing by $32$ forces the coefficients at positions 0 through 4 to vanish. Here $s^5\mid Q$ is essential.

Let $W$ consist of the $k$ small rows. Only the columns $W_5,W_6,W_*$ remain. Deleting $W_6$ leaves row rank $k$ since $X_6$ is invertible over the rationals. In particular $k\le p+h$. Divide $W_5X_5+W_6X_6+W_*X_*=0$ by $s^5$ and reduce modulo $s$. The columns of $W_5$ now lie in the span of the $p$ columns of $W_*$ modulo $s$. Each nonzero order-$k$ minor of $[W_5\;W_*]$ is divisible by $s^{\max(0,k-p)}$. Expand the columns as combinations of the $p$ generating columns plus multiples of $s$ to see this directly.

Hadamard therefore forces the product of the small row norms to be at least $32^{\max(0,k-p)}$. Each squared norm is bounded above by $4^{w_i-4}$ except for the eight-bit interval bound 257 in place of 256. Even $(257/256)^{16}<4$, so rounding the integer sum of widths yields

$$
\sum_{\text{small}} w_i\ge 4k+5\max(0,k-p).
$$

Every other field costs at least eight bits for independent codes or nine for intervals. Minimizing over $k$ gives exactly $64+20h$ and $64+26h$ bits respectively. [Independent basis checks](results/basis_checks.csv) include coupled isolated symbols and unimodular changes of rows. The proofs cover all admissible factorizations, including ones outside those tests.

## Attainment, grouping and conventional comparison

On each seven-symbol block choose six channel values $z_i=32x_i+x_{i+1}$ for $i=0,\ldots,5$. Keep isolated digits unchanged. The decoder in [codec.py](codec.py) is the [V7 two-chain factorization](../separability/RANK.md) with the scale on isolated symbols moved to the receiver. Each pair has range 0 through 495 and exactly 256 distinct values. Therefore it costs nine interval bits or eight separately coded bits. Each isolated value costs four. This attains the stated bounds.

For these **specific factors**, suppose at most $g$ channels share any one fixed code and the groups form a partition. A group of pairs recovers exactly its incident input digits, since a channel individually recovers both endpoints. It needs four bits per distinct incident digit. Each boundary between consecutive rows assigned to different groups duplicates one digit. A six-link path needs at least $\lceil6/g\rceil-1$ such boundaries. Consecutive groups attain it. Mixed groups spanning different paths have no shared digits across the paths. The optimum in this grouped model is

$$
64+4h\left(\left\lceil 6/g\right\rceil-1\right)\quad (1\le g\le6).
$$

[All 203 partitions](results/partitions.csv) independently check this for a single path. The grouped formula is specific to this construction. It is not a general lower bound on different encoders.

Finally, exact decoding implies that $x\mapsto Vx$ is injective on the box. The full vector of intermediate outputs therefore has exactly $2^{64}$ possible values and any joint lossless code needs at least 64 bits. For our factors we recover the input digits directly and can regenerate all intermediates from their ordinary nibble packing. This meets the counting bound. The result explains why a real-rank saving alone provides no payload advantage for this interface.
