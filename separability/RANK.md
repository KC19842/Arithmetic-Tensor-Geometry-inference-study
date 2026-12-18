# More than one perturbed entry

**Question.** At V6's 26-bit score modulus, can exact decoded data travel through fewer linear channels? For a 16-symbol identity with five fractional bits and a specified decoder, 14 channels are necessary and sufficient. The original GPU task does not require this channel model. A conventional representation of the same 16 four-bit data uses two packed 32-bit words.

These results separate four objectives. The [one-step proposition](PROOF.md) prices a representative on a Euclidean flat. Here we study matrix rank, a line network with prescribed bonds, and exact reconstruction after decoding. None is elapsed time.

## Direct use of the arithmetic rank theorem

Let $d=16$, $s=32$, $Q=2^{26}$, $M=sQ$ and $Y=I_d$. Choose any integer matrix $N=sZ$ acting by real linear maps before decoding. The decoder is fixed entrywise,

$$
D(y)=\left\lfloor\frac{y+s/2}{s}\right\rfloor\bmod Q.
$$

Require $D(Nv)=v$ for **every** vector $v\in\{0,\ldots,15\}^{16}$. The narrowest real linear factorization $N=UV$ has width $\operatorname{rank}N$. The rank statement does not constrain all possible nonlinear encodings.

**From the decoder to a two-error decomposition.** Applying the requirement to each basis vector gives

$$
N=sI+R+MH,\qquad -16\le R_{ij}\le 15,
$$

with integral $R,H$. On the whole box, $|(Rv)_i|\le3840$, far below one wrap. Therefore $-16\le(Rv)_i\le15$. Put 15 on just the positive entries of a row, then on just the negative entries. The sum of positive units and the sum of absolute negative units can each be at most one. Consequently $K=\|R\|_F^2\le32$. Taking $L=-R/s$ and $G=-QH$ gives the required decomposition $Y=Z+L+G$ with $\epsilon^2\le1/512$.

The manuscript's [rank theorem for a norm error and a divisible error](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L401-L440) applies directly to the two-site shared label. It gives

$$
\operatorname{rank}Z\ge
(1-\epsilon^2)d\,
\frac{q-\log_2(1+\epsilon/\sqrt{1-\epsilon^2})}{q+b}.
$$

Here $1/\sqrt{511}<1/20$ and $(21/20)^{10}<2$. Hence the right side exceeds $16(511/512)(26-1/10)/31>13$. Integer rank is at least **14**. See [contracts.py](contracts.py) for a separate rational enclosure and [the comparison table](results/rank_bounds.csv) for other budgets. The manuscript supplies a necessary inequality. The decoder reduction and attaining matrices below are separate arguments.

**Conventional verification.** Write $B=sI+R$. This matrix is strictly diagonally dominant and nonsingular. If $N$ had rank at most 13 then $M^3$ would divide $\det B$. Indeed, expand $B=N-MH$ in its columns. Every term with more than 13 columns from $N$ vanishes. Each row of $B$ has squared length at most $33^2+1$. Hadamard's inequality gives $0<|\det B|^2\le(33^2+1)^{16}<2^{186}=M^6$, a contradiction. This argument reaches the same bound without any spectral theorem.

**Negative controls.** Exact reconstruction before decoding forces the identity. With only modular corrections, the identity modulo two forces full rank. With only numerical errors, the same extremal-vector argument gives strict diagonal dominance. With both errors but $1\le b\le4$, the allowed half-unit residual in scaled coordinates is at most 8. Testing $v=15e_j$ forces every residual to vanish. For these ablations the minimum rank is 16.

## Constructions

The following matrices have exact integer factors, listed in [matrices.csv](results/matrices.csv). Rows labeled `S_Z` give $N$, rows labeled `R` give the small error and `U,V` give $UV=N$. A dot product on the input has the same final result when computed modulo $2^{32}$ because $sQ$ divides $2^{32}$ in these tests. The [CPU code](readout.py) uses unsigned arithmetic explicitly, then a shift and a mask. There is no assumption about signed overflow.

### Two chains attain rank 14

Use two disjoint groups of seven symbols and two unchanged symbols. In each group, take the $7\times7$ identity plus $1/32$ on the first superdiagonal and $-32^6$ in its bottom left corner. The determinant vanishes by the two nonzero permutation products. The leading six-row minor has determinant one. Thus the total rank is $6+6+2=14$.

The corner is a multiple of $Q$. Each row has at most one numerical error with magnitude $1/32$, giving $K=12$. Every input in the entire box changes by at most $15/32<1/2$ per output before rounding, up to the modular term. This proves exact recovery of all $2^{64}$ input vectors without enumerating them.

Remove the last row of each seven-row block of $N$ to form $V$. Recover those two rows by integer combinations of the other six rows per block. The weights have magnitudes $32^6,32^5,\ldots,32$ and alternating signs, starting negative. Both factors fit in signed 32 bits. The real product contains $-2^{35}$, so materializing the entire **scaled product** in signed 32 bits violates the contract. The rank-14 optimality statement allows this product magnitude. Modular evaluation of the factors needs only the low bits.

### An additional cap on the materialized matrix

[`branching`](readout.py) uses a directed acyclic graph on symbols 0 through 10. It has 16 paths from 0 to 10 of length six and positive total sign on every path. Its signed adjacency matrix $R$ has at most one +1 and one −1 per row. With $A=I+R/32$ the finite inverse series gives

$$
(A^{-1})_{0,10}=16/32^6=1/Q.
$$

Thus $Z=A-Qe_{10}e_0^T$ has rank 15, by the determinant lemma and a rank-one change of an invertible matrix. Only 17 unit residuals are required. The same $15/32$ bound holds for every vector. The smallest entry of $N$ is exactly $-2^{31}$ and the largest is 32. The factors also fit in signed 32 bits. The optimum with this extra materialization cap lies between 14 and 15. No optimality claim for 15 is made.

### A control that fails after contraction

A 14-symbol chain at $s=4$ has 13 quarter-unit residuals. Its corner is $+4^{13}=Q$. The resulting 16-symbol map has rank 15 and decodes every basis lookup exactly. It fails on 13 of the 16 inputs $3e_j$ because a residual of $3/4$ rounds to one. This is why entrywise reconstruction cannot validate subsequent tensor contractions.

| Method | $b$ | $K$ | Linear rank | Largest possible numerical deviation | All digit vectors | Scaled matrix fits signed 32 bits |
|---|---:|---:|---:|---:|---|---|
| Quarter-step control | 2 | 13 | 15 | 15/4 | No | Yes |
| Two chains | 5 | 12 | 14 | 15/32 | Yes | No |
| Branching | 5 | 17 | 15 | 15/32 | Yes | Yes |

**Conventional alternative.** Eight four-bit digits fit exactly in each 32-bit word. Ordinary packing reaches the counting bound of two words for all $2^{64}$ vectors. This comparator has the same exact-output requirement and a different decoder. The matched linear comparison is the determinant proof with the same grid, modulus and decoder. Reducing real rank from 16 to 14 is compatible with consuming more words and more arithmetic than packing.

## How much numerical error is needed?

The following elementary argument strengthens the rank test at sparse budgets. It uses the same integer-minor principle as the manuscript. Let $d\ge2$, $b,q\ge1$, $s=2^b$, $M=2^{b+q}$, $N=sI+R+MH$, integral $R,H$, $K=\|R\|_F^2<s^2$ and $\ell=\lceil q/b\rceil$. Then

$$
d-\operatorname{rank}N \ \le\ \left\lfloor K/\ell\right\rfloor .
$$

The bound is attained for $t=\lfloor K/\ell\rfloor$ drops **under a budget** of $K$ when $d\ge t(\ell+1)$. Use $t$ disjoint chains, each on $\ell+1$ symbols with $1/s$ on the superdiagonal of the identity and $(-1)^{\ell+1}s^\ell$ in the bottom left corner. The corner is divisible by $Q$. Each block loses exactly one rank. This construction spends $t\ell$ units. It may need large coefficients. A height cap is a separate constraint.

### Proof of the upper bound on rank loss

1. Let $h=d-\operatorname{rank}N$. Choose $h$ integer null vectors independent modulo two. To see existence, take an integer basis over the rationals and choose a nonzero maximal minor with the fewest factors of two. Normalize that block to the identity. By Cramer's rule the other entries have odd denominators. Clearing those denominators preserves independence modulo two.
2. Put an undirected edge between $i,j$ whenever $R_{ij}$ or $R_{ji}$ is nonzero, with $i\ne j$. Then $B=sI+R$ is block diagonal over the components. All blocks are nonsingular because $\|R\|_F<s$. For component $J$ let $h_J$ be the dimension of the projected null vectors modulo two. Then $\sum h_J\ge h$. Complete $h_J$ independent projected columns to a square matrix of odd determinant using coordinate columns. Multiplying it by $B_J$ gives $h_J$ columns divisible by $M$ because $B$ and $N$ agree modulo $M$. Hence $M^{h_J}\mid\det B_J$.
3. In a component of size $r$ with squared energy $k$, at least $r-1$ units are off diagonal. Set $T=k-r+1\ge0$. The integer trace of the residual block is at most $T$. Applying $\log x\le x-1$ in natural logs to the eigenvalues of $(I+R_J/s)^T(I+R_J/s)$ gives

$$
|\det B_J|\le s^r\exp\left(\operatorname{tr}R_J/s + k/(2s^2)\right)
 <s^r 2^{bT+1}.
$$

Indeed the exponent is below $T/2+1/2<(bT+1)\ln 2$. The power of two dividing this nonzero integer has exponent at most $b(k+1)$. Thus $(q+b)h_J\le b(k+1)$. For $h_J>0$ this implies $k\ge h_J-1+\lceil qh_J/b\rceil\ge h_J\lceil q/b\rceil$. Sum over components.

### Equality at the first drop

For $K=\ell<s^2$ and a drop, the active component uses all $K$ units. It must have $T=0$. If $T\ge1$ and the trace is below $T$, the exponent above is below $T/2$, giving fewer than $br+b(T-1)+1=b\ell+1\le b+q$ factors of two. If the trace equals $T$, the diagonal entries are zero or one and all off-diagonal energy forms an oriented unit tree. Its determinant is a product of $s$ and $s+1$, again insufficient.

So the support is an oriented tree on $\ell+1$ vertices with unit signs. If its longest directed path has length $p$, the finite inverse series makes $s^{p+1} B_J^{-1}$ integral. A projected null vector with an odd entry then requires $M\mid s^{p+1}$. Hence $p=\ell$ and the tree is a directed path. Conversely any such path works after adjusting the corner sign. The [exhaustive checks](results/rank_shells.csv) test this characterization independently.

This explains why a single fractional entry cannot reduce rank at $b=2,q=26$. The first possible drop needs 13 units and at least 14 symbols at that budget. It also explains why the one-step precision limit cannot be extended unconditionally to larger errors.

## A sharp height requirement at minimum error

For $d=16,s=32,M=2^{31}$ and $K\le12$, **every** rank-14 lift requires an entry of the scaled matrix of magnitude at least $2^{35}$. The two-chain construction attains the bound. The large materialized coefficient is forced at this error budget. This statement does not constrain how the factors are stored.

To prove it, use the component argument above with two independent null vectors. For $k\le12$ the determinant exponent above is bounded by $12/32+12/(2\cdot32^2)<\ln 2$. Hence $31h_J\le5r$. One active dimension needs seven vertices and at least six units. Two dimensions in a single component need at least 13 vertices and 12 units. In the latter case equality forces all edges to be unit entries on an oriented 13-vertex tree. Its longest path has length $p\ge6$ by the inverse series argument. A corresponding entry of the inverse is exactly $\pm s^{-p-1}$ since a tree has a unique path. Its cofactor has magnitude $s^{13-p-1}\le2^{30}$. Yet all 12-row minors in this component must be divisible by $M$. Indeed the two independent projected kernel columns can be completed to a matrix of odd determinant, invertible modulo $M$. After this change of columns two whole columns vanish modulo $M$. Multilinearity gives the same minor divisibility in the original basis. This rules out a single active component.

The only remaining configuration is two disjoint directed paths of length six, with two unused symbols, by the equality argument. Relabel each path in order. Delete the terminal row and initial column of the first path from $N$. The resulting 15-row determinant must vanish. Expand its terms by the number of entries from $MH$ and divide by $Ms^2=2^{41}$.

- The term with no wrap is $\pm s^9/(Ms^2)=\pm16$.
- Terms using at least two wraps vanish modulo 32 after division.
- With one wrap, all twelve signed residual edges must be used to avoid at least three diagonal factors. This leaves the two isolated diagonals and exactly one possible wrap, from the last row of the second path to its initial column.

Therefore that entry of $H$ is 16 modulo 32, up to sign. Its base entry is zero, proving the claimed height. Swapping the paths proves the same condition on the opposite corner. [Fraction-free cofactor calculations](height.py) tested all 4,096 sign patterns with one seeded dense lift per pattern. [Every tested bounded corner gave a nonzero residue](results/cofactors.csv). The proof covers arbitrary integer lifts.

## An exact path decision at five fractional bits

Fix three ordered sites, one 16-symbol shared label, $b=5,q=26,K\le12$ and no cap on the scaled product. Flatten across either gap and take the 16-by-16 submatrix indexed by constant assignments on each side. For every component of this projected residual, the determinant estimate above has exponent at most $12/32+12/(2\cdot32^2)<\ln2$. Hence $31h_J\le5r$. A component causing $h_J$ drops needs at least $r-1\ge6h_J$ units off diagonal. Such entries belong to exactly one split. Across both gaps at most two units of **rank** can be saved. Counts above 16 at either gap only increase cost.

Because $\log_2(16-h)$ is concave in $h$, the cheapest allocation puts both drops on a largest gap. Two disjoint chains achieve it. Without either error, full rank across both gaps follows from integrality or the norm bound. The [exact candidates](results/path_plans.csv) give

| Placement | Exact, numerical or modular | Joint |
|---|---:|---:|
| P = (0,21,42) | **168** | 163.95445 |
| Q = (0,1,43) | 172 | **163.90891** |

The script compares integer products of capacities, checks real ranks exactly and verifies decoding for each entry. The unit residuals also permit any one-site contraction against a four-bit vector followed by decoding. Unrestricted compositions are outside the proof.

## Evidence and conventional checks

- [Exact matrix elimination](rank.py) checks 150,802 pairs of residual and modulus at small sizes, including cases where there is insufficient dimension to attain the general upper bound on rank loss. The independent procedure on residues chooses an entry with fewest factors of two, clears its row and column by invertible operations modulo $M$ and recurses. The number of nonzero pivots equals minimum lift rank. After diagonalization, dividing each nonzero pivot row by its power of two exhibits an odd minor for every lift. Lifting the inverse operations on the diagonal matrix attains that rank. A separate two-row pivot test cross-checks the two-site binary cases.
- [1,354 multiblock constructions](results/cycles.csv) were checked using exact rational rank and residue elimination. The [rank bounds](results/rank_bounds.csv) show where the original theorem is tight and where it leaves slack.
- [Readout tests](results/readout_tests.csv) cover 146,465 vectors per method, including all 65,536 vertices of the box, random digits and every table entry grouped in sixteens. These are tests in addition to the uniform proofs.
- [Score replay](results/score_replay.csv) regroups the existing learned tables, decodes each block, then evaluates the unchanged V6 scoring function on 96 confirmation workloads. For each method there are 6,684,672 CPU score queries. The two correct constructions and ordinary packing match every reference hash. The quarter-step control gives 6,580,262 incorrect scores. This is a static table reconstruction check. It demonstrates no reduction in device traffic, no improved inference time and no equivalence between real requests and tensor powers.
