# A change of winner with one global decoder

## Fixed problem

This experiment uses the exact ten [V6 plans and geometry](../planning/MODEL.md), the same depth-nine table and resource profiles, and the [V11 global tolerance](../composition/README.md). The **admissible representation of the auxiliary tensor** changes. The objective is the infimum of its ordinary spectral price. The comparison allows any representative with the given shapes, including nonproduct tensors. We assume no price for decoding.

Set $Q=2^{26}$. A representative $Z$ is on the grid $Q^{-1}\mathbb Z$. Write $Y=Z+E+G$ with $G$ a multiple of $Q$ in every entry and $\|E\|_F^2/\|Y\|_F^2\le1/(Q^2-1)$. Decode every cell by nearest-integer rounding, halves up, followed by reduction modulo $Q$. For numerical only set $G=0$. For modular only set $E=0$. For exact set both to zero. Lower bounds allow even undecodable representatives unless explicitly stated. All upper bounds use a decodable construction.

## The shortest example in the search family

Take $z_i=i\bmod 256$ for 8,192 rows. In the first block of 256, overwrite 21 entries using the [list of copies](results/copies.csv), with zero-based indices. Define

$$
a=64+\lfloor z_i/2\rfloor,\quad
u=64(z_i\bmod 2)+(\lfloor z_i/2\rfloor\bmod64),\quad
x_i=(1+512+512^2)(a,a+128,u,u+256).
$$

The index scheme comes from the [V9 swap test](../trace_study/SWAP.md). The new coincidences were chosen by an exhaustive search for a small exact price gap. These are valid synthetic query words. They were not sampled from a handwriting model.

For the first 2,048 queries the two leading plans have the same conventional hardware score of 26,368. We use lower price as better. The following are **outward bounds** on the optimum, in geometric units.

| Regime | `g64` | `g256` | Winner over all ten |
|---|---:|---:|---|
| Exact | 101329.443855 to 101329.443856 | 101329.486498 to 101329.486499 | `g64` |
| Numerical only | 101329.443855 to 101329.443856 | 101329.486389 to 101329.486499 | `g64` |
| Modular only | Same as exact | Same as exact | `g64` |
| Both, one site | 101328.413078 to 101328.413079 | 101328.394982 to 101328.394983 | `g256` |
| Both, unrestricted | 101328.413078 to 101328.413079 | 100454.554234 to 101328.394983 | `g256` |
| Both, unrestricted and $\lvert Z_{ij\ldots}\rvert<Q-1/2$ | Within numerical-only bounds | Within numerical-only bounds | `g64` |

The unrestricted lower bound for `g256` is loose. Its **upper** bound is already below the best possible `g64` price. Both winners have the smallest hardware score, so adding that score after median normalization preserves each strict win. The [candidate records](results/challenges_by_plan.csv) and [winner records](results/orders.csv) check all nine rivals directly.

## Why the joint choice works

Only one 16-symbol label needs to change. Pick a direct label with a single outermost consumer. On each of eight disjoint symbol pairs replace the identity by
$$
\begin{pmatrix}1&Q\\1/Q&1\end{pmatrix}.
$$
Keep every other label exact. Each pair has rank one. There are eight small entries and eight integer multiples of $Q$. The whole tensor has squared relative numerical error $1/(2Q^2)$, lies on the grid and decodes exactly. There is no product of two changed factors. The rank-eight matrix saves exactly one bit of geometric price times the two-site distance.

Write $d_p=\sqrt{1+((p-1)/(2p))^2}$ for $p$ warps. This construction saves $d_8\approx1.091516$ on `g256` and $d_2\approx1.030776$ on `g64`. The difference $d_8-d_2\approx0.060739$ exceeds the initial gap of about 0.042643. The corrected margin in this example exceeds 0.018096 in the one-site model.

**Why this is a comparison of optima.** Every `g64` label is a two-site edge incident to the global source. Its entire complement has exactly one index per label. Consequently **every** tensor of that shape is a single linear transformation at that source. The [price theorem](THEOREM.md) limits the saving of any such tensor to $d_2+2^{-28}W(S)$. All 128-thread candidates also have this pair structure. The staged candidates can have multi-consumer labels. Their unrestricted lower bounds from the [ATG two-error inequality](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910) suffice by large margins. The same inequality with only numerical error rules out an independent numerical switch. [Bound calculations](CHECKS.md).

**Matched conventional rule.** At one label the paired code is ordinary positional encoding. Choose the direct or prefill label maximizing its reduction $W(P)-W(P\setminus\{o\})$, with $o$ the global source. For multi-consumer labels the eight pair blocks each retain the other copies of the pair bit, with value equal to the width of those copies. The blocks have disjoint local alphabets at every site, so the [ordinary direct-sum rule](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L622-L638) gives the stated reduction. This rule is feasible under the same global constraints and chooses all 24 winners without solving the unrestricted problem.

## Why a coefficient cap matters

On these inputs, all labels include the global source. There are no active staged lookups, though prefill copies still count. A source assignment indexes a row with exactly one target one. Suppose every coefficient has magnitude strictly less than $Q-1/2$ and the decoder is exact. Then every target zero rounds to zero before modular reduction. At a target one the rounded value is a nonzero integer congruent to one. In each row use that integer as the diagonal entry of an invertible scaling at the source.

The residual relative to the rounded values has norm at most that of the original numerical error. Dividing by the row scalings cannot increase it. After division the tensor satisfies the numerical-only norm condition. Its ordinary price is unchanged by the invertible map. The numerical-only lower bounds used here require no residual grid. Thus the capped optimum lies between that lower bound and the exact price. Taking $|Z|\le Q-1$ is one concrete cap. The witness uses a coefficient of magnitude $Q$. We do not claim a sharp threshold in the half-unit gap. This restriction concerns logical coefficients. It does not specify how a program stores them.

## What was searched?

The first block contains eight warps. Pair even lanes in its first half with odd lanes in its second half. A pair copies a query. Every lane is used at most once. Let $t_h$ count endpoints at absolute height $h/16$ for $h=1,3,5,7$. A height has at most 16 available positions per half. Search $0\le t_h\le32$ with even sum. Every such histogram is realizable. Split counts into floors and ceilings as evenly as possible between halves, assigning half the odd extras to each side, and pair the resulting lists in order. Each half has at most 64 endpoints.

All duplicates cross 128-row halves and have opposite parity. Thus `g64`, `packed` and the two-round variants have no within-round collisions. Memoization encounters no matched pair in its comparison positions. For `g256` every duplicate replaces two singleton occurrences by one two-consumer occurrence, in each of twelve disjoint table-cell types. With $r_h=\sqrt{1+(h/16)^2}$ and $u=d_2$, the **exact** difference `g256` minus `g64` is
$$
g(t)=48\left(512\sum_h r_h-2048u\right)
       -24\sum_h t_h(r_h-h/16).
$$
For a pair at heights $-h/16,k/16$ the saving is $24(r_h+r_k-(h+k)/16)$, giving the displayed expression. The unchanged later blocks guarantee an outer singleton in every plan.

There are $(33^4+1)/2=592961$ histograms. The [integer search](challenge.py) and [separate calculation](crosscheck.py) agree. The nearest exact gap to zero exceeds 0.00251. The nearest adjusted gap to zero exceeds 0.00522. Both clear the proof slack and six-decimal rounding. The sign of $g(t)-(d_8-d_2)$ gives the order for the one-site joint optima on this family.

| Duplicated rows | 21 | 22 | 23 | 24 | 25 | Other counts |
|---|---:|---:|---:|---:|---:|---:|
| Reversals | 1 | 5 | 7 | 5 | 6 | 0 |

The search exhausts **two-plan, one-site** comparisons of these histograms. All 24 changes and two endpoint controls were then reconstructed and checked for **all ten plans, including unrestricted competitors**. We did not exclude additional unrestricted changes on the other histograms. The count of 21 is minimal for the stated two-plan family. It says nothing about other index patterns, the natural frequency of such inputs or performance.

[All positive cases and controls](results/challenge.csv) · [Counts by duplication level](results/search.csv) · [Input and score hashes](results/queries.csv). On both controls, zero and 64 duplicated rows, the winner stays the same in every regime.
