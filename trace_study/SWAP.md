# The two-row test

**Question.** Can a deterministic function of all the original V6 feature vectors, even with total consumer span and total interpolation price added, always select the joint winner?

**No.** Two valid input arrays give identical such summaries across all ten plans, while the unique joint winner changes. This statement uses the independent-label contract of [V9](METHOD.md). A rule using the distribution of label patterns can distinguish the inputs.

## Reconstruct the inputs

Use depth 9, 8,192 rows, the existing `f9` table and archived small-confirmation resources. All indices below start at zero. Start with $z_i=i\bmod 256$. Reshape its first 256 values as eight warps of 32 lanes. Use the following copies into the right half of this first block. A range here includes both endpoints and visits every other lane.

| Source warp and lanes | Destination warp and lanes | Count | Consumer mask |
|---|---|---:|---:|
| 0, lane 0 | 4, lane 1 | 1 | 17 |
| 3, lane 0 | 7, lane 1 | 1 | 136 |
| 1, lanes 0 to 8 | 5, lanes 1 to 9 | 5 | 34 |
| 2, lanes 0 to 16 | 7, lanes 3 to 19 | 9 | 132 |
| 3, lanes 2 to 14 | 5, lanes 11 to 23 | 7 | 40 |

For the second input exchange just rows **129 and 225**, the first two destinations. The first two masks become 129 and 24. A transposition is the smallest nontrivial permutation. The other coincidences were selected to put two competing plans close to their decision threshold. This is a constructed stress test.

For each row let $a=64+\lfloor z/2\rfloor$ and $u=64(z\bmod 2)+(\lfloor z/2\rfloor\bmod 64)$. The query is

$$
(1+512+512^2)(a,\ a+128,\ u,\ u+256).
$$

Each of the three base-512 positions gives four disjoint cell types with distinct indices for distinct $z$. All row addresses are at least 64. The [implementation](swap.py) regenerates every query and all 8,192 reference scores. There are 247 distinct outputs. The two affected outputs, 852 and 1,088, exchange positions. All other outputs are unchanged. These are valid synthetic queries, with no assumption that a handwriting encoder produces them.

## Why the old summaries are identical

Every duplicate joins different 128-row halves and opposite lane parities. The smaller blocks, the two round layouts and the memo checks therefore see no new shared cells within a round. The affected 256-lane rounds only exchange two partners. All staging plans keep their original copies. No staged lookup is active because of the lower bound on $a$. Every V6 field returned by [estimate](../planning/policy.py) is also directly compared for equality in [swap_features.csv](results/swap_features.csv).

The changed labels have a source at distance 1. With consumers $y_i<y_j$ and $r_i=\sqrt{1+y_i^2}$,

$$
W_{ij}=(r_i+r_j+y_j-y_i)/2,\qquad m_{ij}=H_{ij}=y_j-y_i .
$$

The two low endpoints are unchanged, as are the two high endpoints. Both the sum of the endpoint distances and the sum of the spans are invariant. So are total $W$, total $m$, the exact price, the interpolation and **every** affine combination of those totals. The individual spans change from $(1/2,1/2)$ to $(7/8,1/8)$. The nonlinear joint price can detect the change.

## Direct calculation

Write $J_M$ for the joint price of one direct eight-warp label with mask $M$. Define $D_M=\sum_{i\in M} J_{2^i}-J_M$, interpreting the subscript set as the active mask bits. Before duplicating rows the `g256` cost is $12\cdot256\sum_{i=0}^{7}J_{2^i}$. Subtract

$$
12(5D_{34}+9D_{132}+7D_{40}+D_a+D_b)
$$

where $(a,b)=(17,136)$ before and $(129,24)$ after. The `g64` price in both cases is $12\cdot2048\sqrt{1+1/16}\log_2 15$. This count is independent of the V6 trace instrumentation. The sibling direct loop, the instrumentation and this formula agree. Both plans have hardware score 26,368, so their order also transfers to the combined objective.

| Price | Before | After |
|---|---:|---:|
| `g256` exact | 101,319.272971 | 101,319.272971 |
| `g64` exact | 101,329.443855 | 101,329.443855 |
| `g256` joint | **98,970.743734** | 98,970.785276 |
| `g64` joint | 98,970.762814 | **98,970.762814** |
| Joint difference | −0.019080 | +0.022462 |

Both signs are certified even with independent half-micro-unit rounding uncertainty. [Explicit interval endpoints](results/swap_differences.csv) include a separate high-precision computation enumerating every split. The other eight plans have higher prices under both rankings. Fixed spread and interpolation select `g64` twice, exact price selects `g256` twice. The [quadratic control](METHOD.md) reproduces the switch after fitting. The effect is about two parts in ten million of the price, with no measured effect on performance.

## What extra detail buys

The quadratic control retains $\sum H^2/W$. That quantity changes here. Even a general rule using only a multiset of per-label extrema has limits. With a local source at distance $1/4$, masks 11 and 13 have heights $(-7,-5,-1)/16$ and $(-7,-3,-1)/16$. They have the same endpoints and three consumers. The split minima are $0.375$ and about $0.347597$. The joint prices differ at 2.251358 and 2.248621, although both quadratic scores agree. This [small example](results/interior.csv) concerns a single label, without a claim of a winning plan switch in the V6 menu.

[Input and output hashes](results/swap_inputs.csv) · [All candidates and ranks](results/swap.csv) · [Label catalog](results/catalog.csv)
