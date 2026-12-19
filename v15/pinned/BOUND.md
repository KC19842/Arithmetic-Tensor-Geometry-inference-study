# Signed contractions for arbitrary representatives

## Result

Let $Y$ be a product of 16-valued shared labels on sites $S$ in a Euclidean plane. Write $P_i$ for the support of label $i$, $w=4\sum_i W(P_i)$ for its exact ordinary log price and $W$ for half the convex hull perimeter. Put $Q=2^{26}$. Suppose $Y=Z+E+G$, with $QZ$ and $G/Q$ integral and $\|E\|_F^2\le\|Y\|_F^2/(Q^2-1)$. There is **no restriction on the shape of the error support, the rank of $Z$ or its factorization** beyond the prescribed indices.

Choose any center $o$. For each label let $b_i$ and $a_i$ denote the largest and smallest Euclidean distances from its sites to $o$. Put $R=\max_i b_i$ and $\Delta_o=W(S\cup\{o\})$. Then

$$
\boxed{\displaystyle\mathcal P(Z)\ \ge\
4\sum_i(b_i-a_i)-R-2^{-28}\Delta_o.}
$$

Here $\mathcal P$ is the supremum of ordinary planar spectral prices. One may also use any subset of labels and compute the last two quantities for just the retained sites and the center. The bound is a project derivation. It implies the V13 diameter estimate for a larger unrestricted class whenever each support has an endpoint at the same center and the other points of that label lie on a single ray from the center. The rays may differ between labels. In that case $b_i-a_i=W(P_i)$. With interior placements or noncollinear labels a deficit $4\sum_i(W(P_i)-b_i+a_i)$ remains. This argument does not prove the proposed universal diameter bound.

## Proof

**Pin unwanted labels.** Each shared label here occurs at two or more distinct sites. Discard labels of zero radial span first. Fix all occurrences of a discarded label to one uniformly sampled common symbol. This is a local basis restriction. The target squared norm decreases by a factor 16. The expected squared numerical error decreases by at least that factor, since every inconsistent assignment contributes zero and every consistent one survives with probability $1/16$. Some choice maintains the relative budget. Repeat as needed. If no labels remain, the bound follows from nonnegativity for a nonzero tensor. The error budget excludes a zero representative.

**Keep two copies of each remaining label.** Take one nearest and one farthest occurrence, distinct even at a tie. On every other occurrence contract against a vector of independent, uniformly random signs. Use fresh signs for each removed index and symbol. On a surviving endpoint of the label multiply each basis coordinate by the product of removed signs for that symbol. The ideal label is now exactly the identity between the two retained endpoints.

The final diagonal signs do not affect the norm. Before them, for each fixed retained output coordinate the square of the contracted error averages to the sum of squares of the original entries in that fiber. Cross terms vanish because two distinct removed words differ at some independent sign. Hence the expected squared norm is the original squared norm. The target still has exactly the original number of ones. A simultaneous choice of the signs respects the budget. Integer operations preserve both grids. The entrywise decoder need not survive this step, since the ensuing lower bound requires only the two errors. [81 small exact averages](../../unrestricted/independent.py) check the cancellation.

**Move the near ends.** Transfer each retained near index to $o$, without changing the coefficient array, for a total charge of $4\sum_i a_i$ by the [ordinary transport inequality](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L660-L668). This step uses wires and can increase price. Terms with zero radial span may simply be pinned. Every nontrivial label now has one occurrence at the center and one elsewhere. Every tensor of that shape equals a linear map at the center applied to the target, since the opposite word uniquely indexes a column. This is the [two-site star case of V13](../../price_feasibility/THEOREM.md). In its tag proof the wires to the center cost at most $R$ per bit. The nominal star price is $4\sum_i b_i$. Apply V13 and subtract the transport charge. All restrictions preceding transport were local, so the resulting lower bound applies to the original representative. The argument works for each ordinary functional on the full plane, and hence for the supremum.

Two weaker variants help isolate dependencies. For the reduced star the common geometric excess in the [ATG shared-label bound](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2030-L2064) is zero. One may therefore deduct only the entropy term used in [V13](../../price_feasibility/CHECKS.md), at most $\Delta_o(1+25\cdot2^{-23})/(1/2-2^{-23})$, instead of the tag bound. Alternatively, V13's span argument alone charges $(1+2^{-28})\Delta_o$. The last few comparisons can require the stronger radius term.

## Why projecting to consistent copies is unsafe

Take one 16-symbol label on a line with the source at 0 and consumers at −1 and 1. Pair its symbols. Across the split of the left consumer versus the other two sites, replace each two-by-two identity by the reciprocal block. The two right-side occurrences stay equal. Within each block the active left leg factors out, leaving a binary wire of length one. The ordinary price is $3\cdot2+1=7$ by the direct-sum rule. The tensor is admissible and entrywise decodable. Projecting onto agreement of the two consumers deletes the off-diagonal entries, restoring the original price of 8. A free local restriction could not do this.

In fact **no admissible map at the specified center** can reach price 7 here. Every column of the map must be nonzero, since the full squared error budget is less than one. A generic functional on the transformed site is nonzero on all 16 columns. After contraction the two consumers have a rank-16 matrix on a length-two segment. Its price is 8. Transforming a different site is allowed in V13 and suffices in this example. It is a counterexample to a free consistency projection and to a fixed-center reduction, not to the diameter bound.

For a fixed center the entire ambient tensor space is parametrized by a map there exactly when the nontrivial labels are two-site edges incident to it. Sufficiency follows from the identity flattening. For necessity, either some other-side basis assignments disagree or some nontrivial internal label is untouched. In both cases there are more other-side coordinates than center coordinates. The linear image has insufficient dimension. This characterizes exact representation by that map, leaving open when another tensor of no greater price always suffices.

## Fixed evaluation panel

[panel.py](../../unrestricted/panel.py) reads the same 556 cases and 5,560 candidate histograms. It imports the frozen V13 endpoints and checks that its initial signs equal the [archived signs](../../price_feasibility/results/pairs.csv). Every method retains all earlier lower bounds and uses the same feasible V13 upper bound. We use integer intervals in units of $2^{-92}$, round outwards for display and allow an independent half-millionth rounding per price. The positive median of each column in the combined ranking is bounded from its endpoints. Timing and prior answers do not choose the bound.

| Cumulative lower bound | Additional price pairs | Additional combined pairs | Open winners, price / combined |
|---|---:|---:|---:|
| V13 unrestricted | — | — | 377 / 196 |
| Signed contraction at the global source, ATG entropy | 3,684 | 3,553 | 59 / 36 |
| Replace entropy with rank and full width | 18 | 6 | 59 / 36 |
| Replace width with the one-site radius estimate | 3 | 0 | 59 / 36 |
| Include staged labels with paid transport, ATG entropy | 299 | 288 | 36 / 36 |
| Also apply rank and radius after transport | 0 | 0 | 36 / 36 |
| Also try other centers | 0 | 0 | 36 / 36 |

The first three updates pin staged lookups and keep the fill labels. Transport then includes all supports. Besides the original sites we try the 40 centers on the grid specified by [anchors](../../unrestricted/panel.py), in sixteenths. All points stay in a rectangle of width plus height less than 3. For alternate centers we use this conservative bound on $\Delta_o$ and the maximum radius to all original sites. An alternate center improves 216 candidate floors without changing a certified order. This is a finite search and any one of the returned centers suffices.

**No unrestricted reversal was certified on this panel.** Of the old open signs, 4,004 price and 3,847 combined comparisons are now proved preserved. All 2,649 and 976 remaining open signs have tighter lower bounds. The 36 unresolved winner sets coincide across rankings and contain `g64` and `g256`. No new feasible upper price is claimed on the panel. The lower bounds do not establish equality of optimal prices or universal conventional optimality.

[All stages](../../unrestricted/results/coverage.csv) · [Plans](../../unrestricted/results/plans.csv) · [Every sign and winner](../../unrestricted/results/signs.csv) · [Pair key](../../price_feasibility/results/pair_key.csv) · [Originally open price pairs](../../unrestricted/results/price_open.csv) · [Originally open combined pairs](../../unrestricted/results/mixed_open.csv). Candidate endpoints, gaps and difference intervals are in millionths. For the combined differences we multiply by the positive price median. Open lists prioritize the least distance to deciding a sign in the previous unpadded difference interval, then the larger gap between one-site and unrestricted lower bounds. The ranking uses the padded intervals. `step` gives the first successful certificate. `improved_lower` records tighter endpoints with no sign decision. The checker [independent.py](../../unrestricted/independent.py) reads the original V9 histograms using a separate calculation at 70 decimal digits, enumerates every possible retained endpoint pair for the chosen center, and confirms all resolved signs and stable winners.
