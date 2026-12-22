# Review guide

This is an internal mathematical derivation with separate numerical checks. The project has no external referee report or machine-checked proof of the analytic steps. The central claim can be reviewed in two parts. [The basic proof](PROOF.md) suffices to certify the price decision. [The grid proof](CROSSING.md) adds the stronger three-halves conclusion.

## Provenance and assumptions

| Step | Inputs and output | Dependence |
|---|---|---|
| Width of a shared label | Support and alphabet to $W(P)\log_2 q$ | [ATG flat diagonal law](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L819-L832) |
| Fixed-evaluation operations | Restrictions, selector wires, sums and movement of auxiliary indices | [ATG ordinary rules and convexity](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L608-L706) |
| Transfer through integral congruence | Complete integral tensor equal to the target modulo two to a lower bound on the whole-plane supremum | [ATG modular flat](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1279-L1288) and [shared-label theorem](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2012-L2064) |
| Permutation cover, echelon extraction and sign projection | Retained rows to the uniform target, independent consistent pivots to a partial diagonal, or projected numerical errors | Prior project arguments in [V16](../v16/PROOFS.md) and [the label cover](../v16/RELAY.md) |
| Ternary marker tensor and conditional entropy | Two additive features and grouped types, conditional deficit charges | [V17 markers](../v17/MARKERS.md) and [contexts](../v17/CONTEXTS.md) |
| Subset refinement, graded prices, integer cancellation after projection and elimination | Charges for every admissible representative | V18 derivations in [PROOF](PROOF.md) and [CROSSING](CROSSING.md) |
| Finite powers | Sufficient formal copies with all overheads included | V18 derivations in [FINITE](FINITE.md) |
| Interval and winner counts | Exact integer inequalities on fixed plans and scores | [V16 scoring](../v16/DECISIONS.md), [V17 archive](../v17/README.md) and [V18 replay](REPLAY.md) |

The ATG source is pinned to revision `d8a83e95f2784780115951f4e26343f0de305676`. These theorems are assumed. The price has no established conversion into bytes transferred, operator counts, runtime or neural quality. The numerical variables in the proofs describe a mathematical representative. Their distribution for an optimizer is unknown. A fixed tensor power does not model repeated inference without additional hypotheses.

## Questions for a referee

1. **Common reader and ambient space.** Check that $A$ is the only site that uses row information. The price proof permits maps chosen after the representative is specified. Even a correct remote word can be wrong for the row under consideration. Does any argument accidentally delete inconsistent columns without a paid projection?
2. **Exact polynomial cancellation.** In [the determinant](PROOF.md#1-what-one-row-costs), verify equality over the integers at bad columns before division and survival at the target over the polynomial ring modulo two. Intermediate rational maps are allowed. The extracted tensor must be integral.
3. **Counting the auxiliary tensor.** For any fixed outer subset the binary markers have length equal to that subset. At a vertex placement, a mark erased at $A$ must be restored under the original cap. Check uniqueness of the compressed term and the cost of summing the count arrays.
4. **Directional pricing.** In [Section 3a](CROSSING.md#3a-ternary-markers-with-a-graded-first-symbol) check the contribution of the $H$ cofactor even when the target differs at a cheaper site than either bad word does from the other. Aggregate degree extraction must charge every contributing term on every remote word. Check that only a polynomial number of groups of **fixed physical counts** are needed before applying convexity.
5. **Two directions, two constructions.** The direction is chosen for a fixed retained law before optimizing the cover. The two constructions may use different laws. Mixing their final lower bounds is a pointwise numerical inequality. No communication or randomness couples the constructions.
6. **Context and cancellation.** Check the weight $b$ on deficits outside $h$, the four cut midpoints of the six-class simplex and the spend on clean contexts. A left kernel over the integers is essential. Check that the selected kernel is saturated, pivots stay disjoint from separately recovered targets, and one forward or reverse ordering works for all witnesses counted in the same bound.
7. **Finite-power proof.** For [the compact calculation](FINITE.md#2-a-shorter-construction-at-16384-copies), check the outer threshold sum, the three pairs of type probabilities, the real interpolation map and the single global choice of local functions. No constructive search over the ambient tensor is claimed.

## Evidence and deliberate failures

| Check | Search or construction | Result |
|---|---|---|
| [Integer determinant](algebra.py) | Two to four binary readers, zero to two bad columns, varying diagonals and lifts | 922,432 scaled cells. A noninjective product, reused local exponents and a merely even bad coefficient all fail specific examples |
| [Vertex regrouping](results/placement_tests.csv) | Four sites with two moving legs, powers one to four and every refinement cap | 126 layouts, 31,716 terms including multiplicities |
| [Directional grades](results/grade_tests.csv) | Four layouts, both orientations, ternary and product columns | 10,932 targets, 1,860 exact bad-cell zeros. Dropping the highest-priced branch instead leaks an odd term in 1,778 tests |
| [Joint cap](stress.py) | Evaluate the remaining variables at 5 and 7 for three copies and extract a common grade | 628,352 of 3,685,760 products omitted. All 2,048 checked coefficients agree |
| [Signed kernels](stress.py) | All three-by-three matrices with one or two signed unit entries per row | 5,832 matrices. In 1,056 of them, the binary kernel alone would overstate the available integer dimension |
| [Remote tests](results/parity_tests.csv) | Two duplicated bits, clean row fixed to 0, remaining rows two singles and one double | 70,875 error supports and 283,500 sign tests. All pivot and projected count inequalities hold |
| [Decision replay](decisions.py) | Compare every pair before and after each stage on frozen inputs | All known signs preserved. 40 newly known records of one pair |
| [Numerical certificate](verify_crossing.py) | Recompute endpoint priors, directional gains, geometry and elimination independently of the generator | Ten vertices and all mask checks pass |

These tests challenge specific identities. The all-lift quantifier follows from the symbolic divisibility argument. Exhausting small inputs alone cannot justify it.

## What remains open

* The exact infimum of the price on this grid, even for group 354.
* A coefficient of three halves for arbitrary geometries, including the full-width two- and four-reader cases in this project.
* Whether the constructed restricted and covered tensors can be found or evaluated efficiently at useful dimensions.
* A mapping from this price order to operational decisions with incremental performance benefits against strong conventional methods. [The historical comparison](REPLAY.md#historical-evaluation-times) illustrates the risk of treating the two orders as interchangeable.
