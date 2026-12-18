# Why V6 could never separate the two rankings

**The two V6 score functions agree pointwise.** It takes no inference about performance and no assumption about how representative the test cases were. We audit the [frozen V6 version](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/90ec8c1bf306a4b9fc61a7eea06eef008b601479). In this release all V6 source and data files retain their original bytes. Only the top-level introduction, version index and checksum list change.

## What the manuscripts supply

The [Euclidean price theorem](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L10-L53) assigns a product of independent shared labels the price

$$
w=\sum_\nu W(P_\nu)\log_2 d_\nu .
$$

The normalized mean width $W$ of a segment is its length. In the plane it is half the perimeter of the convex hull. A singleton has width zero. This formula applies to the formal diagonal sharing tensors. It contains no memory bandwidth, latency or instruction count.

Use the [arithmetic manuscript's shared-label theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1862-L1910) at radix two. The [modular flat existence theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1177-L1184) supplies its geometric hypothesis. Write $Y=Z+L+G$, with $Z$ on the grid $2^{-b}\mathbb Z$, $G$ on $2^q\mathbb Z$, integer $b\ge0$ and $q\ge1$, and $\epsilon=\|L\|_F/\|Y\|_F$. For $\alpha=\log_2(1+3\epsilon)$, $\beta=b/(b+q)$ and $\theta=1-\alpha-\beta>0$ the theorem bounds the ordinary spectral price of the representative $Z$ from below. V6 uses a common bound $\chi$ on the positive excess prices of the two errors and an upper bound $\delta$ on $W(S)$. Its implemented estimate is

$$
A=\max\left(0,\ w-\frac{(\alpha+\beta)\chi+\delta\,h(\theta,\alpha,\beta)}{\theta}\right)
$$

where $h$ is Shannon entropy in bits. This describes `modular_lower` on validated inputs. The theorem supplies an inequality. An attained cost needs a construction or a separate equality argument. At nonpositive $\theta$ the code returns `None`. Treating it as a zero-cost solution would be an error. The manuscript permits setting $\beta=0$ for $G=0$, even without a grid requirement.

## Source and decision audit

| Location | Data in and result out | Decision and justification |
|---|---|---|
| [`width` and `estimate`](../planning/policy.py) | Dynamic labels, active requests and simulated warp sites give planar half-perimeters. Staging copies add 0.75 per cell. Multiply by four for 16 symbols. | Exact Euclidean formula on the declared formal labels. Treating these labels as independent and their positions as a surrogate for GPU traffic is a modeling hypothesis. Actual table cells are fixed and correlated. |
| [`exact_price`](../planning/prices.py) | The same $w$, a bounding rectangle, $q=26$, $b=0$, $\epsilon=0$, $G=0$ and $Z=Y$ return $w$. | Direct specialization of the inequality with equality independently known for $Y$. No residual or alternate lifts occur in this code path. |
| [`proposals`](../planning/policy.py) | Per-plan scores divided by their respective medians yield stable rankings. The combined score adds normalized hardware and geometry. | Conventional ranking heuristic. The hardware input never changes the arithmetic coefficients. Combined-with-arithmetic in the audit is a controlled substitution. |
| [`cut_prices`, `retain` and `guard`](../planning/screening.py) | Group counts, digit addresses and duplicate tests yield a candidate order or shortlist. | A line-specialization of Euclidean sharing and conventional reuse. No two-error arithmetic tests participate. |
| [`mathematical_controls`](../planning/sensitivity.py) | Integer-scaled toy matrices probe choices of $b,q,L,G$. | Diagnostic lower estimates only. The later V6 schedule ranking still uses `exact_price`. |
| [Score arithmetic](../scores/task.py) and [execution menu](../phase2/cases.py) | Integer lookups and a final reduction modulo $2^{26}$ give a score. | Conventional modular computation. A final score modulus supplies no decomposition for the auxiliary label tensors by itself. |

The [V6 audit](../planning/AUDIT.md) and [model definition](../planning/MODEL.md) describe the original planning assumptions in more detail.

## Equivalence and its limits

1. **Exact reconstruction.** Substitution gives $(\theta,\alpha,\beta)=(1,0,0)$, hence $h=0$ and $A=w$. All widths and costs are nonnegative. This identity holds for every implemented candidate, valid finite spread and trace. The scores are equal before rounding. Identical inputs to normalization and stable sorting preserve even the order within ties. The argument applies to any common deterministic downstream rule.
2. **Exact modular reconstruction.** For an integral target and $L=0$, the representative $Z=Y-G$ is integral. Tighten to $b=0$ even when the storage format permits fractional bits. For any such representative the arithmetic theorem gives $\mathcal P(Z)\ge w$. The minimum equals $w$ when $Y$ is a permitted choice. Individual representatives may cost more. Passing a loose $b>0$ can weaken the lower estimate without changing the actual tensor.
3. **Fixed nonzero parameters.** For the same valid $\delta,\chi,\epsilon,b,q$ across plans, the score is $[w-c]_+$ with $c\ge0$. It is nondecreasing and strictly increasing wherever positive. The floor can merge distinctions. In the special proportional case where both $\delta$ and $\chi$ scale with $w$, one obtains a nonnegative multiple of $w$. A zero median makes the original normalization undefined. No zero-median ranking was used.
4. **Changing parameters.** When the penalty varies with the plan, a reversal between two positive estimates with $w_P<w_Q$ requires and suffices that $c_Q-c_P>w_Q-w_P$. The formula has no general monotonicity in $w$ alone in this setting. A shared offset can already change a mixed score. With geometry 4 and 5 and hardware 11 and 8, the sum of median-normalized terms favors the second option. Subtract 3 from both geometry values and the first wins. Pure order stays unchanged. A common positive scale cancels.

## Two ways to misinterpret the bound

For a check with no floating-point decision threshold, [bounds.py](bounds.py) uses rational enclosures for logarithms. After reducing the argument to $[1,2]$ it sums 38 terms of $2\sum_{j\ge0}t^{2j+1}/(2j+1)$ with $t=(x-1)/(x+1)$. The omitted tail is at most $2t^{77}/(77(1-t^2))$. All lower and upper decisions in the [16 enclosures](results/lower_estimates.csv) have disjoint intervals across the compared layouts.

**A lower estimate can flip while a representative stays equally complex.** Consider two independent 4-symbol labels on $AB$ and $BC$. Put $(A,B,C)=(2,0,3)$ for P, $(0,3,6)$ for Q. Their exact prices are 10 and 12. Their widths are 3 and 6. The star centered at B has zero excess for both. The tensor has 16 unit entries and norm 4. Subtract $1/16$ on one support entry and $2^{26}$ on another to form the joint representative. The errors satisfy the grids with $b=4,q=26$. Every modified support entry remains nonzero. An invertible diagonal change of basis on the paired label at B recovers the target, so the true prices are still 10 and 12.

| Rule | P | Q | Smaller estimate |
|---|---:|---:|---|
| Exact or tight modular only | 10 | 12 | P |
| Numerical only | 8.8720 | 9.7440 | P |
| Both errors | 6.6143 | 5.2285 | Q |

**A lower estimate can also miss a real flip.** For a single 16-symbol label on the collinear triples $(0,51,102)$ and $(0,1,103)$, the center site again gives zero star excess. With $b=q=26$ and one grid step, the estimates are 203.99991 and 205.99991. They favor P. The [attainable optima](PROOF.md) are 402.51132 and 402.47661 and favor Q. Optimizing a weak lower bound can reward the loss of information in that bound.

## Frozen evidence

[replay.py](replay.py) regenerates inputs, tables and score hashes. It observes the unrounded argument and result of `exact_price` without editing V6. It also compares each stored score and ranking. For the live study V6 recorded the geometry and combined shortlists, with no live arithmetic policy. Here the full ten-way ranking for those inputs is reconstructed and the recorded shortlist memberships are checked. There is no independent arithmetic timing for that panel.

| Panel | Cases | Candidates | Unordered pairs | Ties | Disagreements |
|---|---:|---:|---:|---:|---:|
| Pilot | 8 | 80 | 360 | 26 | 0 |
| Expansion | 30 | 300 | 1,350 | 114 | 0 |
| Small confirmation | 48 | 480 | 2,160 | 162 | 0 |
| Large confirmation | 48 | 480 | 2,160 | 162 | 0 |
| Reconstructed live inputs | 36 | 360 | 1,620 | 108 | 0 |
| Total | 170 | 1,700 | 7,650 | 572 | 0 |

There were no pair changes at six-decimal rounding or at median normalization. [Per-candidate values](results/v6_candidates.csv) include both stable positions and tie-aware midranks. In the [pair file](results/v6_pairs.csv), −1 means the left candidate costs less, 0 denotes equality and +1 means the right costs less. `saved` refers to V6's six-decimal representation, reconstructed for the live rows. [Panel totals](results/v6_panels.csv) are deterministic counts. Uncertainty intervals would add no information about the algebraic identity.

**Diagnosis.** The arithmetic code was intentionally specialized to exact labels. Under those assumptions the implemented score loses every arithmetic correction. More workload diversity, more timing repetitions or a higher-precision sort cannot produce a distinct decision. A different admissible representation or objective is necessary. This conclusion leaves open the behavior of other ATG functionals and workloads with genuine numerical and modular errors.
