# V14 · What does a cheaper arithmetic representation buy?

**The new lower bound certifies more plans. The tested implementation gives no operational advantage.** Signed contractions let us bound arbitrary admissible tensors with overlapping consumers. The resulting intervals certify the original winner on 520 of 556 archived inputs in each ranking. In a separate two-label computation, ordinary bit packing dominates every tested reciprocal implementation under all 48 cost scenarios.

[Price bound](BOUND.md) · [V13 audit](AUDIT.md) · [Joint optimality](joint/README.md) · [Coefficient caps](CAP.md) · [CPU study](operations/README.md) · [Learned scores](SCORES.md) · [Applications](APPLICATIONS.md) · [Versions](../VERSIONS.md)

![Remaining open comparisons and the measured time ratio for the streamed code](comparison.svg)

## What was held fixed

[V13](../price_feasibility/README.md) used one global numerical and modular correction. Keep $Q=2^{26}$, the grid $1/Q$, modulus $Q$ and the exact local dimensions. If $Y$ is the original product of shared labels, the alternative is
$$
 Z=Y+F/Q+QH,\qquad F,H\text{ integral},\qquad
 \|F\|_F^2\le\|Y\|_F^2 Q^2/(Q^2-1).
$$
Feasible experiments require correct entrywise decoding by nearest rounding and reduction. Some lower bounds apply even without decoding. We minimize the supremum of ordinary planar spectral prices over these alternatives. The exact price of a 16-symbol label with sites $P$ is $4W(P)$, with $W$ equal to half the hull perimeter and the length on a segment. The [ordinary flat law and ATG two-error theorem](AUDIT.md) are inputs to the project. The extensions below are project derivations for review. The tensor powers used in price proofs concern a fixed mathematical tensor. Repeated neural queries do not supply those powers.

## Main results and limits

1. **Several local maps.** The [audit and extension](AUDIT.md) bound the saving by the largest marginal width of a marked occurrence plus $2^{-29}W(S)$. With up to seven marked labels the optimum is exactly that marginal width. Each label can be marked only once. A common set of other copies gives a short argument by coloring two independent sets.
2. **Arbitrary tensors.** [Signed contractions](BOUND.md) reduce general shared labels to two endpoints without an illegal consistency projection. Transport to a center is charged. This proves the diameter estimate on common-endpoint rays and a weaker radial bound on arbitrary hypergraphs. A three-site example shows that enforcing agreement can raise price from seven to eight.
3. **Joint coding.** For one bit on $ABC$ and another on $AB$, the [unrestricted optimum](joint/UNRESTRICTED.md) is $\min(W(ABC),2|AB|)$. Two eliminations check 617,153 residuals. A separate proof covers all modular lifts. [Local permutations and scalings of products](joint/MONOMIAL.md) also cannot beat the best one-bit split on any dyadic hypergraph. Arbitrary 16-symbol multi-consumer tensors remain open.
4. **Finite arithmetic.** For the identity of even square dimension $D=s^2$ from 4 through 4,096, the [minimum magnitude cap](CAP.md) is $Q-(s-1)/Q$ to lose one rank and $Q$ to halve rank. The analogous threshold for the full V13 challenge remains open in the last half-unit. The [width study](operations/WIDTH.md) distinguishes 26 fractional bits, 53 scaled coefficient bits and 60 scaled product bits.
5. **Actual outputs.** The [CPU study](operations/README.md) includes local copies, return paths, setup, final multiplication, width errors and conventional alternatives. Network times are modeled. [One paired lookup](SCORES.md) is exact through 6,897,664 signed score outputs. Two independent changes at the same radix fail on 3,106,934. A conventional joint grouping works. The [application screen](APPLICATIONS.md) finds no basis to resume GPU work.

## Unrestricted panel

| Ranking | V13 open pairs | Newly preserved | Newly reversed | Still open | Winners certified, V13 to V14 |
|---|---:|---:|---:|---:|---:|
| Ordinary price | 6,653 | 4,004 | 0 | 2,649 | 179 to 520 |
| Combined with archived hardware score | 4,823 | 3,847 | 0 | 976 | 360 to 520 |

Each ranking has 25,020 pairwise comparisons. Every remaining open pair received a stronger lower bound. No new feasible upper endpoint was used for these comparisons. The same 36 inputs still admit `g64` and `g256` as potential winners. The [24 constructed switches](../price_feasibility/CHALLENGE.md) belong to a separate search. They remain certified and can all be reproduced by conventional pairing.

[Technique ablations](results/coverage.csv) · [Candidate bounds](results/plans.csv) · [Signs and winners](results/signs.csv) · [Price priorities](results/price_open.csv) · [Combined priorities](results/mixed_open.csv) · [Column definitions](BOUND.md#fixed-evaluation-panel) · [Independent checks](results/summary.json)

## How the arguments connect

![Theorem dependencies and the separate finite computation tests](dependencies.svg)

## Reproduce

Use Python 3.10 or newer with NumPy and assertions enabled. Run from the repository root. The first command replays the whole V14 study. The remaining commands isolate checks or record new CPU timings.

```sh
python -B unrestricted/run.py
python -B unrestricted/independent.py
python -B unrestricted/joint/run.py
python -B unrestricted/operations/run.py
python -B unrestricted/operations/run.py --measure new-cpu-trials
```

The [runner](run.py) compares regenerated tables and diagrams byte for byte. Raw timings and allocator peaks are preserved while the derived comparisons are recomputed. The [independent verifier](independent.py) uses the original histograms, a separate decimal calculation and the V13 endpoints. The two exact elimination tests use a common enumeration with independently evaluated conditions. These checks complement the proofs. They are internal checks, with no external peer review or priority claim.

## Questions for mathematical review

* Can one bound the price of preserving multiple consumers more tightly than keeping two endpoints at a time? An answer could decide the 36 outstanding winners.
* Does one-bit optimality survive arbitrary sums and cancellations beyond the binary overlap? [Review questions](AUDIT.md#questions-for-independent-review) identify further gaps in the local-map argument.
* Can the sharp half-rank cap be converted into an ordinary price bound for the full trace when only a small price decrease is required?
* Can a constrained linear interface benefit after charging word width, parity, local storage and the best conventional code? A concrete device model would have to meet the [decision criterion](APPLICATIONS.md).
