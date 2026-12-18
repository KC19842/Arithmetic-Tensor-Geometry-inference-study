# V7B · Arithmetic separability

**For V6 the equality is forced by the formula.** For a different error contract there are strict, independently checkable reversals. The original arithmetic lower estimate is unreliable as a ranking objective. The new proofs certify optima under stated conditions. Strong conventional constructions find the same winning examples.

[Audit of the V6 formula](AUDIT.md) · [One-step proof](PROOF.md) · [Rank and decoder proof](RANK.md) · [Offline calculator](explore.html) · [Raw evidence](results)

![Smallest strict three-site reversal and a separate 14-channel rank result](comparison.svg)

## What changed mathematically?

V6 priced a fixed auxiliary tensor with exact labels. Here a placement can choose a different representative that is recoverable under an explicit error contract. At fixed grid and modulus, the four regimes separately permit no error, a small numerical error, an integer modular correction or both.

- On two sites the matrix with rows (1, 4) and (1/4, 1) has determinant zero. It is within a quarter unit of the identity after removing one multiple of four. Neither single-error regime admits rank one at this budget.
- On three sites at coordinates (0,2,4) and (0,1,5), the binary target costs 4 versus 5 in each of the first three regimes. With both errors, the optima are 2 versus 1. The lift can separate one site and keep only the closest pair coupled. The sign of the preference reverses. This is the smallest strict placement reversal for one nontrivial shared label on integer sites with common parameters.
- The [one-step proof](PROOF.md) uses balanced projections of genuine tensor powers and the [arithmetic congruence theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910) to rule out any cheaper representative for the specified family. This is an additional derivation. No claim of external review or priority is made.
- A separate reduction of the decoded 16-symbol identity invokes the manuscript's [two-error rank bound](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L424-L440) directly. It proves a minimum linear dimension of 14 with five fractional bits, modulus $2^{26}$ and round-and-reduce decoding on every four-bit input vector. An exact factorization attains 14. A conventional determinant proof certifies the same lower bound. Packing with a different decoder needs only two 32-bit words.

## Evidence at a glance

| Question | Result | Reproducible artifacts |
|---|---|---|
| Did V6 ever differ before sorting? | 1,340 saved candidates plus 360 reconstructed live candidates. Zero disagreements in 7,650 pair comparisons, including 572 ties. | [Candidates](results/v6_candidates.csv) · [Pairs](results/v6_pairs.csv) · [Replay](replay.py) |
| Can the theorem estimate itself reverse? | Yes. A two-label example reverses its estimates while its actual representative prices stay fixed. The converse also occurs. | [Exact enclosures](results/lower_estimates.csv) · [Method](bounds.py) |
| Does a smaller admissible solution actually exist? | Yes. All 65,792 binary two- and three-site residues at scaled modulus four were enumerated. A separate search evaluated 832,552 integer representatives across seven precision pairs. | [Optima](results/small_optima.csv) · [Residuals](results/small_residues.csv) · [Pivot check](results/small.json) |
| Does balancing work entry by entry? | 13,844,032 integer entries across 20,284 projected tensor tests. Powers two through six and up to four symbols. | [Checks](results/power_checks.csv) · [Finite bounds](results/power_limits.csv) |
| Does the line shortcut agree with enumeration? | 105,808 choices on 2,024 placement and alphabet cases. Every optimum agrees. | [Line enumeration](results/line_search.csv) · [Code](experiments.py) |
| What changes under precision or magnitude limits? | 352 ablation rows. The single-step reversal disappears at insufficient fractional precision or below the wrap magnitude. | [Precision](results/precision.csv) · [All regimes](results/regimes.csv) · [Individual plans](results/placements.csv) |
| Does conventional completion miss an optimal price? | No differences in 10,656 comparisons. There are 888 cases with a strict improvement over the unsplit target, all matched. | [Construction](conventional.py) · [Comparisons](results/completion.csv) |
| Can larger budgets produce a different threshold? | At 26 modular bits, two fractional bits require 13 unit changes for the first rank loss when there are enough symbols. | [Exhaustive residuals](results/rank_shells.csv) · [Constructions](results/cycles.csv) · [Path plans](results/path_plans.csv) |
| Can exact lookup recovery still fail in a score pipeline? | Yes. The quarter-step control failed on 6,580,262 of 6,684,672 CPU score queries. Both validated readouts and ordinary packing matched every reference. | [Factors](results/matrices.csv) · [Digit vectors](results/readout_tests.csv) · [Scores](results/score_replay.csv) |

These counts are deterministic checks. They do not estimate population success rates. The general lower bounds rely on mathematical arguments. No GPU work was used to produce this evidence.

![Minimum spans for each alphabet size and finite-power convergence of the proof](scaling.svg)

The [threshold scan](results/minimal_spans.csv) orders exponentiated costs by bounded integer roots and integer powers. It checks spans in increasing order for the best possible contrast at each original span. The most balanced first triple maximizes its mixed optimum. A second triple one unit longer with one unit of separation minimizes the competing optimum, which is nondecreasing with span at fixed closest gap. For the spectral expression this follows by differentiating $w\log_2(d-2+2^{m/w})$ at fixed $m$. The derivative is the entropy of the normalized weights $1,\ldots,1,2^{m/w}$, hence nonnegative. The path statement follows immediately from its formula. The figure's second panel shows certificate convergence, with no extrapolation of latency.

## What the independent checks cover

[small.py](small.py) compares every residue class of a 2-by-2 or 2-by-4 matrix modulo four with all outer products of residue vectors. For other powers of two it removes common factors of two from the matrix and modulus. With an odd pivot, proportional rows modulo the reduced modulus are necessary and sufficient for a rank-one integer lift. The code then finds actual integer tensors attaining all computed singleton-cut ranks simultaneously. The finite box uses multipliers −1, 0 and 1 of the larger of the grid scale and modulus in unscaled coordinates. The unbounded residue obstruction supplies the lower bound. The box alone would only be an upper-bound search.

[rank.py](rank.py) uses a different elimination procedure for higher-dimensional examples. It also computes exact rational ranks, checks primitive residual patterns and tests disjoint chains. [height.py](height.py) examines every sign pattern for the two-chain minimum-budget case. The proofs explain where those calculations extend to all integer lifts.

[conventional.py](conventional.py) constructs exact rank-one completions using a two-by-two determinant test, enumerates all splits and scores the explicit choices by the ordinary Euclidean direct-sum rule. It shares the price representation and width routines with the main solver. It does not use the arithmetic lower bound to choose a candidate. Its agreement isolates the proof contribution from any discovery advantage. The comparison spans 218 integer line placements and four rectangles, six precision and alphabet settings, two cap settings and all four error regimes.

## Reproduce offline

From the repository root, use Python with NumPy. The reference run used Python 3.15.3 and NumPy 2.5.5. All inputs are included. No image downloads, device software or training runs are required.

```sh
python -B separability/run.py
python -B separability/run.py --out rerun/phase3-fresh
```

The first command recomputes all tables, summaries and both vector figures under a temporary directory and compares their bytes with the release. The optional second command writes fresh evidence under an unused path. Use the recorded environment when comparing floating-point serialization across platforms. Rational comparisons, exact ranks and integer identities do not depend on tolerance choices.

Open [explore.html](explore.html) locally to change coordinates, alphabet, grid, modulus and magnitude cap. The calculator runs offline. With Node installed, `node separability/check_ui.mjs` checks all threshold rows and the four presets. The same test can be added to the default runner with `--ui`.

```python
from separability.solver import Contract, optimum, compare, witness

c = Contract(d=2, b=2, q=2, mode="joint")
p = optimum((0, 2, 4), c)
q = optimum((0, 1, 5), c)
assert compare(p[1], q[1]) == 1  # Q has smaller price
z, l, g = witness(3, c, q[0])       # sparse integer numerators with denominator 4
```

The [solver](solver.py) accepts distinct integer line sites or planar sites whose subset hulls have integer edge lengths and integer half-perimeters. This implementation restriction keeps the order test exact. The one-step proposition is stated for general Euclidean placements. Unresolved numerical intervals raise an error.

## Limitations and research decision

The rank theorem certifies a restricted task with a nonlinear decoder. Existing V6 cell reads have no demonstrated need for a low-rank linear identity before decoding. The two chains achieve the minimum rank, but the materialized integer matrix needs an entry of magnitude at least $2^{35}$ at the minimum error budget. The 32-bit factors allow a modular evaluation. A separate rank-15 construction respects the signed materialization cap at a larger budget. Whether rank 14 is attainable with that cap and a larger allowed error remains open here.

The exact formulas give a reason to study arithmetic feasibility on a workload with an independently required linear interface and a well-defined decoder. The GPU implementation remains paused. A new experiment would need an actual constrained interface, a cost model validated against the target resource and a reason ordinary packing or conventional rank analysis cannot meet the same objective as cheaply.
