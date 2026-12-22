# What changed in the frozen decisions?

**One previously unresolved input and plan pair now has a strict order.** On group 354, g64 has the smaller mathematical price. No previously established order or winner changes. The fitted rule already certified its first choice.

[Interval changes](results/interval_changes.csv) · [All new comparisons](results/new_comparisons.csv) · [Grouped pairs](results/new_pairs.csv) · [Remaining uncertainty](results/remaining.csv) · [Replay code](decisions.py)

## What stayed fixed

The [V16 score definition](../v16/DECISIONS.md) and V15 observations are unchanged. V18 reconstructs the histograms from the pinned archive and checks the V17 interval floors and summary tables before using the new bounds. For a plan with an applicable coefficient $a$, the new floor is the greater of the old floor and $L-\lceil aW\rceil$. Here $L$ is a lower integer enclosure of the label price and $W$ an upper integer enclosure of the width. The feasible upper endpoint stays fixed. Each unit is $2^{-92}$, and each price gets a separate allowance $P=\lceil 2^{92}/2{,}000{,}000\rceil$.

The price-only policy compares these intervals. The combined and fitted policies retain their original normalized extra scores and use both endpoint medians to bound the score differences. Identical histograms retain shared prices. A known order must survive every stage. Every change from unknown to known is checked again with [the separate V17 difference calculation](../v17/check_changes.py). The five selection blocks determine the conditional three-probe outcome. No evaluation timing enters this calculation.

## The last first choice

For g256 against g64 the two hardware terms are identical. Both the price-only and combined policies therefore use the same sufficient inequality,

$$
 L_{256} - U_{64} - 2P - \lceil a W_{256}\rceil>0.
$$

The largest passing coefficient is exactly $1899185083804987478632759867/1261886400478870353690483088$, about $1.505036493843083$. The remaining eight plans already have padded lower endpoints above the padded g64 upper endpoint. A positive margin below proves the order. A negative value leaves it unresolved by that test.

| Argument | Coefficient | Padded margin |
|---|---:|---:|
| V17 | 1.509689625389694 | −0.007114710606 |
| V18 finite, 16,384 copies | 1.504979143818226 | +0.000087689081 |
| V18 subset | 1.500950823505726 | +0.006247053579 |
| Three halves for reference | 1.5 | +0.007700877528 |
| V18 grid | 1.499815694790056 | +0.007982683065 |

[Exact margins](results/margins.csv) · [Finite margins](results/finite.csv) · [Group 354](results/group354.csv)

The 40 new records are ten cases of the same prefix, two score policies and two probe budgets. The subset step suffices for all 40. The directional argument improves the lower price further on 856 plans with no extra pairs resolved. The [ablation](results/ablation.csv) also passes with V17's original ternary parameters and the new subset construction.

## Across all inputs

Of 8,440 candidate intervals, 6,213 have a common reader and 5,999 have $A$ as the sole common reader. V18 updates only the latter eligible set, improving 5,935 floors. The count with a proof coefficient of at most three halves rises from 512 to 1,368. The [coverage table](results/coverage.csv) distinguishes these populations and the optional off-line point. Eighty-eight such plans receive the directional improvement.

All 50,040 archival pair checks and all 648,000 fresh pair checks are repeated. The [archive](results/archive_summary.csv) retains all 556 certified first choices per policy and the same unresolved pairs. The [fresh panel](results/fresh_summary.csv) comprises 2,400 cases across 288 prefixes.

| Policy | First choices V17 to V18 | Ordered first three V17 to V18 | Three-probe winners V17 to V18 |
|---|---:|---:|---:|
| Price only | 287 to 288 | 279 to 280 | 281 to 281 |
| Combined | 287 to 288 | 284 to 285 | 285 to 285 |
| Fitted | 288 to 288 | 287 to 287 | 288 to 288 |

Counts are prefixes with every corresponding case certified. All three policies now certify every first choice at both budgets. The ordered lists and probe outcomes remain partially open. These are deterministic checks on fixed evidence. The 40 records do not represent independent statistical trials.

## Historical evaluation times

Only after the interval replay, [the code](decisions.py) recomputes the 15-block evaluation medians for the ten cases and checks them against [the earlier table](../v16/results/group354.csv). The g256 median was lower in **nine of ten**. All ten use the same prefix, and g64 wins the mathematical price comparison in all ten. This result neither estimates hardware performance from tensor price nor demonstrates a faster inference algorithm. There are no new GPU measurements.
