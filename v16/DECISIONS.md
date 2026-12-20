# Applying the price bounds to the frozen decisions

The unit is $2^{-92}$ in ordinary price. All floors are rounded downward, all feasible endpoints upward. For each plan retain the largest of the V14 floor, the published V15 floor and the new applicable floors. The feasible upper bound remains the same single-label split as in V15. Add a half-millionth allowance per price rounded up to an integer number of units. Exact ties from identical histograms share the same unknown price.

## Evidence and checks

Before extending the archived snapshot, the six V15 programs `pin.py`, `triangle.py`, `filter15.py`, `fresh_filter.py`, `independent15.py` and `selector.py` reproduced their stored reference files. The optional `--baseline` command repeats this in temporary directories. The frozen ZIP contains 875 files including its manifest. The baseline extractor checks the older manifest before running the six programs. No historical GPU measurement is repeated.

[geometry16.py](geometry16.py) reads the original histogram types and the saved V14 floors, reconstructs all 8,440 V15 intervals with integer square-root bounds, and requires equality on the stored endpoints. [validate.py](validate.py) recomputes the nominal and feasible values at 80 decimal digits, checks all 33,000 equal arithmetic and Euclidean feature pairs, and verifies the selection medians and identities against separate engineering tables. The default run uses the recorded histograms. The optional V15 replay also reconstructs the fresh histograms from the original inputs. The six checks are a targeted baseline replay, with no claim to have executed every older experiment.

[compare.py](compare.py) checks each pair of the ten plans. For a fixed extra normalized score $e_i$ the sign is the sign of

$$ P_i-P_j+(e_i-e_j)\operatorname{median}(P). $$

The median is positive. Use both endpoint medians, choosing the unfavorable one for each direction. Hardware scores use their decimal rational values. The fitted costs use the exact rational values of the stored binary64 numbers. The predeclared fitted rule depends on the probe budget. The nominal list must exactly match the released one before checking robustness. Each step of an ordered list must be ahead of every remaining candidate. A certified tie uses the original stable index order.

The three-probe outcome is conditional on the original medians of the **five selection blocks**. An ordered three that is fixed suffices. Otherwise force the winner into the three by showing it precedes at least seven plans. Eliminate those that already follow three. The stored winner must beat every other possible member on the selection median, with a proved earlier position required to resolve a tie. No held-out timing determines a certificate.

## Results

[Applicability](results/applicability.csv) · [All price intervals (ZIP)](results/intervals.csv.zip) · [Pair key](results/pair_key.csv)

| Panel | Inputs | Plans | Common reader | Stronger floor vs V15 | Loss certified at most $3/2$ by shape |
|---|---:|---:|---:|---:|---:|
| Archive | 556 | 5,560 | 4,197 | 4,180 | 334 |
| Fresh prefixes | 288 | 2,880 | 2,016 | 2,009 | 128 |

All 6,189 new floors also improve on the collision-free count-only floor. The other 24 common-reader plans already enjoy a stronger prior bound. No new bound is imposed on the 2,227 plans lacking a common reader. The replay is deterministic, so these counts carry no sampling interval.

[Archive records](results/archive.csv) · [Archive summary](results/archive_summary.csv) · [Pair changes by stage](results/archive_changes.csv)

| Archive objective | Open pairs out of 25,020 | Winner fixed | Ordered three fixed |
|---|---:|---:|---:|
| Price | 56 | 556 | 547 |
| Hardware plus price | 116 | 556 | 506 |

The ordered three for the archive are computed from the nominal rankings. There is no new archived probe policy. Neither the polynomial stage nor the full V16 stage changes a single V15 sign or order certificate. The explicitly counterfactual `if_three_halves` column would resolve five additional price pairs and three additional combined pairs, fixing two and one additional ordered triples respectively. No archived winner would change.

[Fresh summary](results/fresh_summary.csv) · [Per-prefix status](results/fresh_by_group.csv) · [All 14,400 policies (ZIP)](results/fresh.csv.zip) · [Unresolved lists](results/unresolved.csv) · [Changes by stage](results/fresh_changes.csv)

Each fresh prefix has five sizes and one or two tails. Each of 32 seeds contributes nine prefixes. Group counts require unanimous certification within a prefix. The 288 prefixes share seeds, so they are not 288 independent seed draws. The 2,400 rows describe repeated decisions. The primary subset has 64 prefixes and 320 decisions.

| Policy | First, prefixes | Ordered three, prefixes | Outcome, prefixes | First, cases | Ordered three, cases | Outcome, cases |
|---|---:|---:|---:|---:|---:|---:|
| Price | 287 | 278 | 280 | 2,390 | 2,310 | 2,363 |
| Hardware plus price | 287 | 284 | 285 | 2,390 | 2,365 | 2,383 |
| Fitted plus price | 288 | 287 | 288 | 2,400 | 2,398 | 2,400 |

On the primary subset the corresponding prefix counts are 63, 63, 64 for price and hardware plus price and 64, 64, 64 for the fitted rule. All 320 primary three-probe choices remain fixed. The two open fitted orders, 2883 and 2888, share one prefix and have fixed outcomes.

**Changed decisions under V16** are zero in each category. **Newly certified decisions under V16** are also zero. Both results follow from direct comparisons of the two sign vectors, list prefixes and final outcomes on the same inputs. An uncertified ordering might still agree with the nominal one.

Under the hypothetical $3/2$ assumption alone, both price-based first choices would be fixed for all 288 prefixes. The ordered-three counts would be 280, 285 and 287 and the conditioned outcome counts 281, 285 and 288. Only prefixes 141 and 354 appear in that fresh change file. The hypothetical comparison concerns certification of existing choices. It would not switch the selected plans.

## One undecided prefix

[Exact margins](results/margins.csv) · [Selection medians](results/selection_medians.csv) · [Held-out medians for group 354](results/group354.csv)

The `g256` histogram has 96,784 assignment bits, including 1,184 bits observed at multiple remote sites. A top remote reader misses labels worth at most 0.945 full widths per bit. Its relay parameters satisfy $a\le0.714$, $s\le0.573$. In all ten cases the hardware terms of `g64` and `g256` coincide. Eight alternatives are excluded from first place. The two remaining intervals overlap.

Let $z$ equal the integer nominal `g256` lower endpoint less the feasible `g64` upper endpoint and both padding allowances. For the relevant range of $c$, the padded margin is $(z-\lceil c\Delta_{\rm hi}\rceil)/2^{92}$. The exact strict test is $c\Delta_{\rm hi}\le z-1$ in integer units. The cutoff before the ceiling is 1.505036493843082959. This is a sufficient test.

| Bound | Coefficient used, displayed | Padded margin |
|---|---:|---:|
| V15 | 1.585000000 | −0.122265446328 |
| Collision-free count | 1.584962501 | −0.122208109347 |
| V16 geometry | 1.581517710 | −0.116940970493 |
| Hypothetical target | 1.500000000 | +0.007700877528 |

## Hardware stopping rule

[retrospective.py](retrospective.py) reads the **15 evaluation blocks** only in a separate analysis after the decisions have been certified. It recomputes each of the [2,400 case medians and best-in-menu choices](results/held_out.csv). An ideal chooser inside the ten plans, with zero setup cost, has a geometric-mean ratio over the fitted zero-probe rule of **1.003848596435×** on the 320 primary cases and **1.006875265192×** on all confirmation cases. Both comparisons against 1.03 are also tested with exact rational products. These ceilings are specific to the frozen menu and recorded medians.

The 256-thread plan was faster in nine of the ten group 354 cases. Switching all ten, leaving the other 2,390 cases untouched, gives 1.000241169492× overall. Hindsight restricted to the nine favorable cases gives 1.000279170459×. These figures describe recorded device timing without selection costs. They do not follow from geometric price.

Keep reciprocal CUDA paused. Reopening requires a realizable arithmetic representation on a specified workload, a physical resource saved, charged decoding and transfers, a conventional packing comparison under the same quality constraints, and credible room above the required effect before collecting new timings.
