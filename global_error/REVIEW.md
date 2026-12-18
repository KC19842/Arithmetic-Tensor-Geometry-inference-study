# Review guide

This checklist describes mathematical and computational checks that readers can perform independently. The new arguments have not received external peer review.

## Highest-value questions

1. **Global bound.** In [the proof](BOUND.md) the integral part receives the modular lower bound before the numerical error is added back. Check the direction of the sum inequality, the shared scale $W(S)$ and the distinction between an infimum and every feasible tensor. A proposed counterexample must respect the global grid and budget.
2. **Ties and rounding.** Check whether two tied plans have identical supports with multiplicity, up to permutation. Verify the full-site hull in the presence of staged copies. Confirm each price interval stays inside the same rounding cell and the normalized scores agree after exact cross multiplication. The two programs use different geometric precisions and logarithmic estimates.
3. **Two-label lower bound.** In [the derivation](TWO_LABELS.md) the common site holds the full pair. Row rank alone does not evaluate a general three-site spectral price. Check the pivot degeneration, polynomial interpolation on genuine tensor powers, and readability of the row index at both extreme sites. The construction needs the same change of basis for all affected columns.
4. **Comparison with a path.** The two algorithms solve different objectives. Compare conventional elimination using the same row prices before drawing any conclusions from the path disagreement.
5. **Scope.** A budget relative to the whole input norm can be exponentially larger than the sparse budget tested here. Any transfer to inference needs a real encoding, an error proof for the final score and resource accounting.

## Reproduction map

| Claim | Generator | Independent check | Records |
|---|---|---|---|
| All trace orders | [certify.py](certify.py) | [independent.py](independent.py) | [Panel counts](results/panels.csv), [pair signs](results/pairs.csv) |
| Reversals and minimality | [chain.py](chain.py) | [Integer root comparisons](exact.py) | [Triples](results/triples.csv), [classes](results/classes.csv), [minimality](results/minimality.csv) |
| Finite lifts and coordinate patterns | [exact.py](exact.py) | Adjugate identities, determinant expansion, matching and majorization tests | [Lifts](results/finite_lifts.csv), [patterns](results/edge_checks.csv) |
| Parallel placement threshold | [chain.py](chain.py) | Integer powers at the first crossing and previous length | [Scaling](results/scaling.csv) |

The candidate files record $w$ in millionths. `global_floor` is the integer part of $w/W(S)$. `safe_log2_K` and `group_safe_log2_K` are base-two exponents of sufficient absolute error budgets from the two bounds. `gap_units` and `full_width_hi_units` use units of $2^{-92}$. The [catalog](../trace_study/results/catalog.csv) defines `group_id`. The signs in [pairs.csv](results/pairs.csv) read left to right in the order of [pair_key.csv](results/pair_key.csv). A less-than sign means the left candidate is cheaper. In [class_pairs.csv](results/class_pairs.csv) the corresponding sign is −1.

When reporting a discrepancy, include the exact revision, command, panel and candidate identifiers or the explicit $(d,K,A,B,C)$ values. State the numerical and modular grids separately.
