# Retrospective check against V14

**No discrepancies** in the 14 printed rows, the 96-case counterfactual or the control. This reconstruction was exploratory. It motivated a separate [controlled experiment](ENGINEERING.md). The archive changes seeds with query count and does not identify the effect of size alone.

## Join and checks

[retrospective.py](retrospective.py) verifies the 782-file baseline and regenerates 556 inputs, integer tables and references. It matches the recorded hashes for 170 timed cases, 384 additional CPU-generated inputs and two constructed swaps. It checks 1,870 output-check rows and 37,400 event records, including the separate byte kernel. Trial keys use panel, case, trial and plan. Permutation positions are independently unique. Timing summaries are joined to unique panel, case and plan keys. Metadata checks cover depth, count, generator and seed.

From 5,560 candidate scores the program reconstructs both 45-comparison exact orders on every case. It derives all surviving candidates from the [V14 signs](../unrestricted/results/signs.csv) in the [original pair order](../price_feasibility/results/pair_key.csv). The two rankings have the same 36 unresolved winners. All are at depth 8, with 22 pairs inputs and 14 repeat256 inputs. Only `g64` and `g256` remain. The three direct plans `g64`, `packed` and `g256` have identical recorded hardware scores within each of those cases. Their respective block sizes are 64, 128 and 256.

## Reconstructed table

Entries are device microseconds per batch. Medians use trials 5 through 19 inclusive, counting from zero. The exact winner minimizes the original ordinary price. Fastest covers all ten packed schedules. Ties are evaluated at the recorded precision. The additional 22 unresolved inputs have no archived GPU timings.

| Panel | Case | Pattern | Seed | Queries | Exact | g64 | packed | g256 | Fastest |
|---|---:|---|---:|---:|---|---:|---:|---:|---|
| expanded | 10 | pairs | 901 | 65,536 | g64 | 8.600 | 8.484 | 7.738 | g256 |
| expanded | 11 | pairs | 1009 | 65,536 | g256 | 8.414 | 8.604 | 7.766 | g256 |
| expanded | 13 | repeat256 | 1009 | 65,536 | g64 | 7.424 | 7.478 | 7.288 | g256 |
| confirm_small | 16 | pairs | 1531 | 8,192 | g64 | 2.862 | 2.862 | 2.944 | g64 = packed |
| confirm_small | 17 | pairs | 1621 | 8,192 | g256 | 3.008 | 2.880 | 2.986 | packed |
| confirm_small | 20 | repeat256 | 1531 | 8,192 | g64 | 2.546 | 2.432 | 2.624 | packed |
| confirm_small | 21 | repeat256 | 1621 | 8,192 | g64 | 2.560 | 2.432 | 2.688 | packed |
| confirm_large | 16 | pairs | 2027 | 131,072 | g64 | 14.790 | 14.936 | 12.526 | g256 |
| confirm_large | 17 | pairs | 2111 | 131,072 | g256 | 14.560 | 14.564 | 12.604 | g256 |
| confirm_large | 20 | repeat256 | 2027 | 131,072 | g64 | 11.396 | 11.734 | 11.130 | g256 |
| confirm_large | 21 | repeat256 | 2111 | 131,072 | g256 | 11.644 | 11.900 | 11.566 | g256 |
| live | 12 | pairs | 4213 | 65,536 | g64 | 9.036 | 9.296 | 8.392 | g256 |
| live | 13 | pairs | 4703 | 65,536 | g256 | 9.466 | 9.622 | 8.624 | g256 |
| live | 14 | pairs | 5479 | 65,536 | g64 | 26.044 | 25.820 | 23.054 | g256 |

An outside control contradicts a universal large-batch rule. On `expanded` case 12 at 65,536 queries, `g64` took 6.910 µs and `g256` took 6.9220001 µs.

## Value of perfect information on eight choices

Start with the no-probe exact-price winner for each of 96 original confirmation cases. Only for the eight unresolved cases, replace its time by the smaller of the two surviving held-out medians. Leave the other 88 alone. There are two changes, both from `g64` to `g256` in `confirm_large`.

| Case | Old time, µs | Hindsight time, µs | Enters 5% band |
|---|---:|---:|---|
| 16 | 14.7900004 | 12.5259999 | Yes |
| 20 | 11.3960002 | 11.1300005 | Already inside |

The geometric mean of original time divided by hypothetical time across the **96** cases is **1.0019786534×**. The count within 5% of the ten-plan best rises from **63 to 64**. A separate [decimal calculation](independent15.py) recomputes this directly from the V6 trials. This is an optimistic ceiling on that specific intervention with hindsight. It says nothing about other kernels, new data, multi-probe policies or different objectives.

The [new mathematical bound](TRACES.md) now removes the ambiguity on all eight. Each retains its original exact winner. The realized effect on this fixed policy from resolving those comparisons is therefore **1.00000×** with the count unchanged at 63. No new execution is needed to establish this identity.

[All 36 cases and hashes](results/archive/open.csv) · [All 556 joins](results/archive/joined.csv) · [Candidate records](results/archive/plans.csv) · [All 96 decisions](results/archive/counterfactual.csv) · [Audit summary](results/archive/summary.json)
