# Retrospective check of the original matrix-chain planner

The wire score changed which plans were considered on **3 of 9 shapes**. Once tuning was applied, both selectors chose the same executable path on **35 of 36 archived cases**. The one different choice favored the conventional control.

| Original run | Same static choice | Same two-plan shortlist | Same tuned winner | Volume time / wire time |
|---|---:|---:|---:|---:|
| FP32, seed 1729 | 6/9 | 6/9 | 9/9 | 1.000 |
| FP32, seed 1730 | 6/9 | 6/9 | 9/9 | 1.000 |
| FP32, seed 1731 | 6/9 | 6/9 | 9/9 | 1.000 |
| FP16, seed 1729 | 6/9 | 6/9 | 8/9 | 0.971 |

The final column is the geometric mean across nine ratios of held-out median times. Values above one favor wire scoring. The FP16 Five projections case took 50.50 µs with the volume-selected order and 66.00 µs with the wire-selected order. Identical paths share one recorded median, giving exactly 1 by construction. The 36 cases reuse the same nine shapes. This descriptive replay provides no independent replication of the one differing FP16 result.

## What was held fixed

[legacy_check.py](legacy_check.py) uses the [original optimizer](atg_gpu/optimizer.py). It replaces only the wire score with the sum of temporary element counts. Both rules use the same 256 MiB temporary budget, 10% MAC window, tie breaks and fallback order. The static choice directly minimizes the chosen score within the window. The tuned shortlist always includes the minimum-MAC plan, then fills one additional slot. The volume shortlist happened to coincide with the original conventional shortlist in all cases. Every candidate therefore had an archived matched observation.

The script verifies the original shortlist, static choice and matched wire winner. It replays the original winner rule on the common calibration observations, then looks up the selected plans on separate held-out inputs. No missing timings were estimated. The ratios exclude planning and API checks. These historical data remain separate from the neural study. The experiment tests a scheduling heuristic without any modular arithmetic.

## Reproduce

Run `python -B legacy_check.py` in this directory with PyTorch installed. The script uses [the archived input subset](results/legacy_inputs.csv) and writes [the per-case comparison](results/legacy_check.csv). It needs no GPU or network. To rebuild the input subset with the original sibling folder present, run `python -B legacy_check.py --extract ../atg_gpu/measured`. Each input row includes the original results.json SHA-256, dimensions, batch, per-case seed, candidate lists, matched tuning samples and recorded held-out plan medians.
