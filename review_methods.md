# Independent AI technical review of the inference benchmark

This is an AI methods check of the supplied study and its same-machine replication. It carries no human peer review or external endorsement. I inspected the timing, planning, caching and analysis code and ran CPU checks. I did not rerun CUDA, inspect raw GPU logits or independently establish when the protocol was frozen.

**Assessment.** The evidence supports a narrow negative result for attribution. The geometric and conventional size rules chose the same order, 3201, for this classifier. Both used the very same captured callable with separate caches. Their ratio measures timing variation on that path. It cannot establish a unique speedup or prove equivalence across other architectures.

## Evidence checked

- Both datasets together contain 32,400 main and 3,840 supplemental timed streams. Separate CPU calculations from the trial files reproduced all 1,428 aggregate rows, including setup-adjusted point estimates, and all 144 supplemental comparison rows. The paired estimates and 4,000-resample percentile endpoints agreed within a relative tolerance of 10⁻¹².
- Using the local MNIST test archives, supplied stream generators and frozen models on CPU, I matched all 30 main and eight supplemental trace digests and the reference correct counts in both datasets. Raw per-image GPU outputs are unavailable for independent error calculations.
- Randomized complete blocks, identical traces within comparisons, fresh response caches, synchronized host outputs and quality checks outside timing are strengths. Separating the repeated runs avoids treating reused examples as new evidence.

## Findings and proposed fixes

**Major for attribution.** In `planning.choose`, enabled arms call `arithmetic_gate(None)`. The reported abstention cannot change the selected path. Describe the neural test as timing an eligibility check only. A claim about arithmetic acceleration would require an eligible model, an implementation that acts on the result and an equal-quality comparator.

**Moderate for interpretation.** The native-to-selected gain is concentrated at batches 16 and 64. At batch one, D−G/D was 0.971 and 1.022, with both original intervals spanning one. In the partial-overlap replication at batch 64, E/Hidden was 0.975 [0.941, 1.009] and 1.071 [0.968, 1.203]. Report that unresolved comparison alongside the four original point estimates favoring E.

**Moderate for planning costs.** Static graph setup reuses capture and validation measurements from the 24-order search. Projected costs assume these measurements and a fresh cache every 16 requests. Identify the numbers as projections. Measure isolated starts in randomized fresh processes before recommending a deployment threshold.

**Minor for reporting.** Round directly from the CSVs. For example, the first M/D estimate is 1.0324608, or 1.032 to three decimals. Distinguish median stream-average latency from individual request latency.

## Uncertainty and remaining limits

As a post hoc sensitivity check, I resampled five circular blocks of three consecutive paired rounds per cell, using 4,000 draws, sorted cell keys and NumPy default RNG seed equal to the study seed plus 7,000. The original four-mode E/D intervals were [0.962, 1.018] and [0.982, 1.030]. D−G/D stayed above one in both intervals. The first M/D interval widened across one to [0.999, 1.060]. Treat small secondary differences cautiously. These checks leave uncertainty about clock drift, different machines, new input distributions and physical memory traffic. They cannot support a general hardware or deployment claim.
