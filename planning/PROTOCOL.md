# Phase II feasibility gate

Frozen before GPU timing. The pilot uses 16,384 four-code queries per batch, three seeded 256 by 256 integer similarity tables, 26-bit signed results encoded modulo 2²⁶, two seeds and known communication patterns. Two controls duplicate each row twice, either next to itself or 128 rows apart inside tiles of 256. These layouts have known minimum numbers of distinct score computations under the two fixed pairings. Other controls are a hot prefix and independent uniform codes. The former touches only the first eight rows of every field. The latter offers little intentional reuse.

Profile the complete finite menu. Preserve V5 byte and packed kernels. Compare only packed schedules when attributing planning effects. Eligibility for an expanded test requires all of the following.

1. Every timed implementation reproduces every pilot reference score.
2. At least two different packed plans win across pilot patterns, and the paired-reuse specialization for at least one designed pattern beats the packed baseline by 5% or more in the median across held-out trials on both seeds.
3. The geometric ranking varies across input patterns and retains at least one plan within 10% of the measured best in its first three choices on at least half the pilot cases. This gate allows a test of generalization. It does not establish an ATG benefit.

Use 3 warmup rounds then 20 randomized complete blocks per case. First five measured rounds select among shortlists. Evaluate only on the next fifteen. Use three profiles per planner. Also report performance after one and two, and the first shortlist prefix containing a plan within 5% of the exhaustive measurement. The exhaustive oracle is descriptive and uses the same finite menu. Use a separate screen that keeps half of it before profiling. Count lost best plans, empty near-optimal sets and individual near-optimal rejections.

If the gate passes, keep the rule fixed for new seeds, sizes and actual V5 coded image pairs. A conventional prior learned from pilot timings may be included as an extra control, trained on pilot selection rounds only. If the gate fails, keep the planner study at pilot scope. The separate packing study retests the existing V5 engineering result. No result authorizes arithmetic-specific acceleration based on equality of two rankings.
