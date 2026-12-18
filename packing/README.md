# Branch A · Exact GPU table layouts

**Four-bit packing helps most at 24 bits per code.** The size of the gain depends on the inputs and timing boundary. Additional compression is possible because all nine fitted V5 similarity tables are symmetric. These are conventional engineering effects. This branch makes no ATG-dependent decisions.

[Shared measurement protocol](../phase2/README.md) · [Matching and verification](MATCHING.md) · [V5 study](../scores/README.md) · [Summary data](overview.json)

![Paired kernel and host-to-host speed ratios at three batch sizes and three code depths](overview.svg)

## Replication and scaling

The earlier V5 ratios of **2.37× and 2.38×** concerned 65,536 held-out pairs with 24-bit input codes on the same GPU. We kept its [CUDA kernels](../scores/score.cu) unchanged and broadened the panel to 72 fresh cases. Each code depth has three batch sizes, four input types and two seeds. All scores retain the 26-bit output contract.

| Input bits | Table KiB, byte → packed | Median kernel speedup | Case range | Median with host transfers |
|---:|---:|---:|---:|---:|
| 21 | 48 → 24 | 1.074× | 0.754–1.149× | 1.003× |
| 24 | 192 → 96 | 1.789× | 0.851–2.712× | 1.058× |
| 27 | 768 → 384 | 1.083× | 0.957–1.104× | 1.012× |

The 24-bit kernel median rose from 1.257× at 8,192 queries to 2.620× at 524,288. The per-case 95% interval lay above 1 in 48 of 72 cases and below 1 in nine. The device was a single RTX 4060 Laptop GPU. [Raw observations](results/packing/events.csv), [per-case ratios and intervals](results/packing/comparison.csv), [output checks](results/packing/checks.csv) and [resource records](results/packing/resources.csv) are included. The hardware counter probe was denied, so a particular cache effect remains a hypothesis.

## Can we store less than four bits per logical cell?

Only with additional structure. The fitted table is symmetric because each entry comes from quantizing an inner product of leaf distributions. For a table of side D, let u=max(row,column) and v=min(row,column). The address u(u+1)/2+v enumerates the lower triangle once. After packing, three tables occupy 3D(D+1)/4 bytes. A second layout stores complete 16×16 tiles in a triangular array, including unused cells on diagonal tiles, for 3D(D+16)/4 bytes. It preserves some row locality. Both require exact symmetry and reject an asymmetric test matrix.

| Input bits | Packed bytes | Triangular bytes | Tiled triangle bytes |
|---:|---:|---:|---:|
| 21 | 24,576 | 12,384 | 13,824 |
| 24 | 98,304 | 49,344 | 52,224 |
| 27 | 393,216 | 196,992 | 202,752 |
| 30, synthetic | 1,572,864 | 787,200 | 798,720 |

The [48-case layout experiment](symmetry/summary.csv) used fresh inputs at 65,536 and 262,144 queries. It also tested larger symmetric random tables with three 10-bit fields. That last set is synthetic and has no new digit accuracy claim. Triangular storage helped varied pairs but made some fixed-anchor cases much slower. At 27 bits the worst observed ratio was 0.38× versus the usual packed kernel. With a fixed row, swapping indices can scatter reads across the table. The [implementation](symmetric.cu) checks the same scores. [CPU validation](symmetry.py) checks every logical cell and measures table conversion.

## A cheap layout choice

We froze a [rule](LAYOUT_PROTOCOL.md) after the first layout experiment. It checks 256 pairs of requests for repeated left-hand codes at a lag of 37. At 16 or more agreements it uses the original packed layout. Otherwise it uses triangular storage. This is a per-batch-pattern decision for a repeated workload.

On [96 new cases](adaptive/decision.csv), the rule chose the triangle 36 times and the original layout 60 times. All tested outputs matched. The geometric mean speedup versus always using the original packed kernel was **1.089×** (95% case-cluster interval 1.041–1.145) and **1.006×** (1.002–1.009) including host transfers. These ratios are reconstructed from measured, paired alternatives. Each comparison loads the chosen layout only in the cost model. The benchmark keeps alternative tables resident. Always choosing the triangle gave 1.022× (0.894–1.147).

The median decision cost was 1.8 µs. Including measured CPU conversion and one decision per repeated schedule, the modeled ratio was 0.498× for one batch, 0.936× for 100 and 1.067× for 1,000. This serial estimate excludes transfers, compilation and tuning. The original packed table also incurs its own conversion once. A misleading input prefix caused the rule to stay with the original packed layout on all 12 distribution-shift cases. Those choices were 1.269× as slow as the best tested compact layout on a geometric-mean basis. Use the original layout by default for a changing workload without a representative sample.

[All times and alternatives](adaptive/summary.csv) · [Choice costs](adaptive/decision_time.csv) · [Conversion costs](adaptive/conversion.csv) · [Output hashes](adaptive/checks.csv)

## Whole-model and matching checks

The [FP64 run](neural/summary.csv) and [FP32 run](neural32/summary.csv) start with either new images or cached catalog IDs. With 8,192 fresh-image queries, the median host-to-host time for the packed implementation was 84.02 ms at FP64 and 7.57 ms at FP32 across depths and seeds. Within each precision the median byte-to-packed ratio rounded to 1.00×. Both encoders reproduced the frozen test codes here. These separate runs do not establish a general precision speedup. The triangular extension was evaluated at the score stage only.

The original learned threshold still gives 90.85% matching accuracy versus 96.41% for comparing the classifier's predicted digits. As a candidate filter, the original threshold missed 7,391 real matches in 131,072 queries. A more permissive cutoff missed 50 but retained 99,377. For this inexpensive verification task, the filter cost more than it saved. See the [matching report](MATCHING.md) for false positives, recall, retained counts, exact-label oracle and cached-prediction controls.

## Portability and reproduction

NVRTC compiled the [byte and packed](targets/resources.csv) and [triangular](fold_targets/resources.csv) variants for twelve supported targets from sm_75 to sm_121, including the actual sm_89. No spills were reported in these 168 compiler records. These builds establish compatibility with this compiler. Performance on a second architecture remains unmeasured.

For offline verification, run `python -B phase2/verify.py`. The [shared guide](../phase2/README.md) covers data, environment and measurement boundaries. Fresh runs use separate output directories.

~~~sh
python -B phase2/run.py packing
python -B packing/report.py --folder rerun/packing
python -B packing/symmetry.py
python -B packing/adaptive.py
python -B packing/matching.py
python -B phase2/targets.py packing
python -B phase2/targets.py packing --fold
python -B phase2/neural.py packing --data mnist
python -B phase2/neural.py packing --bits 32 --data mnist
python -B phase2/infer.py --h 8 --method adaptive --pattern pairs
~~~

Across the scaling and layout panels each case's ratio is the median of fifteen paired byte-to-packed or packed-to-alternative ratios. Intervals resample those pairs 4,000 times. The broader layout-choice intervals resample 24 depth-by-pattern clusters 10,000 times, keeping seeds and sizes together. The [analysis script](../phase2/overview.py) includes all cell summaries and clustering rules. Scores, layout selection and the earlier ATG experiments remain separate.
