# V5 · Can geometry help with a learned score?

**The square test changed some mathematical decisions. The measured GPU gain came from table packing.** A direct digit comparison cannot reconstruct this score, even though it is better for the simpler classification task. The experiments below separate all three objectives.

[Mathematical derivation](THEORY.md) · [Reproduction and methods](METHOD.md) · [Offline verification](verify.py) · [Raw evidence](results) · [All versions](../VERSIONS.md)

![Full-space width exclusions and native CUDA replay times across three code lengths](results/overview.svg)

## The task

Each request contains two ordered pairs of handwritten digits. We want a large score when the second pair reproduces the first in the same order. A frozen MNIST classifier and three fitted decision trees encode each image. Each field contributes a learned integer similarity, and P multiplies the three similarities. The signed score is

    T(i,j,k,l) = 2 P(i,k) P(j,l) − P(i,l) P(j,k).

The first product rewards order and the second penalizes a swap. At 27 bits per code, among 65,523 first-stream queries with four distinct codes, we observed **31,887 different scores**. Equality flags alone cannot recover these values. A direct evaluator needs only twelve table reads, independently of any two-bank construction.

## What changed on the GPU?

The [CUDA benchmark](benchmark.py) compares two direct evaluators. Both return the same 26-bit residue, which uniquely encodes the signed score here. The first stores each learned similarity in one byte. The second packs two into each byte. Both use the same queries, tables, CUDA Graph replay and output layout. On an RTX 4060 Laptop GPU with 65,536 held-out queries per batch we obtained the following results.

| Code bits | Table size before → after | Byte → packed median µs | Paired speedup, 95% interval | Replication, 95% interval |
|---:|---:|---:|---:|---:|
| 21 | 48 → 24 KiB | 5.78 → 5.11 | 1.136× [1.129, 1.142] | 1.168× [1.164, 1.170] |
| 24 | 192 → 96 KiB | 19.06 → 8.02 | 2.371× [2.361, 2.389] | 2.385× [2.352, 2.402] |
| 27 | 768 → 384 KiB | 25.79 → 24.02 | 1.075× [1.071, 1.078] | 1.096× [1.093, 1.099] |

The [first comparison](results/packing/timing.csv) and [replication](results/repeat/timing.csv) each have 27 cases. All point estimates favor packing. The largest gains concentrate at 24 bits. The specific cache mechanism remains unverified. We have no hardware-counter evidence for it. The second run changed input seeds, execution order and which implementation was set up first. It used the same laptop.

At 24 bits, the median one-time CPU conversion cost was 97.7 µs. Using the observed CUDA medians, [amortization](results/amortized.csv) predicts nine such batches to recover conversion cost in both runs. At 27 bits the estimates rise to 267 and 201 batches. These estimates omit transfers and model setup. All speed ratios concern **warm, resident score kernels**. Neither image encoding nor serving latency is measured here.

A second ordinary shortcut drops the ordered term at q=1. At 27 bits and 65,536 held-out queries, this gave a [1.830× speedup](results/timing.csv) over computing both terms before the same one-bit reduction. That output loses most of the information in the original score.

## What changed in the planner?

We asked a different question. Could two banks of pairwise features, restricted to the pairings ij|kl and il|jk, reproduce the complete score table within given width, numerical and modular budgets? The native evaluator can access the missing pairing ik|jl. It is outside this class.

The [derivation](THEORY.md) reduces the fitted score to the shared-label case after correcting errors and removing one crossed channel. It then applies the geometric square bound to the transformed tensor. Only a strict [integer witness](planner.py) authorizes an exclusion. The following are counts on a fixed sensitivity panel, with nested budgets and widths. They are not independent statistical trials.

| q | Cases | Constructive shortcut | Rank exclusion | Extra square exclusion | Still open |
|---:|---:|---:|---:|---:|---:|
| 1 | 108 | 108 | 0 | 0 | 0 |
| 2 | 108 | 0 | 12 | 31 | 65 |
| 26 | 108 | 0 | 12 | 31 | 65 |

The q=2 and q=26 square tests use exactly the same parity information after dividing by two. Count the repeated pattern once. For example, at 27 code bits, q=26 and exact recovery, rank alone leaves K=536,870,912 total channels open. The square inequality excludes every split up to that cap. It also excludes 5d on the tested grid. A larger cap of 6d remains open. Open means that this test has no answer.

Three checks narrow the interpretation.

* **Catalog only.** The largest observed catalog has 9,514 distinct codes and binary rank 9,510. On all three observed catalogs, the square bound gives **zero additional total-width exclusions** beyond rank at exact recovery.
* **Rank-limited candidate features.** With the extra feature-rank caps in the [panel](results/panel.csv), conventional flattening bounds already remove all 31 added cases.
* **No modular lifts.** If G=0, ordinary Euclidean geometry reproduces all 31 exclusions. Arithmetic tensor geometry (ATG) justifies the extension to arbitrary admissible lifts. We have no evidence of a separate arithmetic speed gain.

At h=9, median CPU time was 10.30 ms to compute the three binary ranks and 3.92 ms to construct the 108-row width panel, excluding catalog and ordinary-rank controls. A fixed model can reuse this work. No timed GPU call consulted the screen. Dense banks at these sizes are impractical even under simple storage checks.

## How good was the matching rule?

| Code bits | Rewarding swaps | Penalizing swaps | Signed rule at q=1 | Classifier top-1 pair comparison |
|---:|---:|---:|---:|---:|
| 21 | 69.70% | 87.87% | 52.90% | 96.41% |
| 24 | 70.32% | 89.49% | 53.69% | 96.41% |
| 27 | 70.78% | 90.85% | 54.60% | 96.41% |

Each percentage pools 131,072 queries from two streams using the same 10,000 test images. We initially **added** the crossed product. After seeing the first results we tried subtraction. Both are retained in [quality.csv](results/quality.csv). The sign comparison is exploratory. Thresholds were fitted on separate validation images. Exact code equality achieved 50.00%. If the product needs only a match decision, comparing the classifier's predictions is stronger here.

## Conclusion

For runtime attribution this is **category 1, conventional optimization only**. Packing changes storage and kernel instructions. The geometric screen has a defensible role in excluding restricted mathematical representations, subject to the cited results. Its usefulness for deployment remains unresolved. Codebook coverage, access restrictions and physical cost are the main open issues.

Run `python -B scores/verify.py` from the repository root to replay the evidence offline with NumPy. Use `python -B scores/planner.py` to print the example certificate. The [methods](METHOD.md) include full training, GPU and analysis commands.
