# V5 methods and reproduction

Commands run from the repository root. V5 reuses [V1 MLP weights](../atg_gpu/weights/mlp.npz) and [V2 interval arithmetic](../calibration/certificates.py). The captured software versions are Python 3.15.3, NumPy 2.5.5, PyTorch 2.15.0+cu132, CUDA 13.2 and Windows on an NVIDIA GeForce RTX 4060 Laptop GPU.

## Offline checks

Python and NumPy suffice. The replay uses the saved model and codes. It verifies SHA-256 digests, regenerates the capacity panel, toy transfer tests, held-out diagnostics, GPU inputs and expected outputs, timing summaries, plot and amortization estimates. Timing observations themselves require the original run. Use normal Python with assertions enabled.

~~~sh
python -B scores/verify.py
python -B scores/planner.py --h 9 --q 26 --capacity 536870912
python -B scores/planner.py --h 9 --q 1 --capacity 1
python -B scores/test_transfer.py
~~~

For a CPU-only replay into a separate folder, run the following.

~~~sh
python -B scores/panel.py
python -B scores/analyze.py
~~~

## Refit and repeat

The original images are excluded. Use the original [checksum-verifying loader](../atg_gpu/digits.py) if needed. It requires PyTorch. For local data provide the directory with the four original MNIST gzip files. The CUDA bridge uses Windows driver and NVRTC DLLs from a compatible CUDA-enabled PyTorch installation. The CPU fit runs independently of PyTorch.

~~~sh
python -B atg_gpu/digits.py --download --data mnist
python -B scores/fit.py --data mnist
python -B scores/panel.py --model scores/rerun/model.npz
python -B scores/benchmark.py --model scores/rerun/model.npz
python -B scores/benchmark.py --packing --model scores/rerun/model.npz
python -B scores/benchmark.py --repeat --model scores/rerun/model.npz
python -B scores/analyze.py --src scores/rerun --out scores/rerun
python -B scores/packing.py --model scores/rerun/model.npz
~~~

To benchmark the frozen release, omit the download and fit, and drop every `--model` argument. All writes default to scores/rerun. Low-level numerical differences in a fresh fit may change tied splits or quantization. Use the supplied [model.npz](results/model.npz) for exact comparisons. The first timing panel ran before the packed specialization was added. The byte and parity kernels keep the same computation.

## Model and decision quality

[fit.py](fit.py) runs the original frozen two-hidden-layer MLP with float64 NumPy arithmetic and the original normalization. Seed 517 draws three sets of nine Gaussian normals. Each level compares one projection to its median in the current node on the first 59,000 training examples. The three leaf identifiers are truncated to their first 7, 8 or 9 bits for the three model sizes. Field zero is packed into the least significant bits.

For each leaf, sum an equal mixture of one-hot labels and frozen softmax predictions at temperature four. Add 0.1 mass per class, normalize, then store one plus the rounded value of 14 times the dot product of the two leaf distributions. The result lies in [1,15]. A table is fitted separately for each field and depth. Quantization after the dot product can produce high rank. The network was trained on these same 59,000 examples. The final 1,000 training images are validation data, as in the original training code. No test images enter the fit.

[task.py](task.py) samples two distinct digit classes uniformly in order and a third distinct class for substitutions. Half the queries match, one quarter swap and one quarter replace exactly one digit. Instances are sampled with replacement across queries. Repeated digits within a query use different image indices. For each model, score sign and q, the inclusive threshold minimizes errors on 32,768 validation queries from seed 911, breaking ties toward the smallest candidate. The signed 26-bit diagnostic uses full signed scores, and q=1,2 use unsigned residues. The initial positive-sign comparison uses its full unwrapped score. The reported test frequencies use two 65,536-query streams. These are descriptive values on a reused image set. The changed sign was chosen after exploratory test inspection. There is no claim of independent confirmation of model quality.

## Capacity panel

[panel.py](panel.py) crosses three depths, three output precisions, nine K/d ratios (0.5, 1, 1.5, 2, 3, 4, 5, 6, 8), and four pairs of (absolute Frobenius budget E, fractional bits b). The pairs are (0,0), (d/1024,0), (d/1024,1) and (d/256,0). Zero in the denominator column indicates exactness. The ρ sensitivity uses 1,024, 2,048 and 4,096 respectively. The first priority is the q=1 construction, then the conventional rank test, optional feature test, and the square test. Read [THEORY.md](THEORY.md) for the mathematical scope. A screen returning open does not imply that a feasible implementation exists.

[planning.csv](results/planning.csv) records 21 CPU wall-time samples after three warmups per depth. Each clears the rank-dependent logarithm and square caches, while retaining common exponential enclosures. Panel time includes both unrestricted and rank-limited decisions. Loading inputs, writing files, constructing the catalog and the odd-prime ablation are outside this timer. The mathematics concerns a complete table of d⁴ possible entries. The script uses only three small matrices plus the catalog control. No such full table is allocated.

## GPU comparisons

[score.cu](score.cu) and [cuda_bridge.py](cuda_bridge.py) implement one thread per query with a 128-thread block. Inputs and outputs are resident CUDA int32. Negative scores are returned as residues. For q=26 subtract 2²⁶ from a residue at least 2²⁵ to decode it. Integer products fit the bound −15⁶ ≤ T ≤ 2·15⁶. Unsigned wrap followed by a low-bit mask is exact for the requested moduli. The full kernel requests 12 table elements plus four code words and one output word. The parity specialization requests six elements. Each packed lookup reads a byte and selects the required nibble. Packing halves resident table bytes. Actual DRAM traffic was not measured. No floating-point model evaluation is inside this kernel.

All three runs cross the three depths with 4,096, 65,536 and 262,144 queries and three input patterns. The patterns are held-out pairs, a 256-query block repeated to length, and independent uniform codes. The initial precision panel compares full q=26,2,1 and the q=1 specialization. The second run pairs byte and packed q=26. Both use input seeds 121 and 306 and order seed 2157. The third uses 671 and 782, order seed 7631 and reversed allocation and capture order. No application-level result cache operates in these runs.

Each case randomizes method order within five warmups and 21 recorded trials. CUDA events surround a graph of 64 launches on a single stream, divided by 64. Each reuses the same input and output buffers. Checks compare every score to an int64 CPU reference on a separate replay of each captured graph after a sentinel fill. [analyze.py](analyze.py) recomputes the recorded input and output hashes. The measured unit is a warm kernel batch. Throughput is batch size divided by its median time in microseconds, in millions of queries per second. Each cell pools 42 trial blocks across two fixed input seeds. The paired speedup is the median of within-block ratios. Intervals use 4,000 percentile bootstrap resamples of paired blocks within each fixed seed, seed 508. They cover short-run timing variability only. No multiple-comparison correction is applied.

[packing.py](packing.py) measures CPU conversion over 31 trials after five warmups. At N batches the estimated ratio is median byte time divided by (median packed time + median conversion time / N). The break-even estimate assumes serial costs on resident inputs and omits transfers, encoding, graph setup and compilation. Host and device times are measured separately. No end-to-end acceleration follows from that model.

## Evidence map

| Question | Evidence |
|---|---|
| Which decisions changed? | [Panel and witnesses](results/panel.csv), [catalog ranks](results/catalog.csv), [planning costs](results/planning.csv) |
| Did task quality change? | [Counts, thresholds, equality controls](results/quality.csv) |
| Does the parity shortcut work? | [Raw events](results/gpu.csv), [hashes](results/checks.csv), [summary](results/timing.csv), [environment](results/run.json) |
| Does packing help at full precision? | [Raw events](results/packing/gpu.csv), [hashes](results/packing/checks.csv), [summary](results/packing/timing.csv), [environment](results/packing/run.json) |
| Did that repeat? | [Raw events](results/repeat/gpu.csv), [hashes](results/repeat/checks.csv), [summary](results/repeat/timing.csv), [environment](results/repeat/run.json) |
| What is the setup cost? | [Raw conversion samples](results/conversion.csv), [amortization](results/amortized.csv) |
