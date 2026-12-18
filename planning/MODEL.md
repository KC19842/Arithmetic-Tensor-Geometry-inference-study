# The hardware model and two geometric mechanisms

[Mathematical audit](AUDIT.md) · [Related work](RELATED.md) · [Measurement protocol](../phase2/README.md) · [Results](README.md)

## 1. Work and resource graph

Each query consists of codes i,j,k,l. A code has three h-bit digits, D=2^h. The three table tensors Fₐ have shape D×D. One table element is a 4-bit positive integer. A gather indexed by (uₐ,vₐ) consumes Fₐ and two fields. Three gathers feed a product P(u,v). Four products feed the output

    T = 2P(i,k)P(j,l) − P(i,l)P(j,k)  mod 2²⁶.

The four products have no reduction over a free large index. The left codes i,j each feed two products. The right codes k,l each feed two products. Table cells are shared according to the actual addresses. A fixed table remains live throughout the run. The input and output arrays survive one batch. Partial products and a paired query's reusable score are thread-local, while a staged prefix is replicated once per thread block and dies with it. There is exactly one writer per output and no inter-block dependence.

The [ten packed plans](../phase2/cases.py) vary only block size, assignment of queries to threads, reuse and storage. The [original byte kernel](../scores/score.cu) is a separately timed reference.

| Plans | Threads per block | Queries per thread | Placement and schedule |
|---|---:|---:|---|
| g64, packed, g256 | 64, 128, 256 | 1 | V5 nibble kernel, global table |
| two_near, two_far | 128 | 2 | Pair adjacent queries or pairs 128 apart in a 256-query group |
| memo_near, memo_far | 128 | 2 | Same pairings, reuse the first score in a register only if all four codes match |
| tile8, tile32, tile64 | 256 | 4 | Stage 8, 32 or 64 full rows per table, then four consecutive rounds of 256 queries |

Each [tile kernel](variants.cu) fills the shared prefix with coalesced 32-bit copies, synchronizes once per block, and reads other rows from the global table. Shared allocation is 3RD/2 bytes at R rows. Global-only and paired plans issue no explicit block barrier. Equality saves Dₘ scalar evaluations on Dₘ matching pairs. Within-warp divergence can still require execution of the second branch. The total requests, alignment and retained live values differ between pairings. No software assignment to a specific physical SM is assumed.

[device.py](../phase2/device.py) asks the driver for registers, local bytes, static shared allocation and the maximum simultaneous blocks for each compiled kernel and actual dynamic shared size. Plans that cannot launch are rejected. Theoretical occupancy is active blocks times block size divided by maximum threads per SM. It accounts for architectural register allocation granularity through the driver. The [resource table](results/expanded/resources.csv) ranges from 1/3 to full potential occupancy. At h=9, tile64 takes 49,152 bytes, two active blocks and 40 registers per thread. The original packed kernel takes 35 registers, zero dynamic shared bytes and twelve potential blocks. The local byte counts and compiler spill counts were zero. If spills appear on another device, the present estimator would need explicit local-memory costs before any performance interpretation.

## 2. What the hardware-aware score measures

[policy.py](policy.py) examines a common prefix of 2,048 requests. That sample is divisible by every block workload. Its estimates count logical addresses in issued groups. They cannot see changes later in a batch.

* Q and O count distinct 32-byte input and output sectors per modeled warp instruction. One query record has 16 bytes and one output has four. Data are aligned in the experiment.
* G counts global lookup sectors, summed separately for each of the twelve gather instructions of each warp and dynamic round. A packed sector contains 64 cell values. F is the number of staged fill sectors including replicas.
* W counts shared bank service rounds. For each warp instruction, collapse repeat reads of a single word and take the maximum number of distinct 32-bit words in any of 32 banks. Add across instructions. This is a model of conflicts and broadcast. The compiled execution order may differ.
* B is the number of explicit block barriers times warps per block. E counts remaining scalar evaluations. Let o be the theoretical occupancy.
* Let U equal 32 times the number of distinct direct table sectors in the sample plus the bytes of one staged prefix. L is an assumed L1 budget given by the reported SM shared capacity minus active dynamic allocations. Active blocks are capped by ceil(grid blocks / SM count). This is a sensitivity proxy for shared pressure. It is not a reading of the actual cache carve-out. L₂ is the reported L2 capacity and M=3D²/2 is packed table size.

The conventional heuristic is

    a = max(0, 1−L/max(1,U))
    b = max(0, 1−L₂/M)
    H = [(G+F)(1+a+3b) + Q + O + W + B + E/4] / √o.

All terms are in arbitrary scoring units. The capacity penalties, per-evaluation weight and occupancy exponent are modeling choices. The L₂ capacity term is zero throughout this panel. The model omits dynamic replacement and instruction overlap. It overvalued some staged plans, so we included stronger conventional controls based on measured pilot order and an inexpensive equality check. We did not fit the formula to the evaluation trials.

### Bandwidth, latency and cache state

The [memory probes](../phase2/memory.csv) provide separately measured dependent-access times and copy throughput. A traffic model can compare B bytes of compulsory backing-store traffic with B divided by the measured copy rate. This is a bandwidth reference only. At 65,536 queries the 20N bytes of logical query and result data alone would take about 5.84 µs at 224.6 GB/s if all traversed that interface. Replays may use cache. Multiplying a dependent pointer-chase latency by all lookups would assume complete serialization. We have no evidence for that assumption.

The [cache simulation](cache_model.py) models global **table** requests only, including fills. It assumes round-robin block placement, block-major execution, field-level warp loads, fully associative 32-byte sectors, least recently used eviction and one shared lower cache. SM budgets start at 96 or 32 KiB, clipped by the same shared-pressure proxy. The lower budget is the full L2 or a hypothetical 128 KiB under competing traffic. First and second passes have initially empty and retained cache state respectively. Input and output traffic, instruction caches, replacement details and actual scheduling are omitted. A blank hit fraction means there were no requests at that level.

The [528 traces](results/confirm_small/cache_model.csv) cover one seed at each depth for pairs, uniform, prefix8 and stride, eleven implementations, two budgets and two passes. For 24-bit pairs on the second pass, modeled packed L1 hit fractions range from 43.0% to 100%. Hardware counters were unavailable. Both are model outputs. Neither explains the measured speedup conclusively.

## 3. Placement and scheduling

For each distinct **table cell within a block and dynamic round**, create an independent auxiliary symbol with a 16-value alphabet. Group all active accesses to the same cell in that round, across the twelve lookups. A memoized result removes the second request's accesses. The formal product treats the same cell in different rounds as a new symbol. This lifetime convention is a modeling assumption.

Map warp j of m warps to (1, (j+1/2)/m−1/2). A direct source is (0,0), a shared source (3/4,0). For a label with extreme consumer heights l and u and horizontal source separation d, half the hull perimeter is

    W = [√(d²+l²) + √(d²+u²) + u−l] / 2.

The collinear special case includes a single warp. Let C be the total number of staged cells including replication. Charge even unused cells for the fill once per block. The geometric score J is

    J = 4 [Σ direct W(1) + Σ staged W(1/4) + 3C/4].

This is an exact application of the planar width formula to a specified auxiliary product. The choice of warp coordinates, alphabet, copy boundaries and term accounting is heuristic. The GPU table contains fixed correlated values. No site pair represents a measured wire length. The [embedding audit](AUDIT.md) gives a sharp distortion for a simple star and explains why state-dependent costs cannot be reproduced by static Euclidean distances.

For the arithmetic score, [prices.py](prices.py) evaluates the [two-error inequality](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910) on the exact integral **auxiliary** product. With ε=b=0 the entropy and correction terms vanish. Its target price is J. The ordinary Euclidean result gives the same value for this product. The equality is a dependency of the two comparisons. The modular nature of the final code does not create a second ranking signal. Forty [toy cases](results/confirmation/toy.csv) test nonzero numerical and divisible errors on two-site diagonal tensors. The surrogate price for those cases can change. No precision or correctness requirement is relaxed on GPU.

Normalize each score by the median across the ten candidates. Combined uses normalized H plus normalized J. Matched replacement substitutes normalized two-site cost K, defined below, for normalized J. Stable ties follow declared menu order. Random uses a seeded uniform permutation. The pilot prior sorts by geometric mean of the pilot's first-five-trial median time relative to that case's fastest such median. The stride guard tries g256, packed and g64 unless more than half of sampled pairs at stride 128 are identical, in which case it tries memo_far, g256 and packed. The guard was added after the first expansion and frozen for the new panels.

## 4. Screening before compilation

Collapse each warp coordinate to height zero. Write U₁ and U₂ for the counts of distinct direct and staged cell labels, counted per block-round. The resulting cost is

    K = 4 [U₁ + U₂/4 + 3C/4].

This projection cannot raise J. It is also exactly a conventional weighted distinct-cell count. The [standalone implementation](screening.py) groups addresses by integer sorting and does not require CUDA, occupancy data, fitted factor values or a compiled kernel. It retains the five lowest scores. The replay checks exact agreement with the line projection. K≤J gives no inequality between K and runtime. Eliminating high-K candidates can lose the fastest plan. The V5 two-bank bound does not apply to this access pattern.

The [live driver](live.py) removes unused entry points before compilation and verifies the emitted symbol set. Three launch sizes share one symbol. It times ranking, NVRTC compilation and loading with resource queries, graph capture, warmup, five measured blocks and the selected launch. Single fixed methods launch once without tuning. A CUDA context, tables, queries and an initial warm call already exist. Host output verification, module teardown and prior data collection are outside startup. Model-based orders receive the previously captured device resource profile. The standalone cut and stride guard do not require it.

Evaluation uses a newly compiled common full menu and disjoint trials. Modeled cost for R repetitions is measured startup plus (R−1) times the selected kernel's held-out median. This amortization omits transfers and any change in demand. A descriptive oracle knows the fastest held-out median. A tuner that profiles all ten may select differently because its five timing samples are noisy.
