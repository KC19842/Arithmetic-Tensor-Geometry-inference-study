# What existing methods already explain

The question here is whether a tensor cost changes **which legal GPU plan to measure or select** for a fixed output. This is a comparison of mechanisms and controls. The cited systems were developed for different workloads. Their published speedups provide no baseline for these kernels.

| Research direction | Established result or technique | Implication for this experiment |
|---|---|---|
| Communication avoidance | [Solomonik and Demmel](https://www2.eecs.berkeley.edu/Pubs/TechRpts/2011/EECS-2011-72.html) trade extra matrix copies for communication in parallel multiplication and distinguish volume from latency. | Credit replication and reuse to conventional engineering. Charge each replica for its storage, initial fill and lifetime. The matrix multiplication bounds depend on that algorithm. |
| Hypergraph partitioning | [Çatalyürek and Aykanat](https://doi.org/10.1109/71.780863) model shared data with a hypergraph to capture communication volume missed by pairwise cuts in sparse matrix–vector products. | Represent a shared value by a hyperedge joining its producer and consumers. A weighted count of distinct consumer blocks is a natural conventional control. |
| Tensor contraction planning | [Gray and Kourtis](https://arxiv.org/abs/2002.01935) search for contraction paths that control arithmetic and intermediate tensor size. | The learned score directly addresses entries and multiplies scalars. It has no large summed index to eliminate. A different lookup order or location alone cannot establish a new contraction algorithm. |
| GPU tiling | [Dao et al.](https://arxiv.org/abs/2205.14135) tile exact attention to reduce transfers between GPU memory levels. | Shared staging pays off only if enough reuse offsets the fill, synchronization and resource costs. Attention’s I/O result depends on its own structure. |
| Cache-aware scheduling | [Rogers, O’Connor and Aamodt](https://people.ece.ubc.ca/aamodt/publications/papers/tgrogers.micro2012.pdf) study hardware scheduling to limit cache contention. [NVIDIA’s thread-group tiling example](https://developer.nvidia.com/blog/?p=18921) changes software indexing to improve locality. | Compare repeated and dispersed accesses at the same work count. Software can change which queries share a block. The hardware still schedules the blocks. |
| Roofline | [Williams, Waterman and Patterson](https://people.eecs.berkeley.edu/~kubitron/courses/cs252-S09/handouts/papers/RooflineVyNoYellow.pdf) relate throughput to compute capacity and bandwidth times operations per byte reaching DRAM. | An integer lookup kernel needs an appropriate instruction ceiling. Dividing logical table reads by advertised bandwidth omits caching, request fragmentation and latency. |
| Compiler autotuning | [Zheng et al., Ansor](https://www.usenix.org/conference/osdi20/presentation/zheng) search schedules using a learned cost model and measured candidates. | Treat any geometric ranking as a competing search policy. Hold the candidate set and profiling budget fixed. Count measurements to reach the same quality and include search overhead. |
| Communication and I/O lower bounds | [Hong and Kung](https://www.eecs.harvard.edu/~htk/publication/1981-stoc-hong-kung.pdf) bound transfers for a specified computation graph with bounded fast memory in a two-level pebble game. | A proof needs explicit starting residency, allowed computations, capacity and required outputs. A lower bound on transfers alone cannot rank GPU times or justify pruning a slower-looking candidate. |

## A check for rediscovery

Suppose item j originates in one partition and must reach λⱼ−1 other distinct partitions. In an idealized model with one direct copy per destination, no eviction and uniform link cost c, charging log₂(dⱼ) for an alphabet of size dⱼ gives

    cost = c Σⱼ (λⱼ − 1) log₂(dⱼ).

This is exactly a weighted hypergraph connectivity objective in this model. A constant scaling preserves its ranking. The identity uses a particular delivery rule. It does not establish that an optimal geometric network uses direct copies, that an alphabet occupies exactly log₂(dⱼ) hardware bits, or that cache lines obey this rule. To claim a distinct contribution, isolate decisions that change after matching the weights and fan-out. For arithmetic attribution, additionally hold the Euclidean score fixed and vary only the arithmetic term. A uniform positive multiplier on the entire score cannot change the order.

Two checks apply directly to the [pilot](PROTOCOL.md).

* For N queries partitioned into disjoint pairs, a policy reusing the first score on exact input equality makes N−D logical evaluations when D pairs match. For the designed duplication patterns the matching pairing therefore saves N/2 evaluations. This follows from deterministic reuse. Mixed matches within a warp may save fewer issued instructions than this scalar count suggests.
* A block copying R complete prefix rows of each of three packed 256-column tables stages 384R bytes. With R=8 that is 3,072 bytes per block even when no later lookup uses those rows. Counting the initial copy and barrier is essential when comparing this policy against direct reads.

## Hardware evidence

* For compute capability 6.0 and above, the [CUDA Best Practices Guide](https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/index.html#coalesced-access-to-global-memory) describes coalescing in 32-byte transactions. Count the segments touched by a warp **per instruction**. Distinguish repeated reads of one shared location, which can broadcast, from distinct words contending for a bank. The [same guide](https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/index.html#occupancy) explains why maximal occupancy need not minimize time and why register pressure matters.
* The [CUDA execution model](https://docs.nvidia.com/cuda/cuda-programming-guide/01-introduction/programming-model.html) gives ordinary independent blocks no assignment order across streaming multiprocessors. Block identifiers supply no physical coordinates.
* [Nsight Compute](https://docs.nvidia.com/nsight-compute/ProfilingGuide/index.html) distinguishes requested sectors, cache hits and DRAM traffic, and documents instability when a ratio combines counters from separate replays of a short workload. Address traces estimate demand. Claims about actual hits, spills or residency require corresponding evidence.

These precedents leave a specific empirical question. Can a geometry or arithmetic term find a faster plan, or reach the same speed with fewer probes, after the same conventional techniques are available to every planner? Any such result would need a separately justified correspondence to support a theorem about GPU execution.
