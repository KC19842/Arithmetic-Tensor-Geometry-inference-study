# Do the eight channels save communication?

**The rank decreases. The operational cost does not.** The exact two-label tensor in [V13](../../price_feasibility/CHECKS.md) has source rank 256. Its arithmetic representative has rank 128. With independent uniform four-bit inputs we can transmit the representative's selector and amplitude in the same eight forward bits as ordinary packing. The measured CPU path is slower and the split placement needs a larger reply if the lifted partial is preserved. When receiver functions are stable, one-time replication followed by ordinary local lookup removes one communication round per batch.

[Exact arithmetic and width proof](WIDTH.md) · [CPU paths](protocol.py) · [Trial data](results/timings.csv) · [Cost table](results/costs.csv) · [Pareto sets](results/pareto.csv) · [Replication](results/stationary.csv)

## Operational problem

The source has two nibble-valued inputs $a,b$. Each must be reconstructed exactly at its destination. Two receiver-local functions $F,G$ map nibbles to nibbles. The source must obtain the exact product $F[a]G[b]$, the contraction of the identity sharing tensor with the two function vectors. This adds a concrete scalar readout to the V13 label task. Both labels and the product are checked, including all 256 inputs for each of four table settings. The [separate calculation](WIDTH.md) covers every possible local product, including tables outside the timing panel.

* **A** has both receivers at $(1,4/16)$ and the source at the origin. One forward packet carries both labels. The colocated receiver contracts and replies with one unsigned byte per product.
* **B** has separate receivers at $(1,3/16)$ and $(1,5/16)$. Each reconstructs its label from its direct link. Both respond in parallel and the source finishes the contraction. Returning both selected nibbles is enough for conventional computation.

The primary comparison places functions at receivers and uses batched, stateless query and reply protocols. The communication model counts a packet as all buffers sent along one directed link in a round. Thus A uses two packets and B four, both in two rounds. Each array copy in the CPU experiment represents one buffer transfer. Buffer copies do not measure network transport. Separate [replication tests](stationary.py) allow the source to learn the tables and remove the reply.

### What a single final decoder permits

On the $b$ edge use eight reciprocal pairs at modulus and denominator $Q=2^{26}$. Source symbol $b=2k+p$ activates one coordinate $k$ with weight $Q^{-p}$. The changed contraction is
$$
F[a]\left(G[2k]+QG[2k+1]\right)/Q^p .
$$
Round halves up and reduce modulo $Q$. Every four-bit product is below $Q/2$, so the output is exact. In B the source already knows $p$. The streamed implementation transmits the two local values of $G$ in one byte and applies the scale at the source. This preserves the lifted partial through the final multiplication. The fractional denominator can be carried as a tag. The streamed form uses neither floating point nor a 53-bit coefficient array.

The result has sharp limits. A large downstream multiplier can create a half-step error. Two independent reciprocal factors can create a unit at a target zero. [Proof, counterexamples and widths](WIDTH.md) · [All two-factor results](results/two_labels.csv).

## Cost controls

The following compares **uniform** inputs. Wire bits include both directions per query. Arithmetical operations are those in the scalar accounting model below. Parentheses show B when it differs from A.

| Protocol | Forward bits A / B | Reply bits A / B | Operations A / B | Extra table bytes A / B |
|---|---:|---:|---:|---:|
| Raw bytes | 16 / 16 | 8 / 16 | 1 / 1 | 0 / 0 |
| Packed nibbles | 8 / 8 | 8 / 8 | 5 / 9 | 0 / 0 |
| Binary linear coding | 8 / 8 | 8 / 8 | 13 / 17 | 0 / 0 |
| Joint entropy, uniform | 8 / 8 | 8 / 8 | 5 / 9 | 0 / 0 |
| Joint lookup where colocated | 8 / 8 | 8 / 8 | 4 / 9 | 256 / 0 |
| Materialized reciprocal | 1,032 / 1,028 | 8 / 68 | 66 / 70 | 2,176 / 2,176 |
| Factorized reciprocal | 264 / 260 | 8 / 68 | 29 / 33 | 576 / 576 |
| Streamed reciprocal | 8 / 8 | 8 / 12 | 10 / 16 | 64 / 8 |
| Conventional paired radix 256 | 8 / 8 | 8 / 12 | 10 / 16 | 16 / 8 |

Raw bytes contain one symbol per byte. Ordinary packing reaches the eight-bit fixed-length lower bound by counting 256 input pairs. In B each four-bit input is also separately required at its own terminal. There is no side information or shared bottleneck. An identity binary linear code already attains this forward limit. The tested alternative applies the invertible binary transform $x\mapsto x\mathbin{\mathrm{xor}}\lfloor x/4\rfloor$ and inverts it with the same operation. In A the joint lookup precomputes all 256 possible products. B's receivers cannot construct that table locally, so its corresponding primary row aliases packing.

For B, if the source must reconstruct the full lifted partial and has no prior table knowledge, there are $16^2$ possible pairs $(G[2k],G[2k+1])$ at a fixed $b$. Their lifts are distinct. Thus at least eight fixed-length reply bits are required on that link under this extra condition. The direct task needs only four reply bits from that receiver in the worst case, as seen by fixing $F[a]=1$. The extra condition is a choice in evaluating the unmodified representation. A conventional simplification can eliminate the unused digit at the receiving terminal and reproduce the packed protocol. We make no unrestricted lower bound of eight reply bits for all arithmetic algorithms.

**Materialization.** The source stores and sends only the changed 16-entry row of the 16-by-16 scaled matrix, charging its actual unsigned 64-bit fields. The unchanged edge uses a byte in A and a packed nibble stream in B. Factorization sends the corresponding eight 32-bit weights. Both return a 64-bit lifted partial on the second link in B. The number of active linear fields and the physical serialized data size differ. The positional comparator evaluates the same two candidate products in a single unsigned 16-bit product by spacing entries by 256. It preserves every required output but has its own internal arithmetic. See [widths](results/widths.csv), [field sizes](results/ranges.csv), [logical register slots](results/registers.csv) and [radix boundaries](results/radices.csv).

**Entropy control.** The uniform stream is exactly balanced over all 256 pairs. The second stream is balanced according to the product of a dyadic nibble distribution with probabilities $1/2,1/16$ and fourteen copies of $1/32$. The bit lengths $1,4,5$ equal the negative binary logs. A zero flag ends a zero symbol. A nonzero symbol has a three-bit high part, and only a nonzero high part needs the final bit. [prefix](protocol.py) stores these layers contiguously. With known block length the decoder recovers layer boundaries from earlier data. The selected functions preserve this distribution. A joint forward block in A uses 5.875 bits per pair. In B separate codes reach the same total since the marginal sources are independent in the specified product law. The forward and return totals including all links are 13.875 and 11.75 bits per query for A and B, respectively. A's one-byte product reply is fixed in this test. These are empirical per-symbol entropies of the chosen panels. Fixed histograms can also enable joint coding across rows.

**Operating counts.** [cost.py](cost.py) counts a scalar add, comparison, binary bit operation, shift or multiply as one each. It charges a narrowing mask and each bit packed or unpacked by the prefix path. Table indexing, memory moves and loop control are omitted from this arithmetic tally and remain in measured CPU time. A packed pair takes a shift and OR, then a shift and mask. The dense label readout uses 16 equality checks and 15 maximum comparisons. Its dot product uses 16 multiplies and 15 additions, followed by one product and three decoding operations. The factor path uses seven maximum comparisons, three parity/index operations, eight multiplies and seven additions before the same final four operations. The streamed evaluator forms the pair index and parity with two operations and uses a product, shift-count multiply, shift and mask. Rebuilding the full pair at the source in B costs four additional operations. Shared table input storage is 32 bytes. The lookup setup charges 256 products, pair setups 16 shifts and ORs. Fixed coefficient arrays are generated from constants. Their initialization, setup time and allocated sizes are charged separately.

## CPU measurements and Pareto test

The 65,536-query uniform panel had these median CPU times in microseconds, including simulated buffer copies, label recovery, scalar contraction and final output. Each row is one timed batch. Ratios in the data are medians of paired block ratios, which can differ from ratios of medians.

| Protocol | A | B |
|---|---:|---:|
| Raw | 342.90 | 334.95 |
| Packed | 407.20 | 608.95 |
| Joint lookup where available | 253.45 | 614.40 |
| Materialized reciprocal | 7,541.10 | 7,155.65 |
| Factorized reciprocal | 5,108.50 | 4,888.25 |
| Streamed reciprocal | 1,037.90 | 1,271.35 |
| Conventional paired | 706.60 | 856.85 |

The streamed reciprocal path took **1.40 to 2.53 times** the packed time across eight combinations of placement, input law and batch length. In the 65,536 uniform case the paired ratio was 2.53 with interval [2.38, 2.62] for A and 2.16 [2.01, 2.24] for B. These numbers describe the archived NumPy execution. Receiver work is simulated sequentially on one host. The timings do not establish hardware-independent throughput.

[bench.py](bench.py) uses the same seeded inputs and output hashes for all methods. There are 4 warmups and 31 independently shuffled method orders per combination. Each timed block averages 4 calls at 8,192 rows and 2 at 65,536. Setup is timed separately over 50 constructions. Sorted timing or ratio observations 11 and 21 give a central median interval with nominal 97.06% coverage under independent continuous blocks by the binomial sign test. Shared host conditions and warmed caches can correlate those observations. No inference about other machines follows. [Host](results/host.csv) · [2,232 measurements](results/timings.csv) · [Input and output checks](results/fixtures.csv).

We record a separate [traced allocation peak](results/trace.csv) for each batch function outside the timed region using Python `tracemalloc`. The memory charge combines this allocator-visible peak with persistent table bytes. It excludes the common pre-existing input arrays, untraced system allocations and build-time workspace. It does not measure DRAM transactions or physical registers.

For each placement, distribution and batch size we score 1 or 100 batches per setup, with CPU alone or assumed symmetric links at 1 or 100 Gbit/s. The modeled time in ns per batch adds the median CPU time, setup divided by reuse count, and optionally
$$
100\,\mathrm{ns}\times\mathrm{rounds}
+\frac{N}{R}\left(\max_j b^{\rm fwd}_j+\max_j b^{\rm rev}_j\right).
$$
Here $R$ is the rate in bits per ns. This charges two fixed delays and assumes parallel links without compute overlap. We independently charge total bits times exact geometric link lengths from V13. These lengths are abstract weights. This sensitivity model makes no claim that delay is proportional to spectral price.

[pareto.csv](results/pareto.csv) compares methods within each of 48 scenarios. It minimizes allocation plus persistent memory, total bits, bit-distance, operation count including amortized setup, rounds, packet count and estimated latency. A row is efficient when no other row is weakly better in every coordinate and strictly better in at least one. `separated_intervals` lists dominating methods whose upper CPU endpoint also beats the given lower endpoint with other modeled charges held fixed. This diagnostic does not adjust for multiple comparisons or setup uncertainty. Ordinary packing dominates the three reciprocal forms in **144 of 144** comparisons, also by that stricter diagnostic. Small timing differences among identical code paths can change point-estimate membership.

## Stronger conventional alternative for fixed functions

[stationary.py](stationary.py) separately allows the sender to receive the two 16-nibble tables once. That costs 128 bits and one round per setup, plus table copy and unpacking. The receiver sites still get both labels exactly. The source computes the product locally. With packed forward requests this requires one round per batch and $8+128/(N\,T)$ wire bits per query after $T$ batches of size $N$. A joint product lookup uses an additional 256-byte table at the source. It is legal in both placements once the tables have been replicated.

The [secondary panel](results/stationary.csv) randomized four methods for 31 blocks per condition, including a fresh nonreplicated packing reference. At 65,536 uniform rows the replicated joint lookup used 234.35 µs in A and 330.05 µs in B, with respective CPU setup times 7.818 and 8.112 µs. The replicated reciprocal path used 822.30 and 899.70 µs. Both enjoy the same reduction in message rounds. [Raw replication times](results/stationary_times.csv). The advantage comes from reusing stationary tables. A deployment with frequent updates must charge each refresh.

## Reproduce

From the repository root with Python and NumPy, leave assertions enabled.

```sh
python -B unrestricted/operations/run.py
python -B unrestricted/operations/run.py --measure fresh-cpu-run
```

The first command runs the arithmetic, array and decoding checks, validates the recorded orders, and recomputes every derived table. It keeps raw timings, host metadata and traced peaks frozen. The optional second command records a fresh run in a new directory. The original trials remain in place.
