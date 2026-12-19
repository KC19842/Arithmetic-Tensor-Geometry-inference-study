# When would fewer linear channels matter?

**Decision.** V14 prototypes one family, distributed contraction with a shared discrete index. The [CPU protocol](operations/README.md) measures local work and copies. Network delays are modeled. The other settings below are feasibility tests on paper. None warrants a GPU implementation on this evidence.

A real linear coordinate saves time only if it removes a scarce physical operation. For instance, a device could accept eight linear inputs per cycle, each 32 bits wide, with no indexed lookup at that boundary. Sixteen one-hot weights then take two cycles and eight scaled weights take one. This comparison fails at 16 bits per lane when each scaled weight needs two lanes. It also fails if an ordinary paired code fits the same eight lanes. Both alternatives must have access to the same decoder and local memory.

For a serial critical path, let $r$ count dependent rounds, $b$ sum the busiest link's bits in each round, $L$ be startup time per round and $R$ link rate. Let $c$ include local work, copies, setup per batch, decoding and final contraction. Relative to the fastest eligible conventional method $B$, an arithmetic method $A$ needs

$$
(r_B-r_A)L+(b_B-b_A)/R > c_A-c_B .
$$

Recompute the critical path if stages overlap. Require exact outputs, the same memory budget and input placement, and a reproducible end-to-end difference after tuning both methods. The sources below motivate the controls. The arithmetic tests and decisions are project proposals.

## 1. Distributed tensor contraction · CPU prototype

Recover both four-bit indices at their designated receivers and return $F[a]G[b]$ to the source. Apply one reciprocal correction with $Q=2^{26}$ and round once before reduction modulo $Q$. Compare packed queries, colocated product lookup, entropy coding for skewed inputs and replication if the tables are reusable. [Dense MTTKRP bounds](https://arxiv.org/abs/1708.07401) and [node-aware processor grids](https://arxiv.org/abs/2307.08829) illustrate why a larger contraction would need its own communication analysis and placement control.

The streamed form and ordinary packing both take two rounds. On uniform inputs they use 16 bits each with colocated functions. With split functions the streamed form uses 20 bits against 16. Its measured CPU time exceeds packing in every panel. [Packing dominates all three reciprocal paths](operations/results/pareto.csv) in all 48 scenarios. The arithmetic method fails the time test even before comparing faster specialized alternatives. This small contraction establishes no bound for dense MTTKRP.

## 2. Multi-accelerator inference · integer reduction

Consider sharded dot products with unsigned four-bit factors, a common parity $p$ and one final decoder. Each shard contributes sums of $x(u+Qv)$, with $x,u,v$ nibbles. For $n$ total products the two digit sums are each at most $225n$. Division by $Q^p$, nearest rounding and modular reduction recover the selected sum for every input when $225n<Q/2$, or $n\le149130$. At $149131$ choose $x=u=15,v=0,p=1$ throughout. Rounding produces one instead of zero. This bound uses exact accumulation and extends the [single-product calculation](operations/WIDTH.md).

A conventional implementation can preselect the digit when parity is known and reduce one 32-bit sum. The lifted sum can need 51 bits at the safe limit. Compare fused local selection and tuned all-reduce or reduce-scatter when the output remains sharded, following the placement choices in [DeepSpeed Inference](https://arxiv.org/abs/2207.00032) and the [NCCL collective semantics](https://docs.nvidia.com/deeplearning/nccl/user-guide/docs/usage/collectives.html). Require lower time per token at fixed batch, model and exact integer outputs. No collective disappears in this example.

## 3. Collective communication and multicast · broadcast

Send a common block of $N$ arbitrary nibbles to every worker with zero error and no prior side information. Every sink must distinguish $16^N$ blocks. A fixed-length incoming cut therefore needs at least $4N$ bits. A three-bit selector plus parity meets that count, as does packed [broadcast](https://docs.nvidia.com/deeplearning/nccl/user-guide/docs/usage/collectives.html). Compare topology-tuned broadcast including hardware multicast when available. Require faster completion at the last receiver including unpacking. Lower linear dimension alone saves no cut bits here.

## 4. Network coding · a shared bottleneck

Two sinks each know one of two independent nibbles and need the other. A relay knowing both broadcasts their four-bit XOR. Each sink decodes exactly and a fixed side input leaves sixteen possibilities, proving four bits necessary. This is a separate side-information example. For single-source multicast demanding the entire message, use [network information flow](https://web.stanford.edu/class/ee388/REFS/ahlswede2000network.pdf) and [linear multicast coding](https://pdos.csail.mit.edu/archive/decouto/papers/li03.pdf) as the capacity benchmark. A candidate must improve finite-block completion time at equal link capacity, accounting for side-information delivery and code setup. The XOR example already takes one relay transmission.

## 5. FPGA and fixed-point paths · port limits

Stream $x(u+Qv)$ and extract the requested digit with exact four-bit operands. Compare a multiplexer and one small multiplier, an exact radix-256 paired multiplier and corrected [DSP packing](https://arxiv.org/abs/2203.11028). The [width proof](operations/WIDTH.md) gives 34 product bits for streaming and 16 for radix 256. A fixed linear interface is the most plausible place to test scarce channels. Require higher sustained exact products per second after routing under equal DSP, logic, port, power and memory limits. Include the parity path and decoder. No synthesis result is claimed.

## 6. Expensive synchronization · stable remote tables

For the first problem, hold both functions fixed for $T$ batches of $N$ queries. Allow every method to replicate the 128 table bits once. [Communication-avoiding Krylov methods](https://www2.eecs.berkeley.edu/Pubs/TechRpts/2007/EECS-2007-123.html) illustrate the separate role of latency and bandwidth. Here [replicated lookup](operations/results/stationary.csv) takes one setup round and one forward round per batch, using $8+128/(NT)$ bits per query under packing. With fresh labels required remotely each batch, one dependent forward step remains necessary. A competitor must beat replicated lookup over the same update schedule, including refreshes. Replication saves the reply for both codes.
