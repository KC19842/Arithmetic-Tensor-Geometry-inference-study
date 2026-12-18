# What the tensor results permit in a GPU planner

**Scope.** The manuscripts price information in a mathematical tensor network. They justify several calculations on *declared* sharing patterns. To screen CUDA schedules safely we would also need a reduction from the measured problem to that network and a bound linking its price to a hardware objective. Neither is established for these lookups. This audit checks the scope of the statements, without independently verifying their proofs.

## 1. Euclidean placement, sharing and copying

The [November 24 manuscript, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L9-L53) places tensor factors at sites in a real Hilbert space. At each site group its factors. A restriction applies one linear map per site. A spectral point is monotone under these restrictions, multiplicative on tensor products and additive on direct sums with separate blocks at each site. A normalized logarithm gives an additive price for products.

For sites S sharing one M-valued basis index, the diagonal tensor and its price are

    D_S(M) = Σ_{j=1}^M ⊗_{s∈S} e_j
    H(D_S(M)) = W(S) log₂ M.

W is the normalized mean width of the convex hull. A singleton gives zero, a segment its length, and a planar polygon half its perimeter. For a product of independent labels add their prices. This is an exact formula for this special tensor family, also used by the [December 11 manuscript](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L153-L181). The label dimension M counts symbols. It does not directly count bytes, tensor elements or requests.

| Mathematical result | What a planner can borrow | Limit on attribution |
|---|---|---|
| [Wire and tree bounds, movement of an index](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/prices.tex#L32-L68) | A binary label costs at least the terminal diameter and at most the sum of edge lengths of any connecting tree. Moving an M-dimensional index by distance l changes the price by at most l log₂ M. Compare possible routes at fixed terminals. | A route gives an upper bound for a mathematical construction. A more expensive upper bound does not prove a route is slower. |
| [Copying a common label](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/ew.tex#L43-L56) and [convex-hull corollary](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/ew.tex#L268-L273) | If the same basis label is readable at every site in S, another copy at z increases price by at most [W(S ∪ {z}) − W(S)] log₂ M. A point inside the hull adds zero. | A shared-memory replica can cost space, a fill and a barrier even when this increment vanishes. |
| [Joint convexity of placement](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/prices.tex#L471-L481) | Coordinated interpolation of positions for the same tensor admits an upper bound by a coupled average of endpoint prices. | Legal blocks, memory spaces and register limits are discrete. The result does not authorize rounding a continuous optimum to an optimal launch. |
| [Weighted sum inequality](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L5218-L5228) | For same-format summands on sites of width W>0, the price supremum of their sum is bounded by their largest supremum plus W log₂(number of summands). | Alternative implementations in an autotuner are choices. They do not form the algebraic sum in this theorem. |

### A check against rediscovering a cut objective

Take a *formal* packed table whose cells range independently over all 16 nibble symbols, including zero. For a fixed address trace, assign one label to each cell, with support consisting of its source and all destinations requiring that symbol. On a line the price is four times the sum of the spans of the supports. Sorting the sites, each span equals the sum of the gaps crossed by that support. Consequently the price equals the weighted cut count integrated along the line. A conventional calculation using the same gaps and cuts gives the identical order.

The [ATG appendix on the Gaussian cut formula](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6481-L6528) gives a higher-dimensional interpretation for tensors indexed by finite abelian subgroup codes. A repeated nibble is the diagonal subgroup of copies of the cyclic group of order 16. Its log₂ flattening rank across a cut is four if the cut splits its support and zero otherwise. Independent cells multiply ranks. The appendix integrates log ranks over Gaussian-directed cuts. This uses ordinary spectral systems. The use of cyclic labels alone supplies no arithmetic-specific advantage.

The example models the storage format. The fitted entries are fixed, positive and correlated. A single known entry has no free 16-way index. A pair of packed cells is fetched as a byte even when only one nibble is consumed. A model using addresses, cache sectors or score values instead must declare a separate alphabet and its sites. These distinctions matter when comparing with [conventional partitioning and caching](RELATED.md).

## 2. Which part requires arithmetic?

[ATG Theorem 5.8](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1182-L1184) supplies modular spectral flats. In the binary specialization of [Theorem 8.1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1862-L1910), Y is a product of shared labels of total price w. At the same sites and in the same bases require

    Y = Z + L + G,    Z ∈ 2^(−b) ℤ,    G ∈ 2^q ℤ  entrywise, b ≥ 0, q ≥ 1,
    ε = ‖L‖F / ‖Y‖F,    α = log₂(1+3ε),    β = b/(b+q),    θ = 1−α−β > 0.

For the supremum P of the ordinary spectral values on the whole flat and K(A)=max(0,P(A)−w), with K(0)=0, the theorem gives

    θ [w − P(Z)] ≤ α K(L) + β K(G) + W(S) entropy₂(θ,α,β).

Here L is numerical error and G is a divisible correction. A small residual alone says nothing about divisibility. With exact integral Z and L=0, take b=0. The correction terms vanish and P(Z)≥w, even when the integer entries differ from Y by multiples of two. With G=0 and Z=Y the ordinary Euclidean calculation already gives equality.

The GPU contract preserves a signed integer score represented modulo 2²⁶. Four-bit storage concerns factor values. It supplies no fractional denominator b and no numerical approximation to this score. For an exact integral **sharing surrogate**, the two-error formula at b=0 and ε=0 gives the same target price for every positive q. A planner using this specialization has no new precision-dependent ordering. Adding a penalty just for masking or unpacking would measure conventional instruction work.

The [V5 transfer](../scores/THEORY.md) established a conditional capacity certificate after restricting a complete four-axis score table, removing a crossed term and normalizing an invertible binary minor. It required two particular feature pairings. The direct CUDA implementations access the other pairing. Equality of a sample of returned scores cannot transfer that certificate to this menu.

## 3. Scheduling and screening boundaries

The [ATG two-phase circuit lemma](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L5974-L6097) concerns a complex matrix product with copied basis-index outputs, specially restricted reads, asymptotic size conditions and low-rank corrections. Its [prescribed routes](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6118) motivate tracking where a symbol is needed over time. A tile fill followed by a compute phase does not establish those read, rank or payload hypotheses. Similarly, [Corollary 1.2](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L261-L270) requires actual tensor powers and asymptotic precision conditions. Replaying a batch or reusing an output does not multiply independent tensor entries.

For [these kernels](variants.cu), pairing neighboring or separated requests can expose identical arguments in one thread. Reusing the computed scalar then follows from deterministic equality. Staging rows introduces intermediate copies. Both changes preserve the required output. With fixed terminals, the mathematical **target** price is unchanged. A varying ranking comes from the proposed construction, grouping of consumers, placement coordinates or separate resource penalties. Using those to predict runtime or discard candidates is a heuristic.

**Embedding check.** Even a symmetric communication model can resist a Euclidean embedding. Consider a unit star with one source and three leaves, each pair of leaves at path distance two. Scale any embedding to avoid contraction. Write x₁,x₂,x₃ for displacement vectors from the source and D for maximum stretch. Then

    12 ≤ Σ_{i<j} ‖xᵢ−xⱼ‖² = 3 Σᵢ ‖xᵢ‖² − ‖Σᵢ xᵢ‖² ≤ 9D².

The best distortion is 2/√3, attained by an equilateral triangle centered on the source with side two. This is a calculated example for a toy hierarchy. It does not measure distortion on the laptop. A line faithfully represents a single additive path. A fixed symmetric distance cannot encode different latencies for the same endpoints under cold and warm cache states. Even a uniform dilation rescales mathematical prices while leaving the CUDA program intact.

**Decision rule for claims.** If a network of wires were required to realize the entire abstract label tensor by local linear maps, a wire sum strictly below w would exclude it by monotonicity. The same argument covers the exact congruence case above when all its assumptions hold. In the present task the kernels return scores, read fixed lookup tables and may exploit data-dependent reuse. The experiment has no proved geometric lower bound on their elapsed time. Keep hard hardware feasibility checks separate and score any shortlist against the measured exhaustive menu, including lost winners and near-winners as specified in the [protocol](PROTOCOL.md).
