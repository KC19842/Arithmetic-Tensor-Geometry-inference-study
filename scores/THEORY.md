# When the square test applies to learned scores

This is an exploratory deduction from the [ATG manuscript](https://github.com/openai/math/tree/main/preprints/Arithmetic-tensor-geometry-December-11-2026) and the [V2 square inequality](../calibration/THEORY.md). The deduction and experiment have no external peer-review endorsement. The numerical certificates are conditional on the cited mathematical results.

## Score and competing implementations

For three h-bit fields on each code, let d = 2^(3h). The fitted integer tables f₀, f₁, f₂ define

    P(i,k) = ∏ₐ fₐ[iₐ,kₐ]
    C(i,j,k,l) = P(i,l) P(j,k)
    T(i,j,k,l) = 2 P(i,k) P(j,l) − C(i,j,k,l).

Every quadruple of codes is in scope for the full-table experiment. The following two-bank class deliberately fixes the accessible pairs. No time or storage limit is implicit.

    X = Σₐ Aₐ(i,j) Bₐ(k,l) + Σᵤ Fᵤ(i,l) Hᵤ(j,k)
    m + v ≤ K, with m terms in the first sum and v in the second
    X ∈ 2^(−b) ℤ entrywise, G ∈ 2^q ℤ entrywise
    T = X + L + G,   ‖L‖²_F ≤ E².

The factors can be real. X is the final sum before decoding. The script takes an integer absolute squared budget E². A sample loss, a classifier accuracy, a relative error on the learned table or intermediate nonlinear rounding would give different contracts. In particular **the fast CUDA evaluator can read i,k directly**. It is outside this factor-access restriction. Permitting a third pairing allows the displayed formula immediately.

## Transfer to two shared labels

Let r be the rank of P over the binary field. P is a Kronecker product in the order f₂, f₁, f₀ when field zero is least significant. Hence r is the product of the three binary ranks. This tensor product comes from the model definition. Repeating digit queries does not form a tensor power.

* For q=1 the choice X=−C works exactly at v=1 with unrestricted factors. The direct term vanishes modulo two.
* For q≥2, first form Z=X+L=T−G. The integer tensor U=(Z+C)/2 is congruent to P(i,k)P(j,l) modulo two. Division occurs on the corrected sum. Individual entries of X+C may be fractional. On the factor side this adds **one** second-bank term and scales every term by 1/2.
* Take an r by r minor M of P nonsingular over the binary field. Use its rows on i,j and its columns on k,l. Apply the 0/1 integer lift of the binary inverse of M on i and j. The transformed U is integral and congruent to [i=k][j=l] modulo two. Local maps preserve both bank decompositions. At r=0 the procedure abstains.
* Because T and G are integral and X has the stated grid, every nonzero L entry has magnitude at least 2^(−b). Consequently S=4^b E² bounds its support. Before making any basis change, write L as at most S simple coordinate tensors. Each remains simple or becomes zero after restriction, scaling and the local maps. Its new coordinate support and Frobenius norm may grow. We use neither as an error bound.

The [small-tensor test](test_transfer.py) constructs nonzero modular lifts and grid errors with both invertible and deficient kernels, then explicitly performs these maps. The all-ones test has r=1 and T=1. A certificate using the ambient d regardless of singularity could be unsound.

## Which mathematical step uses arithmetic?

Use the plane from [ATG Theorem 5.8](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1182-L1184). For r≥1 set n=log₂ r. The shared-label alphabet can have arbitrary integer size. The [exact congruence clause of Theorem 8.1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910) lower-bounds the planar spectral value of the **transformed corrected** tensor by 4n. This is where modular comparison matters. The numerical error has been moved into a sum of simple terms. We do not substitute a transformed norm into the two-error entropy inequality.

The rest uses ordinary geometry. Use a square of diagonal two with cyclic terminals i,j,k,l, semiperimeter 2√2. The [V2 derivation](../calibration/THEORY.md) optimizes the two internal sites for each adjacent pairing and uses [subadditivity](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L5218-L5228) before taking the supremum. For positive widths define

    z(a) = min(log₂(a)/2, n/√2)
    B(a) = 2^[z(a) + √(n² − z(a)²)].

A missing bank contributes zero. The normalized value of a simple correction is at most one. Thus feasibility requires

    2^(√2 n) ≤ B(m) + B(v+1) + S ≤ 2B(ceil((K+1)/2)) + S.

The last step uses monotonicity and concavity, including a missing bank by the concave extension to zero. This covers every split of every smaller capacity. No independence of the learned fields in the handwriting distribution is needed.

[planner.py](planner.py) keeps the full rank r. For Q=4096 the bit length of r^Q minus one rounds Qn down, and the bit length of (r^Q−1) rounds Qn up. For w=ceil((K+1)/2), the bit length of (w^(Q/2)−1) rounds Q log₂(w)/2 up. The capped exponent is increasing in both n and the uncapped log-width. The code rounds square roots outwards, then calls the [V2 integer exponential enclosures](../calibration/certificates.py). A positive integer margin certifies the strict inequality. A nonpositive margin leaves the question open. The CSV uses zero placeholders for inactive square tests at q=1.

**No-wrap ablation.** When G=0 one can add C, divide by two, and invert a real minor directly. Ordinary Euclidean geometry suffices. We separately lower-bound the real rank by reduction modulo 65,521 as well as modulo two, taking the larger product. A nonzero determinant modulo either prime remains nonzero over the reals. The no-wrap column always concerns the original signed target, including on rows labeled with small q. It cannot replace the modular argument when arbitrary lifts are allowed. Conversely, if an exact decoder forces canonical signed 26-bit X, the target already fits, so G=0. An arithmetic-specific advantage in that practical case would be unsupported.

## Conventional controls

**A single restricted slice.** For q≥2 use the same binary minor M. Choose an i row with at most floor(S/r) affected entries and a column k with odd p=M(i,k). On the remaining j,l axes the corrected matrix is

    2p M − M[:,k] M[i,:] + 2^q W

for some integer W. Without W its determinant is 2^(r−1) p^r det M by the matrix determinant lemma. Every term with W contains at least r powers of two, since at most one column can come from the rank-one subtraction. The determinant stays nonzero. X restricted this way has rank at most K, and the errors have rank at most floor(S/r). Hence K+floor(S/r) ≥ r. This directly tests the original score without charging an extra channel.

A t-row, t-column restriction of the usual crossed flattening can demand at most tr rank. For the panel's open rank cases K≥d≥r, the balanced split already supplies the upper cap K(1+t²)/2 ≥ tr for both orientations. Testing these inequalities cannot exclude all splits there. The panel makes no optimality claim against all algebraic lower bounds.

**Rank-limited features.** If every candidate factor matrix has real rank at most ρ, flatten the original corrected table as ij against kl. Its residue on the minor equals (M⊗M)(2I−swap) modulo two, of rank r². In the other flattening il against kj, the corrected table after adding C and dividing by two has rank r² by its residue. Undoing the addition costs at most one rank there. Each feature contributes at most one rank in its own flattening and ρ² across it. Adding the inequalities yields

    (1+ρ²)K ≥ 2r²−1−2S.

The sensitivity panel uses ρ=2^(h+3). This is an additional structural assumption, absent in the general screen. Dense feature storage is another powerful practical filter. Just one unrestricted pair table at d=2²⁷ and one byte per entry would occupy 16 PiB. Implicit factors need a separate resource model.

**Catalog control.** Restrict all four axes to distinct observed codes and recompute the binary rank of that actual kernel. At exact recovery the rank test excludes K<r. If the square remains open at K=r it also stays open above r by monotonicity. This tests incremental *total-width* exclusions only.

## Open questions and review

AI-assisted checks challenged the rank transfer, the order of division and correction, and the relevance of the full alphabet. They motivated the singular-kernel, factor-rank, catalog and no-wrap controls. The tests check implementations and small instances. Independent mathematical review is still needed.

1. Which reachable code sets from real encoders are large enough for this lower bound to improve a practical design decision?
2. Can a stronger conventional lower bound also remove the unrestricted candidates? The smallest feasible widths remain unknown.
3. Can any such design beat native cross-pair access at matched quality and total cost? The current experiment supplies no such example.
4. Are there useful deployments with genuine arbitrary modular lifts and a global numerical guarantee? No distributional or task-accuracy guarantee follows from this absolute budget.
