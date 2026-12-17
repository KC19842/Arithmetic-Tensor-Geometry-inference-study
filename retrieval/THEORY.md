# Earlier calibration study

This is the original general-purpose bound. See [the structured family proof](COLLISIONS.md) for the tighter check used in this experiment.

## A support bound for fixed-point two-bank retrieval

This is an exploratory derivation using preprint results. No priority claim is intended. The inequality below is a necessary condition. A passing proposal may still be impossible.

## The contract

There are d = 2ⁿ labels for each of i, j, k and l. The target is Y[i,j,k,l] = [i=k][j=l]. The complete pre-decoding table X has the form

    X[i,j,k,l] = Σₐ A[i,j,a] B[k,l,a] + Σᵤ C[i,l,u] D[j,k,u].

The sums have at most m and v channels. These are ordinary real factorizations, with no integrality requirement on individual factors. Each final X entry must lie on the 2⁻ᵇ grid. The decoder adds an entrywise multiple G of 2ᑫ with q ≥ 1. The residual L = Y − X − G satisfies ‖L‖F ≤ εd, where d = ‖Y‖F. See [Feng §14.1](https://arxiv.org/html/2612.21913v1#S14.SS1).

Contract matters. A nonlinear gate after summation, clipping, a third bank, unrestricted intermediate rounding, a sampled loss, or a top-1 objective can invalidate the correspondence. It is insufficient to call an ordinary floating-point model quantized. A batched neural request is not assumed to be a tensor power.

## Proposition

Define the following quantities for positive widths.

    T = 2^(√2 n)
    z(a) = min{ log₂(a)/2, n/√2 }
    B(a) = 2^[ z(a) + √(n² − z(a)²) ]
    S = floor(4ᵇ ε² d²)

Under this contract and the cited planar spectral results, every feasible proposal satisfies

    T ≤ B(m) + B(v) + S.                                     (1)

In particular, whenever T > B(m)+B(v), the relative error is at least 2⁻ᵇ √ceil(T−B(m)−B(v)) / d. All square roots of counts use a nonnegative argument. The only information about q used in (1) is q ≥ 1.

### Derivation

1. Every nonzero residual has magnitude at least 2⁻ᵇ. Consequently L has at most S nonzero entries. Write it as a sum of at most S simple coordinate tensors, retaining signs and magnitudes.
2. Put the terminals in cyclic order around a square at (±c,±c) with c = 1/√2. Its semiperimeter is Δ = 2√2. Both desired labels travel across diagonals of length two. Thus w(Y) = 4n. The corrected tensor Z = X+L = Y−G is integral and congruent to Y modulo two. The exact congruence clause of [ATG Theorem 8.1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910), using [Theorem 5.8](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1182-L1184), gives P₂(Z) ≥ 4n. Only Z is reduced modulo two.
3. For each ordinary compatible spectral system H on the plane, set φ(U) = 2^(H(U)/Δ), with φ(0)=0. An ordinary sum is a restriction of a direct sum, so φ is subadditive. A nonzero simple tensor has φ=1. This is the [weighted sum inequality](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L5218-L5228) before taking the supremum. Hence φ(L) ≤ S.
4. For a bank of width a, connect its two neighboring pairs of corners through two internal sites, one on each side of the center at distance h. Four wires have dimension d, and the internal wire has dimension a. Contracting at the internal sites realizes the factors, as in [Feng §14.4](https://arxiv.org/html/2612.21913v1#S14.SS4). Rotating the square serves the second bank. The normalized wire cost is

       [4n √(c²+(c−h)²) + 2h log₂ a] / (2√2).

   Choosing h = c(1−z/√(n²−z²)) gives log₂ B(a). When z reaches n/√2 the sites coincide at the center, where gathering all labels suffices. These are upper bounds for every H.
5. Apply the sum inequality at the original corners after the internal sites have trivial outputs. For every H, φ(Z) ≤ B(m)+B(v)+S. Taking the supremum gives (1), since 2^(4n/Δ) = T. The proof uses the exact arithmetic consequence on Z and an ordinary sum bound for the correction. No claim about hardware distances enters the proof.

This is distinct from substituting ε into the entropy term of the two-error inequality. In particular (1) can help when q is small relative to b, but can become vacuous at looser tolerances. The conventional grid-support rank test performs an analogous count under a single matrix flattening. Its scope is different from (1).

## One witness covers a range

B is increasing and concave. To see this, put f(z)=z+√(n²−z²). Up to the cap, f′ decreases from 1 to 0 and B′(a)=B(a)f′(z)/(2a). Here B(a)/a is nonincreasing because its logarithmic derivative with respect to log a is f′(z)/2−1 ≤ −1/2. The two nonnegative factors of B′ are therefore nonincreasing. After the cap B is constant, and its derivative joins at zero.

For K=m+v, concavity gives B(m)+B(v) ≤ 2B(K/2) ≤ 2B(ceil(K/2)). Monotonicity then covers all smaller total widths. Given a common n and b and the loosest ε, one strictly positive integer witness for the rounded-up balanced split rules out every such partition and every tighter ε. The [shape planner](https://github.com/KC19842/atg-inference-study/blob/d0428410e146eaabc6dd124a58ade5364b7a722d/calibration/shape_search.py) uses floating point to locate a possible cutoff and integer bounds to authorize it. A failed witness retains the work. The chosen conservative cutoff can miss some exclusions.

## An example with exact inequalities

Take n=21, m=v=2²⁰, b=1, q=7 and ε=1/1024. The support budget is 2²⁴. The conventional restricted-rank cap is one. The earlier one-copy and tested higher-copy inequalities give no exclusion. Here B(m)=B(v)=2^(10+√341) and T=2^(21√2).

Since √341 < 18.5 and 21√2 > 29+5/8, the difference T−2B(m) exceeds 2²⁹(2^(5/8)−√2). Now 2^(5/8) > 3/2 and √2 < 23/16. The difference therefore exceeds 2²⁵, strictly greater than the error budget 2²⁴. This example needs no numerical approximation of a transcendental function.

## Checking numerical decisions

[certificates.py](certificates.py) uses integer operations only. For Q=2^depth it rounds the exponent of T downward by computing floor(√(2n²Q²)). It bounds Q log₂(a)/2 above by the bit length of a^(Q/2)−1. It then uses monotonicity up to the cap and upward square-root rounding for the exponent of each B. Repeated integer square roots enclose the fractional powers of two with endpoints scaled by 2¹¹². Multiplications round outwards. A certificate requires a strict positive lower bound for T−B(m)−B(v)−S. The method tries depths 8, 12 and 16.

Each [witness](https://github.com/KC19842/atg-inference-study/blob/d0428410e146eaabc6dd124a58ade5364b7a722d/calibration/results/certificates.csv) refers to a line of [screen.csv](https://github.com/KC19842/atg-inference-study/blob/d0428410e146eaabc6dd124a58ade5364b7a722d/calibration/results/screen.csv) with the header at line 1. The script certifies the arithmetic of (1) for those rows. It does not certify the underlying preprints, economic value, or the separately implemented floating-point comparators. See the [AI-assisted derivation check](https://github.com/KC19842/atg-inference-study/blob/d0428410e146eaabc6dd124a58ade5364b7a722d/calibration/REVIEW.md).

## Comparators

The restricted rank cap minimizes (m+vr²)/(rd) and its swapped version over integer r in [1,d]. For m≥v the displayed orientation is smaller and the minimum is reached at a clamped integer next to √(m/v). Compare with the determinant floor (1−ε²)(q−log₂(1+ε))/(q+b) from [Feng §14.2](https://arxiv.org/html/2612.21913v1#S14.SS2) and grid floor 1−S/d². The latter follows by restricting i,k to r labels with at most Sr/d retained errors and using the ordinary rank of the resulting integral corrected table, which reduces to an identity modulo two. The [additional unequal-width boundary condition](https://github.com/KC19842/atg-inference-study/blob/d0428410e146eaabc6dd124a58ade5364b7a722d/calibration/BOUNDARY.md) concerns m+v=d only. It does not trigger on the GPU panels.

The preceding ATG comparator is the midpoint rectangle from [Feng §14.4](https://arxiv.org/html/2612.21913v1#S14.SS4), equations (14.6) and (14.7) for k from 1 through 4. Exact recovery allows effective b=0. For positive tolerances we test the supplied b. For k>1 the copy construction concerns actual table powers in the inequality. No neural request counts enter it.

Two diagnostic alternatives appear in the decision CSV. The coarse screen replaces B(m)+B(v) with 2 max{B(m),B(v)}. The clean-subtable approach deletes at most floor(S/2) first-field and ceil(S/2) second-field labels. Assign half the erroneous entries to removal by i, the rest by j, and delete the same labels on k,l. At least d−ceil(S/2) labels per field remain. If at least two survive, test exact congruence on the error-free subtable using that smaller alphabet and the original width caps. No comparison is claimed against every possible classical or geometric bound.
