# Internal mathematical check of the sparse correction bound

This is an AI-assisted derivation check. External peer review remains outstanding. The proposed inequality follows under the [fixed-point contract](THEORY.md) and the cited preprint statements. This checks their application, with no independent verification of the underlying spectral existence theorem.

**Arithmetic step.** Let d=2ⁿ with n>0, q≥1, b≥0, X on the 2⁻ᵇ grid and G entrywise divisible by 2ᑫ. With L=Y−X−G, the tensor Z=X+L=Y−G is integral and Z≡Y mod 2. Thus [ATG, Theorem 8.1, lines 1891–1907](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1891-L1907) gives 𝒫₂(Z)≥w(Y), using [modular flat existence, lines 1182–1184](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1182-L1184). This uses the explicit exact congruence clause, equivalently a zero residual and denominator exponent zero for Z. The original L still has entries on the 2⁻ᵇ grid, so its support size s is at most S=⌊4ᵇ ε² d²⌋. No bank or individual component is reduced modulo two.

**Ordinary upper bound.** The supremum 𝒫₂ concerns ordinary whole-plane spectral systems. For each such system on the four corners let φ(T)=2^(H(T)/Δ), Δ=2√2. A sum is a restriction of a direct sum by folding the local blocks at each corner. Hence φ is subadditive, and each nonzero coordinate tensor has φ=1 by [ATG, lines 219–239](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L219-L239). In particular φ(L)≤s.

Place the corners cyclically at (±c,±c) with c=1/√2. Each pair of opposite corners has length two, hence w(Y)=4n. For one bank of width a≥1, put its two internal sites at (0,±h), after rotating the square if needed, with 0≤h≤c. Join each corner to the site on its side with one d-valued wire. Join the two sites with an a-valued wire. The two site contractions can implement the two factors of the matrix product. By compatibility the extra trivial outputs can be deleted before summing at the four corners. If h=0 gather everything at the center. The cost divided by Δ is

    [4n √(c²+(c−h)²) + 2h log₂(a)] / (2√2).

Set z=min(n/√2, log₂(a)/2). Substitution of h=c(1−z/√(n²−z²)) gives log₂ B(a)=z+√(n²−z²). Thus φ(Z)≤B(m)+B(v)+S pointwise. Taking the supremum and using the arithmetic step proves

    d^√2 ≤ B(m)+B(v)+S.

The proof only needs a pointwise upper bound for every ordinary system. It never interchanges a supremum with an additive operation. Width zero, if allowed, is handled separately with B(0)=0.

**Conventional check.** Restrict i,k to r common labels as in the [earlier study](https://github.com/KC19842/atg-inference-study/blob/f39deb72cd69c24c06befc5058064626f2ae44f6/SCREENING.md). Each nonzero of L is retained with probability at most r/d. Some restriction retains at most ⌊Sr/d⌋ errors. Its Z has rank rd by its identity reduction modulo two. Therefore rd≤m+vr²+⌊Sr/d⌋, with the mirrored inequality after swapping banks. With the unrounded support budget, this reproduces the study's grid-support rank test. The integer floor on S can sharpen that test at rounding boundaries. This comparison supplies no general obstruction to stronger conventional tests.
