# Mathematical review of the repeated-inference study

**AI-assisted independent review. No human peer review.** This assessment covers the original study's `AUDIT.md`, `ARITHMETIC.md`, finite tests, arithmetic decisions and mode-order selectors. It checks the use of published statements and the calculations. It does not establish the underlying preprint proofs or validate GPU timings.

## Findings on the recorded results

The mathematical interpretation is sound within the stated model. The [December 11 ATG manuscript](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L219-L283) uses base-two logarithms and convex-hull semiperimeter. The [modular plane theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1182-L1184) provides the hypothesis for [Theorem 8.1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910) and [Theorem 8.3](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2205-L2214). In [Feng §14.4](https://arxiv.org/html/2612.21913v1#S14.SS4), each target wire costs $2n$, gathering costs $4n$, and the selector costs at most one semiperimeter. Both excess terms vanish. Projection gives the stated real error floor.

I recomputed all 1,344 binary decisions with 90-digit decimal arithmetic using the square formula. All matched. The joint test excludes 31 of 56 raw settings and 55 of 280 wrapped settings, including 25 exact and 30 positive-tolerance cases. The smallest nonzero absolute margins were 0.004 for the raw floor comparison and about 0.01195 for the wrapped inequality. This check does not supply certified intervals.

## Issues and recommendations

**Major for unrestricted software use, outside the reported grid.** In the reviewed `arithmetic.py`, setting $n=66$, $m=v=495005258276837724134365$ and zero tolerance produces an unsupported raw exclusion. The computed gap of $8.01\times10^{-15}$ becomes a floor of $7.45\times10^{-8}$ before the guard runs. With $a=\log_2(m)/(2n)$, 120-digit evaluation of $n(\sqrt2-a-\sqrt{1-a^2})-1$ gives approximately $-1.61\times10^{-25}$. This witness is inconclusive. Apply a conservative margin to the gap before the square root and add a regression test. Use interval bounds for certified exclusions.

**Moderate for reproducibility.** Exact recovery forces the unwrapped table to be integral. The sweep uses effective $b=0$, while the original `retrieval_test` retains nominal $b$ and misses 12 of those 25 exclusions. Document the distinct entry points or align them. The count 55 describes equation (14.6) only. As a separate sensitivity check, [Feng's equation (14.7)](https://arxiv.org/html/2612.21913v1#S14.SS4) with two copies adds the case $n=48,b=0,q=8,\epsilon=0.1$ with margin 0.04539.

**Scope.** For $b\ge1$, the first bank can test $i=k$ and the second can test $j=l$. Together they produce $X=([i=k]+[j=l])/2$ with $d$ channels each. Every row has the correct unique maximum, yet full-table relative error is $\sqrt{(d-1)/2}$. An exclusion therefore cannot rule out perfect top-1 accuracy. On the neural side, `choose` passes no specification and records an abstention. Exact integer enumeration of all 24 orders confirms the common optimum 3201 for the line and size rules. Repeated calls provide no tensor-power construction or evidence of an arithmetic speedup.

Reviewed SHA-256 digests for the original files

~~~text
91beda1941d6d747e27b5430f8dcad901fe28c40d7159342a8d7189f64eb4c55  arithmetic.py
153c86554874dde386d985767793e71b21c4aa6cf9607ec615fe8e153ee65a98  results/arithmetic_ablation.csv
~~~
