# Exploratory V4 plan

The starting point is the [V3 collision experiment](https://github.com/KC19842/atg-inference-study/tree/research/v3-structured-retrieval). Its one-channel-per-pair assumption makes the width decision elementary. We now allow multiple signed channels. The threshold construction and the qualitative expectation of width savings are known before GPU timing. This plan is local, with no independent preregistration.

## Questions

1. Can an explicit exact decomposition improve both logical bank widths at the 21-bit size? What changes with the correction modulus? Use odd n, with each bit assigned to one of the two bank pairings. Split the product expansion by strict majority. For each resulting bank compare its ordinary integer representation, a modular support cover and modular elimination. Count small blocks exactly and mark any analytic upper bounds for larger ones. Record the geometric screen on real candidates. Keep ATG, elementary algebra and CUDA engineering separate.
2. When the factors fit on one GPU, does the resulting change in width save time? Compare the actual factor arrays for n = 5 and 7 with correction moduli 2, 8 and 128. Include V3's exact block construction as a dense comparator, the unreduced integer majority bank, a modular cover and rank reduction. Use the same device and a common signed INT8 dot-product kernel. At modulus two give every factor method an additional packed-bit implementation. Include direct equality as the main practical alternative. A dense-factor comparison alone cannot establish an application speedup.

## Checks and measurement

Verify the low-bit identity and the integral basis change. For small sizes, compare complete explicit factors with independently calculated bank entries and their sum. For larger cases use deterministic boundary and random checks, explicit powers-of-two arithmetic and independent formula checks. Use the same queries and exact target for all CUDA paths. Record physical padding, factor sizes, setup exclusions and output hashes. Do not extrapolate GPU latency to 21 bits.

Use two seeds 52813 and 92761, three warm-up rounds per condition, 21 paired timed rounds, common query order within a comparison and randomized arm order. Exercise both a broad set of inputs and a small repeated set. Include matches, ordinary misses and cross-bank cancellation patterns. Measure wall time and device events after initialization with resident inputs and prebuilt factors. Summarize medians and paired ratios with descriptive percentile 95% intervals from 4,000 resamples. Include the cost of constructing factor arrays separately. Claims are conditional on the measured device, sizes, representation and data.
