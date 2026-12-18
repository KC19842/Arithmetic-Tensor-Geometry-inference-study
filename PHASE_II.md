# Phase II · What helped repeated inference?

**Use ordinary packing for a compact score head. Use a small, measured set of schedules when tuning is worth its startup cost. The current evidence does not justify an arithmetic tensor geometry (ATG) accelerator.** All measurements here used one RTX 4060 Laptop GPU.

## Conventional engineering

[V5](scores/README.md) measured 2.37× and 2.38× on the same narrow 24-bit-code workload. Those results remain attributed to four-bit packing. In the [new 72-case study](packing/README.md) the 24-bit median was **1.79× for the GPU kernel** and **1.06× including host transfers**. Some inputs became slower.

Symmetric tables allowed an exact triangular layout. A simple choice between that and standard packing achieved **1.089×** additional kernel speedup over standard packing across 96 new cases, falling to **1.006×** with transfers. Conversion made one-off use unattractive. The original packed layout remains the safer default for changing demand.

The [image-to-score experiment](phase2/README.md) included a frozen encoder, code construction, scoring and transfers. For 8,192 fresh-image requests at FP32, byte and packed times both rounded to about 7.6 ms. Every tested full-precision score matched. The earlier matching accuracy remains 90.85% versus 96.41% for the classifier. A [high-recall filter](packing/MATCHING.md) still missed 50 true matches and cost more than direct cached verification.

## Geometry, arithmetic and search

After a [synthetic gate](planning/PROTOCOL.md), we measured every legal option in a ten-plan packed menu. On [96 confirmation cases](planning/README.md), the combined geometric and hardware rule and a cheap stride-reuse rule both came within 5% of the fastest measured plan **87 times**. Their paired kernel speed ratio was **0.9994×** (95% cluster interval 0.9955–1.0037). The geometric term helped a weaker hardware formula. It did not separate reliably from the strongest conventional comparisons.

The [two-site projection](planning/MODEL.md) reduces to counting distinct cells. Keeping its top five lost every fastest option in 26 of 96 cases. In a separate 36-case [live compilation study](planning/results/live/summary.csv), its median startup was 178 ms versus 334 ms for tuning all ten. The first five choices from earlier conventional timings needed 129 ms and retained a fastest option in every case. Screening is useful, but the tested geometric filter is unsafe for hard exclusions.

The [source audit](planning/AUDIT.md) distinguishes auxiliary shared-label prices from physical GPU costs. The formal exact arithmetic calculation collapses to the Euclidean price. Actual hardware counters were unavailable. Model-based hit rates are sensitivity estimates. Compilation succeeded on twelve CUDA targets. Execution on other architectures remains untested.

| Attribution | Finding |
|---|---|
| A · Conventional engineering | Exact storage reduction and workload-dependent kernel gains |
| B · Geometric modeling | Improved one hardware score, no robust incremental win over matched alternatives |
| C · Arithmetic-specific | No independent decision signal under this exact contract |
| D · ATG-inspired heuristic | Changes some choices, with sensitivity to arbitrary coordinates |
| E · Planning and search | Conventional pruning reduced actual startup on this panel |
| F · No demonstrated increment | Overall conclusion for ATG-specific acceleration |

**Research decision.** Retain the negative controls and retire this geometry-only pruning rule for production use. A further ATG study would be most informative on a system that actually enforces the information-sharing restrictions of a theorem. A second physical GPU would be the best next test for the engineering branch.

[Branch A](packing/README.md) · [Branch B](planning/README.md) · [Source comparisons](planning/RELATED.md) · [Run and verify](phase2/README.md) · [Versions](VERSIONS.md)
