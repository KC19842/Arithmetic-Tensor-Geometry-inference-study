# Fixed-point screening protocol

Written before executing this extension. It is exploratory and builds on earlier synthetic results in ARITHMETIC.md. No statistical model is fitted.

- Compare a finite determinant plus grid-support rank test against the same test followed on survivors by the existing arithmetic rectangle screen. Count each exclusion once. Also record both individual predicates on every row.
- Use two deterministic size panels for d = 2ⁿ labels per field. The reference panel has n = 4, 8, 12, 16, 20, 24, 28, 32. The reserved panel has n = 6, 10, 14, 18, 22, 26, 30, 34. The reserved sizes were absent from the previous arithmetic sweep.
- For each n include nine width pairs (m,v). In order these are (1,1), (d,1), (d/4,d/4), (d/2,d/2), (d,d), (2d,d/2), (2d,2d), (d²/2,d²/2), (d²,1). The final two can exactly realize the target by partitioning its d² nonzero entries between the banks.
- Use one integer exact-recovery case with (b,q) = (0,8). For positive error thresholds 1/128, 1/32, 1/8 and 1/2 cross all four grids (0,8), (1,7), (4,4) and (1,31). All targets are global relative Frobenius errors. No input-specific rounding or weight training is assumed.
- Time filtering the reserved panel only in a single Python process. Use three warm-up sweeps, 25 paired rounds, randomized case and method order, seed 96631. Compare baseline, baseline plus the full screen, and baseline plus the screen with per-sweep memoization by width and field size. Charge fresh cache filling within each timed sweep. Report per-proposal latency and total extra time per additional exclusion with paired median bootstrap intervals. The latter is an estimated break-even cost under a common downstream cost assumption.
- Include separate checks against exact small tensor examples, exhaustive rank-bound minimization at small dimensions and all feasible-control rows. Count arithmetic decisions, never infer elapsed GPU time or feasibility from abstention.
