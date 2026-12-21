# Review notes and reproducibility

The finite lemma in the V17 brief survived the checks below. This is an internal mathematical audit. The supplied checker, the independent code and finite examples cannot establish the upstream theorems or replace external review.

## Provenance and prior results

The baseline is [V16, cad2d31](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/cad2d31693e8957f6e1fdeb917246aa5d9c76bb1/v16). The V16 file manifest has SHA-256 `452fb76e3f910111a41c23d89a4ba5f0886927fd1b92a4f64405d2b67ab93890`. The runner verifies its 58 entries and the V15 inputs before replay. No V16 file is modified.

| Imported step | Source | Use in this draft |
|---|---|---|
| Local maps, products and ordinary sums | [ATG lines 671–691](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L671-L691) and [V16 audit](../v16/AUDIT.md) | Combine linear maps and price full-width interpolation at a fixed ordinary evaluation |
| Diagonal price | [Flat law](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L819-L832) | Charge a shared index on precisely the sites where it is used |
| Convexity and wire transport | [Joint convexity](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L694-L706) and [moving indices](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L637-L669) | Bound the auxiliary marker tensor by its vertex placements and construct the resulting types with three ordinary wires. The placement of the input tensor stays fixed |
| Modular flat and congruence | [Existence](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1279-L1288) and [modular approximation](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2012-L2064) | Lower-bound the supremum for an integral tensor congruent to the full product modulo two |
| Valuation and first-hit cover | [V15 traces](../v15/TRACES.md) and [V16 review](../v16/AUDIT.md#common-reader-proof) | Pay for one preimage per output and preserve parity after division |
| Polynomial filters and entropy of label covers | [V16 filter](../v16/PROOFS.md) and [label cover](../v16/RELAY.md#1-a-covering-charge-by-label) | The label-wise entropy argument is needed for the narrower histogram bounds in the separate split proof. The finite XOR argument uses an explicit translation cover |
| Remote signs | [V16 consistency detector](../v16/PROOFS.md#4-test-agreement-only-among-remote-readers) | The new proof adds a shift on the private seed and parity tests on powers with a strict lift-surplus condition |
| Experimental record | [V16 decisions](../v16/DECISIONS.md) and [V16 stress tests](../v16/STRESS.md) | Import the case identities, interval logic and example to be tested |

The manuscript revision is `d8a83e95f2784780115951f4e26343f0de305676`, source blob `0a77d073455e0aad605714aed0fc009598b633a6`. The V17 brief proposed the separation of the two supports, the 5,000-copy construction and its 1.4771048 bound. This draft verifies the argument and develops the integer filter, changing contexts, compact code, concrete limitations and independent two-block estimate. No claim of publication priority is made.

## What the checks attack

| Risk | Test and outcome |
|---|---|
| A private coordinate changes the visible count | [All 65,536 sectors](sectors.py) matched the original generator. All 255 nonzero offsets and 64,770 ordered distinct pairs were checked separately. The sector census uses one representative per sector and the proved symmetries for other coordinates |
| Off-target words collide with the target projection | [Three-copy tests](adversary.py) check 25,600 cells including invisible bits, dense signed lifts and coincident higher degrees. Only a critical column colliding with the correct projection breaks cancellation |
| The two-part divisor destroys control of the lift | The integer code has maximum valuation eight on the selected changes. Tests cover 130,560 low transitions, all 9,176 high offsets, 326,400 lifted cells and 3,456 entries for the more general critical-column criterion |
| The reader must know another site's state | [Explicit subset contractions](finite_tests.py) check 28,992 entries at powers two through four using only the source to test membership. Another 8,960 cells vary numerical diagonal, error magnitude and lift. The compact code checks 195,840 ordered word pairs |
| Multiple covers cancel modulo two | The one-letter and two-letter examples explicitly restore 256 assignments each. In the second, 208 assignments have several possible pairs. One pair is selected at the source |
| A dense lift hides a parity error | The [projection proof](PARITY.md) requires every passing nonzero flip set to have strictly more positions outside the active set than inside it. The [checker](parity.py) tests small matrices, 12,288 three-copy entries, and a failure with equality |
| Double errors have two different columns | The [two-bit filter](REFINEMENT.md) imposes equality of the projected bad tuples before it divides. It checks 518,160 offset and symbol cases and 387,072 cells with lifts. The parity proof instead requires both offsets to be odd |
| Rounded constants decide the result | [Independent computation](independent.py) checks the three bit ceilings by direct integer inequalities, all 255 obstruction bounds, and convex hulls and log inequalities in 78-digit arithmetic. [The main checker](certify.py) uses outward rational bounds and fixed-point squaring |
| Two additive polynomials fail after integer division | [Marker tests](marker_check.py) check 37,120 cells, 7,424 scalar evaluations and 256 two-copy contractions. The cofactor determinant is zero over the integers at both bad columns. A shortcut based only on its binary reduction fails |
| Moving the auxiliary legs loses terms or introduces multiplicity | The [vertex reconstruction](results/marker_regroup.csv) checks 33,188 terms across 198 grouped placements, including extra readers at the common vertex |
| Optimizing the hub coordinate could cross the target | [Rational interval witnesses](BARRIER.md) cover the unit interval. The lower bound on this charge concerns only the stated three-wire estimate. A separate correction is strictly better on the same rows |
| The class count hides dependence on high-width letters | [Conditional bounds](CONTEXTS.md) test 17 distributions with matching global counts. Each conditional argument needs information about the actual numerical residual |
| A price bound for a conditional family enters the unrestricted table | [Replay](replay.py) uses the unrestricted two-block and marker bounds and valid prior floors. It checks 1,112 archived rows and 14,400 fresh policy rows against V16. [Independent interval arithmetic](check_changes.py) verifies all 128 newly decided signs |

[Negative controls](results/negative_controls.csv) show concrete failures under changed assumptions. An invisible unit error cannot be canceled by the visible-word test. A lift can cancel a pre-lift diagonal divisible by $Q^2$. Two unequal factors can swap and defeat the integer product code. None of these failures occurs on the retained XOR rows. The diagonal cancellation control deliberately violates the decoder and is a test of the algebra only.

## Cross-check supplied with the brief

The separately supplied `check_v16_hidden.py` was inspected and run unmodified against the V16 files. Its SHA-256 is `2597e05017d661114db28969037de84298862c94d5badf429e0c8520bd899004`. It reported 21,299 clean and 16,058 visible sectors, bit ceilings $(3604,4928,58)$, $1846381/1250000$ loss and 12,288 small-product cells. It also matched the released V16 tables. Its floating-point asymptotic estimate was not used for the certificate. The V17 runner is self-contained in this checkout and does not import the supplied script.

## Questions for an independent reviewer

1. Can a dense lift produce a surviving odd wrong coefficient after the complete filter, including when a projection collides on noncritical columns?
2. Does the local translation construction realize the first eligible pair for every requested output using only the two specified label supports?
3. Does the obstruction remain valid for the stated model of separate subset expansion and label permutations? What changes if a selector can be reused for both steps?
4. In the parity construction, can a wrong sequence pass with at most as many lift-only changes as numerical changes? Is one fixed matrix enough for the retained fraction before both covers?
5. In the two-block estimate, is the subexponential cost of summing over the two subset sizes and extracting coefficients justified under the same ordinary evaluation?
6. Does the marker reconstruction at the common vertex give each original term exactly once? Can a tighter upper estimate for that auxiliary tensor avoid the proved limitation of the three-wire calculation?
7. Does the conditional entropy argument still apply when some high-letter contexts have zero probability in the retained joint type? Can the variance conditions be proved for an optimizer?
8. Can the gap between 1.509689625389694 and the sufficient cutoff near 1.505036494 be closed for arbitrary numerical residuals, or can a cheaper admissible tensor be exhibited with a certified upper bound?
