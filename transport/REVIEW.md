# Reproduction and mathematical review

The proofs in these research notes have internal exact checks. External peer review is still open. A reviewer can start from [V6](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/90ec8c1bf306a4b9fc61a7eea06eef008b601479), the [V7 derivations](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/7dfc77014a27ecfcd13d668cf034c73e6cbe28d5/separability), or the [latest storage proof](PROOF.md).

## Questions with falsifiable checks

1. Can either frozen planner ever give a different score for exact formal labels? Trace the argument and return of [`exact_price`](../planning/prices.py) before rounding. A nonzero penalty under the actual V6 arguments would contradict the audit.
2. In the [balanced projection](../separability/PROOF.md), can any odd term other than the diagonal and the paired complementary words survive? In particular check unequal site groups and an exceptional word with three distinct letters. Rebuild the restricted integer powers directly.
3. For the [digit decoder](../separability/RANK.md), can a rank-13 matrix pass every input? Try to violate the residual row-sum bound with a vector supported exactly on the positive positions, then on the negative positions. Verify the integer product of the published factors before reducing.
4. In [Lemma 2](PROOF.md), check that a set of small rescaled rows can be stacked with rows of the residual matrix, even if the unused channels have irrational coefficients. Check the rational nullspace argument before imposing determinant divisibility.
5. At minimum energy, test the projection that removes the terminal columns of the directed paths. The [coupled examples](results/basis_checks.csv) include nontrivial contributions from otherwise isolated coordinates. A lower-cost counterexample must respect the decoding rule and independent field requirement.
6. Which conclusions survive a change of interface? Try a code that jointly reuses consecutive digits. The [grouped results](results/groups.csv) predict 64 bits when both six-link paths can each be coded as a unit. This is an intentional boundary of the independent-field result.

## Independent rerun

```sh
python -B transport/run.py
python -B separability/run.py
python -B dispatch/run.py
python -B phase2/verify.py --legacy
```

For discrepancies, record the commit, model, decoder, energy, allowed message format, exact matrices or coordinates, the first failed check and the Python and NumPy versions. Distinguish a disagreement with the proof from a different assumed cost model.
