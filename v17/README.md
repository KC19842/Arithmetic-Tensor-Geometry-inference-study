# V17 · What the hidden XOR example proves

**[Research preprint](ATG-V17.pdf) · External review pending.** The proposed 1.4771048 finite loss bound holds for the specified numerical residual and every integral lift, assuming the cited ATG results. A new parity construction gives **1.3088452 at the same 5,000 copies** and **1.300135 in the limit**. The optimizing numerical residual in group 354 need not have this form. The universal $3/2$ question and the last first-choice decision remain open.

**Beyond the example.** Two additive polynomials and the ATG joint convexity lemma give an unrestricted coefficient of **1.509689625389694** on the eight-reader grid. The last first-choice decision needs about 1.505036494. [A calculation over the whole parameter range](BARRIER.md) shows why retuning the three-wire estimate cannot close the gap. [Conditions on the error distribution](CONTEXTS.md) can close it, but they are unknown for the optimizer.

[Original finite proof](SECTORS.md) · [Stronger parity proof](PARITY.md) · [Changing contexts](COVERS.md) · [Method limitation](LIMITS.md) · [Unrestricted proof](MARKERS.md) · [V16 correction](PROOF.md#geometric-correction-for-91-rows) · [Audit and review questions](AUDIT.md) · [Results](results/summary.json)

## Which assumptions buy which result?

Each upper coefficient $c$ below means $\mathcal P(Z)\ge w-c\Delta$. Lower coefficients are stronger. Rows with different hypotheses are separate statements.

| Scope | Required information | Loss coefficient at most |
|---|---|---:|
| [V16 correlation estimate](../v16/STRESS.md#no-single-reader-predicts-the-class) | The originally specified sparse lift and residual | 0.474 |
| [Brief, finite proof](SECTORS.md#finite-proof-from-the-brief) | Hidden XOR residual, every integral lift, 5,000 copies | 1.4771048 |
| [Odd integer filter](SECTORS.md#shorter-integer-proof) | Same example and power, one selected site changes per active error | 1.4655048 |
| [Integer filter at smaller power](results/brief.csv) | Same example, 400 copies | 1.4965875 |
| [Limit of the type calculation](SECTORS.md#limit-and-scope) | Same example, active proportion 533/2500 | 1.461280 |
| [Two low bits and two covers](REFINEMENT.md) | Same example, keep some double rows and cover the seed, 5,000 copies | 1.4255818 |
| [Remote parity](PARITY.md#2-elementary-test) | Same example, parity at every position, 5,000 copies | 1.3243002 |
| [Fewer parity tests](PARITY.md#3-fewer-tests-while-retaining-arbitrary-lifts) | Same example, isolate the active positions, 5,000 copies | 1.3088452 |
| [Limit of the parity argument](PARITY.md#4-limiting-calculation) | Same example, fixed rational frequencies, growing powers | 1.300135 |
| [Uniform contexts](COVERS.md) | At least 21,299 clean and 16,058 visible values in every 16-bit slice, fixed 48-bit projection | 1.4795618 |
| [Compact encoding](COVERS.md#a-compact-polynomial-for-all-bits) | Same lower counts, critical changes visible on the two full reader words | 1.4719632 |
| [Two successive covers](COVERS.md#global-counts-can-mislead) | Constructed seven live slices, no single symbol suffices | 1.4823968 |
| [Eight readers, direct grid](PROOF.md) | Arbitrary admissible numerical error and lift in this geometry | 1.579754657538804 |
| [Eight readers and extra point](PROOF.md#geometric-correction-for-91-rows) | Same error model with an additional reader at $(12,0)/16$ | 1.579991935812442 |
| [Two additive polynomials](MARKERS.md) | Any allowed errors and lifts in the same triangle, with or without the extra point | 1.509689625389694 |
| [Narrower original labels](MARKERS.md) | Same grid, each label omits at least one extreme | 1.487975388911803 |
| [Conditional error frequencies](CONTEXTS.md) | Group 354 with variance of $g$ at most 0.064 or variance of $m$ at most 0.016 | 1.504998725662959 |
| [Stronger variance condition](CONTEXTS.md) | Group 354 with variance of $m$ at most 0.0039 | 1.499993432737800 |

**Why the improvement is possible.** The [original rule](REFINEMENT.md) that drops all double rows has an optimal charge near 1.461279855867. The stronger proof keeps double rows when both offsets are odd, uses a second shift on the private seed, and makes the remote readers test a shorter list of parities. The extra factors of two in the integral lift justify the last step.

**A limitation on the actual support.** A [different constructed residual](LIMITS.md) forces a charge above 1.512774 on all 255 nonempty reader subsets for the stated subset filter and separate covers. An alternative local correction proves a coefficient below 1.217617 on the same residual for every lift. The failure concerns the method. No counterexample to the price conjecture is known from these tests.

## Unrestricted decision replay

Only bounds uniform over the relevant numerical errors and lifts enter this replay. V17 tightens **5,941 of 8,440** intervals relative to V16. Fifty additional candidates meet the three-halves threshold. Of the 91 archived candidates with an extra off-line reader, 88 used an insufficient remote width in V16's relay argument. The new bounds justify all 88 earlier numerical floors independently.

The replay compares all 50,040 archived and 648,000 fresh pairwise signs. Every known sign survives. **128 uncertainty marks are resolved.** Eight come from two archived inputs. On fresh prefix 141 six pairs each occur at two budgets and ten case settings. Counting each input and pair once gives 11 distinct comparisons, or 14 when policies are counted separately. [Exact interval recomputation](check_changes.py) checks every new sign. The archived price lists with all three positions fixed increase from 547 to 549 and the mixed lists from 506 to 507. On prefix 141 all ten ordered price lists and six additional outcomes with stored probes become fixed.

| Fresh policy | First choice | Ordered three | Outcome using stored probes |
|---|---:|---:|---:|
| Price | 287 / 288 | 279 / 288 | 281 / 288 |
| Hardware plus price | 287 / 288 | 284 / 288 | 285 / 288 |
| Fitted selector plus price | 288 / 288 | 287 / 288 | 288 / 288 |

All 556 archived winners remain fixed in both rankings. Each fresh prefix is counted once across its sizes and tails. Group 354 is one prefix with ten repeated cases. The padded price margin moves from −0.11694097 to **−0.00711471**. The coefficient would have to fall below about 1.505036494 before integer rounding. A $3/2$ bound would give +0.00770088. The conditional example is insufficient to justify that substitution.

[Changed intervals](results/changed_intervals.csv) · [New signs, grouped](results/resolved_pairs.csv) · [Extra-site audit](results/extra_point.csv) · [Archived results](results/archive_summary.csv) · [Fresh results](results/fresh_summary.csv) · [Open lists](results/unresolved.csv) · [Margins](results/margins.csv)

This is a mathematical study. No new device measurements, implementation speedup, external review or deployment are claimed. The ten-schedule GPU experiment remains closed.

## Reproduce

For just the finite XOR calculation, [verify_lemma.py](verify_lemma.py) is a standalone file. Run `python -B -I -S v17/verify_lemma.py` without any project imports. It checks the arithmetic. The mathematical argument is in [the proof](SECTORS.md).

Use Python 3.10 or newer in a complete checkout with the original line endings. From the repository root run

```console
python -B -S v17/run.py
```

The standard-library runner checks the pinned V16 files and V15 inputs, regenerates 31 result files in a temporary directory and compares their bytes. To retain a second copy, use `python -B -S v17/run.py --out new-results` with a nonexistent directory. For a separate replay of all 36 V16 outputs run `python -B -S v16/run.py`. No network, NumPy, CUDA or downloaded checker is needed for these commands.
