# V18 · Below three halves on the eight-reader grid

**[Nine-page research preprint](ATG-V18.pdf) · External mathematical review pending.**

V18 answers the last first-choice question in the frozen study and proves a stronger price bound on the specified grid, conditional on the cited ATG theorems. For every allowed numerical error and every integral modular lift,

$$
\mathcal P(Z)\ge w-1.499815694790056\,\Delta .
$$

Here $w$ is the unperturbed shared-label price, $\Delta$ is half the perimeter of the site hull, and $\mathcal P$ is the supremum of ordinary evaluations over the plane. Lower loss coefficients give stronger guarantees. The grid has a common reader at the origin and eight sites at $(1,j/16)$ for odd $j$ from $-7$ to $7$. The [precise assumptions](CROSSING.md) allow an additional private site. The general three-halves conjecture remains open.

[Basic proof](PROOF.md) · [Grid theorem](CROSSING.md) · [Finite proofs](FINITE.md) · [Hidden controls](CONTROLS.md) · [Method limitation](LIMITS.md) · [Decision replay](REPLAY.md) · [Review questions](AUDIT.md) · [Results](results/summary.json)

## What made the difference?

One multiplicative feature distinguishes complete remote words. A second, additive feature is needed only on some of the positions using the first. Reserving a marker for just this subset brings the eight-reader coefficient from 1.509690 to 1.500951 rounded up. This already passes the group 354 cutoff. Retuning the old estimator alone fails in the [matched comparison](results/ablation.csv).

A [separate limitation proof](LIMITS.md) places the two ungraded estimates just above 1.5 on a realizable set of counts. To go further, the proof uses information that those estimates discard. When an error changes a shared control, it changes the word at both endpoints. Different polynomial weights at the two ends make this useful. When the control stays fixed, an agreement test among remote readers and integer row combinations can recover further targets. Four inequalities eliminate the unknown proportions of these cases.

| Result | Scope | Loss coefficient at most |
|---|---|---:|
| [V17](../v17/MARKERS.md) | Eight-reader triangle, arbitrary admissible residual | 1.509689625389694 |
| [Subset](PROOF.md) | Same triangle, arbitrary admissible residual | 1.500950823505726 |
| [Finite subset](FINITE.md) | Group 354 g256, 16,384 formal copies | 1.504979143818226 |
| [Directional and parity](CROSSING.md) | Stated eight-reader grid, arbitrary admissible residual | 1.499815694790056 |
| [Ordinary remote sign](CONTROLS.md) | Specific hidden 32-action example, any lift | 0.768430286561454 |

The last row depends on a prescribed error pattern. The actual optimizing residual is unknown. The [six basic profiles](results/profiles.csv) include two and four readers, whose full-width estimates remain above three halves.

## One new comparison

V18 tightens **5,935 of 8,440** candidate intervals. The subset proof alone establishes **g64 before g256** in group 354. The directional result tightens 856 floors further. The final padded price margin is +0.007982683065. The 40 newly certified records refer to the same input and pair under two policies and two probe budgets across ten cases.

The [fixed replay](REPLAY.md) now certifies all 288 first choices per policy. Some ordered lists and three-probe outcomes remain undecided. No previously certified winner changes. The archived evaluation medians favor g256 in nine of the ten cases, so this result gives no evidence of faster inference. V18 contains no new GPU measurements.

## Reproduce offline

Use Python 3.10 or later from the repository root. Only the standard library is needed.

```console
python -B -I -S v18/verify_numbers.py
python -B -I -S v18/verify_crossing.py
python -B -I -S v18/run.py
```

The first command checks the six basic certificates with rational bounds on logarithms. The second recomputes the grid inequalities and padded decision using the independent arithmetic routines. The full command checks the V16 and V17 inventories, reopens the pinned V15 evidence, runs the proof tests, reconstructs all decisions and compares **29 outputs byte for byte** in a temporary directory. To generate a separate copy, run `python -B -I -S v18/run.py --out my-new-results` with a directory that does not yet exist.

The [review guide](AUDIT.md) maps all imported results to the original source and flags analytic steps for human or formal review. The proof assumes the [pinned ATG manuscript](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex). The parent is the [permanent V17 snapshot](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/7d4ab67ffb7c80df6424d73c3c699575d1be2ab4/v17). Earlier research files remain unchanged.
