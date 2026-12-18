# V8 · Does reducing rank reduce the payload?

**No saving for this interface.** With separately recoverable fixed-width channels, the 14-channel construction needs four 32-bit words per vector. Keeping the original 16 digits needs two. Combining the channels into one code can recover the two-word limit. Standard packing already achieves it.

[Proof and assumptions](PROOF.md) · [CPU codec](codec.py) · [Bound calculations](bounds.py) · [Raw checks](results) · [Suggested review checks](REVIEW.md) · [V7 mathematical baseline](../PHASE_III.md)

![Payload and grouped channel coding for the exact identity](storage.svg)

## Conditions

The source is one vector of sixteen four-bit integers. Every such vector must be preserved. The sender computes linear coordinates, sends their exact values and the receiver completes a second linear map followed by the fixed V7 decoder. The integer product of the maps represents a grid with five fractional bits. Decoding rounds once, then reduces modulo $2^{26}$.

The [arithmetic rank theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L424-L440) and the separate [V7 construction](../separability/RANK.md) establish that 14 linear channels are necessary and sufficient under those conditions. A classical determinant argument also proves the lower bound. V8 studies how many bits the coordinates require in transit. The bit estimates follow from integer linear algebra and counting. They are not runtime or measured memory traffic estimates.

## Storage comparison

For each width let the **energy** be the sum of squared numerical residuals in units of the fractional grid step. The least feasible energies are 0, 6 and 12 for 16, 15 and 14 channels respectively. At these energies the following bit counts are exact minima.

| Channels | Fields covering integer ranges | Separate codes for attainable values | Whole words for either | Joint code |
|---:|---:|---:|---:|---:|
| 16 | 64 bits | 64 bits | 2 | 64 bits |
| 15 | 90 bits | 84 bits | 3 | 64 bits |
| 14 | 116 bits | 104 bits | 4 | 64 bits |

Whole words here mean rounding the total fixed payload of one vector up to a multiple of 32. Individual fields may cross word boundaries. Packing many vectors together can reduce padding. The bit counts exclude encoder parameters, computation and buffer management.

### A lower bound that survives a larger error budget

Even with no extra energy limit, the minimum falls in 82–84 bits for 15 independently coded channels and 98–104 for 14. Thus the whole-word minima in the table are exact throughout this decoder model. The corresponding ranges for storing integer intervals are 86–90 and 108–116. The unresolved endpoints concern bits within a word.

The calculation uses small channel alphabets to bound the sizes of rows in a determinant. The decoder forces a power of two to divide that same determinant. Too few bits make the two conditions incompatible. [The proof](PROOF.md) explains why this applies to arbitrary admissible factorizations under the specified coding rule. The upper bounds come from actual codecs.

### Why grouping helps

With a seven-digit chain, each of its six coordinates is 32 times one digit plus the next. Each coordinate contains two four-bit values. Neighboring coordinates repeat one digit. If each channel must stand alone, those copies cost bits. When the receiver can use a group of channels, the shared digits need to be sent just once within that group.

| Largest group | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| 15-channel construction | 84 | 72 | 68 | 68 | 68 | 64 |
| 14-channel construction | 104 | 80 | 72 | 72 | 72 | 64 |

These grouped figures apply to the V7 chains. [All partitions of one chain](results/partitions.csv) and [the exact group codec](grouped.py) check the result. For unrestricted joint coding, injectivity alone requires 64 bits across the whole input domain. Ordinary packing and the joint chain codec both reach this limit.

## What was verified

| Check | Coverage | Evidence |
|---|---:|---|
| Determinant inequality, sorted width enumeration and independent dynamic program | 59,262 width multisets | [Search summary](results/width_search.csv) · [Bit intervals](results/storage.csv) |
| Reachable values by independent integer set addition | 12,323 sorted primitive patterns | [Reduced enumeration](results/small_alphabets.csv) · [Independent test](independent.py) |
| Equal-rank changes of encoder basis and coupled isolated digits | 132 bases | [Minor checks](results/basis_checks.csv) |
| CPU round trips, including the original static tables | 146,721 vectors per configuration, 9 configurations | [Payload hashes](results/payload_checks.csv) · [Field layouts](results/transport.csv) |
| Grouped coding | 203 partitions and 152,064 vector tests | [Group tests](results/groups.csv) |
| Cross-word pack and unpack versus Python integer serialization | 1,326 exact comparisons | [Check totals](results/checks.json) |

The original data, V6 and V7 scripts and all prior measurements are unchanged. No GPU benchmarks were added. The word counts describe an interface we have defined for the feasibility test. They give no empirical prediction of the effects of caches, memory coalescing, compiled kernels or throughput. The model cannot justify a new GPU implementation for this task.

## Reproduce offline

With Python and NumPy, run from the repository root

```sh
python -B transport/run.py
python -B transport/run.py --out rerun/storage-fresh
```

The default replays and compares every artifact under `transport/results` and the figure. The optional second command writes to a new folder. No external packages beyond NumPy are needed.

```python
import numpy as np
from transport.codec import Chain

x = np.arange(16, dtype=np.uint32)[None, :]
model = Chain(2)  # two rank drops, 14 linear channels
for scheme in ("interval", "image", "joint"):
    packet = model.encode(x, scheme)
    assert np.array_equal(model.decode(packet, scheme), x)
    print(scheme, packet.shape[1])  # 4, 4, 2 words
```

In the code, `image` is the mathematical image of one linear coordinate on the digit box. It denotes a code for its attainable values.
