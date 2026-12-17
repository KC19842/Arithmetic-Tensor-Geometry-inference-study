# Seven-bit parity optimum within the product expansion

For the largest factor arrays in the GPU test, we can compare with **all** integer allocations of the binary product terms, including ones that break permutation symmetry. The following is an exploratory argument for n=7 and q=1. It uses the [triangular submatrix bound](MATH.md) and the verified fixed-bank calculation. It says nothing about decompositions outside that expansion.

Reduce coefficients modulo two. Each term belongs to exactly one bank. Index the term in its assigned bank by the set S of positions carrying that bank's favored factor. The same term in the other ordering has the complementary favored set. A bank receiving S earns at least 2^(7−|S|) channels **per active set U containing S**, because the block rank is at least 2^(|U|−|S|) and its multiplicity is 2^(7−|U|). Count any given U only once per bank, using the strongest available bound.

The strict majority assignment uses 576 channels in each bank modulo two, as verified independently by [gf2check.py](gf2check.py). We show that changing this allocation modulo two increases the total beyond 1,152.

## Assigning a set with at most two positions

One set of size zero or one already costs at least 4⁶ channels in a single bank across all its supersets. Two different pairs in one bank have at least 48 distinct supersets, including themselves. This gives at least 48 × 32 = 1,536. A pair in each bank costs at least 2 × 4⁵.

Suppose the first bank alone has exactly one pair and neither has a smaller set. Its supersets cost 1,024. The first bank gets every set of size at least five, since the other bank receives no set of size at most two. Among those large sets, 13 avoid containing the pair. Each contains an assigned five-set, contributing at least four channels. In the other bank, 20 of the 21 five-sets are assigned, contributing at least 80 channels. Thus the total is at least 1,156. This reasoning is symmetric in the banks.

## The only remaining freedom is at sizes three and four

Each bank gets every favored set of size at least five. Let f and g count the three-sets received by the first and second banks. The first bank is missing exactly g four-sets, and the second is missing f. Both counts belong to 0 through 35.

Start by crediting each bank eight channels on each active set of size at least four, or 1,024 channels combined. Correct the first bank's count as follows.

- Its f selected triples themselves give 16f channels.
- Every strict superset of a selected triple earns at least 16 in place of eight, adding at least 8u(f). Use u(0)=0, u(1)=15 and u(x)=22 for x≥2, since two distinct triples have at least 22 distinct strict supersets.
- Deduct 8g for the missing four-sets. This is conservative when an assigned triple also covers a missing set.
- Among sets of size at least five with no assigned four-set, deduct four per set, since every such set contains an assigned five-set. Let h(g) bound their count. It is zero for g<5. Otherwise h(g)=floor(29g/35) suffices. At each size s, double counting the incidences of missing four-subsets gives at most C(7,s)g/C(7,4) such sets. Sum over s=5,6,7.

Apply the same corrections in the other bank with f and g exchanged. The result is

    total ≥ 1,024 + D(f) + D(g),    D(x) = 8x + 8u(x) − 4h(x).

D(0)=0, D(1)=128 and D(x)>128 for 2≤x≤35. Only f+g=1 could tie the majority total among changed assignments. The bank with zero selected triples and a single missing four-set has an active six-set U avoiding that missing four-set. On singleton row and column masks in this block, parity gives ones off the diagonal and zeros on it. This six-dimensional matrix is invertible over the two-element field. A vector in its kernel would be constant with each coordinate equal to its sum, forcing the constant to vanish. The base credit counted rank four twice on this block. Rank six twice raises it by four, breaking the tie.

Thus at total 1,152, the allocation modulo two must be majority. This is uniqueness of the allocation, with many equivalent ways to factor the resulting matrices. [seven.py](seven.py) checks the finite counts, the six-dimensional rank and [all 1,295 remaining nonzero count pairs](results/seven.csv). This is a proof by counting with executable checks, without enumeration of all 2¹²⁸ allocations.
