"""Bounded numbers of jointly coded channels, for the explicit V7 chains."""
from itertools import product
from math import ceil
import numpy as np
from bounds import D, save
from codec import Chain, pack, unpack


def partitions(n):
    """All unlabeled set partitions as strings of group numbers, in order of discovery."""
    if n == 0:
        yield ()
    else:
        for part in partitions(n-1):
            for j in range(max(part, default=-1)+2):
                yield part+(j,)


def cost(part):
    # Each channel recovers exactly the two digits at its incident sites.
    blocks = {}
    for i, p in enumerate(part):
        blocks.setdefault(p, set()).update((i, i+1))
    return 4*sum(len(v) for v in blocks.values())


def groups(chain, cap):
    if type(cap) is not int or not 1 <= cap <= 6:
        raise ValueError("Need between one and six channels per group")
    for block in range(chain.h):
        for i in range(0, 6, cap):
            yield list(range(block*6+i, block*6+min(6, i+cap)))
    for j in range(chain.pairs, chain.r):
        yield [j]


def encode(chain, channels, cap):
    """Each group is encoded from only its own values. The caller supplies valid channels."""
    fields = []
    for g in groups(chain, cap):
        if g[0] >= chain.pairs:
            fields.append(channels[:, g[0]])
        else:
            vals = channels[:, g]
            if np.any(vals & 16) or np.any((vals[:, 1:] >> 5) != (vals[:, :-1] & 15)):
                raise ValueError("Inconsistent group")
            fields.extend(vals[:, j] >> 5 for j in range(len(g)))
            fields.append(vals[:, -1] & 15)
    return pack(np.stack(fields, axis=1), [4]*len(fields))


def decode(chain, words, cap):
    """Rebuild exact integer channel values by group, without using a neighboring group."""
    sizes = list(groups(chain, cap))
    n = sum(len(g)+int(g[0] < chain.pairs) for g in sizes)
    a = unpack(words, [4]*n)
    result = []
    i = 0
    for g in sizes:
        if g[0] >= chain.pairs:
            result.append(a[:, i])
            i += 1
        else:
            result.extend(32*a[:, i+j]+a[:, i+j+1] for j in range(len(g)))
            i += len(g)+1
    return np.stack(result, axis=1)


def run(out):
    parts = list(partitions(6))
    assert len(parts) == len(set(parts)) == 203
    x = np.random.default_rng(8157).integers(0, 16, size=(8192, D), dtype=np.uint32)
    x = np.vstack((x, np.tile(np.asarray(list(product(range(16), repeat=2)), np.uint32), (1, 8))))
    choices, checks = [], []
    for t in parts:
        direct = cost(t)
        expected = 4*(7+sum(a != b for a, b in zip(t, t[1:])))
        assert direct == expected
        choices.append(dict(partition="".join(map(str, t)), max_group=max(t.count(a) for a in t),
                            exact_bits=direct))
    for h in (0, 1, 2):
        c = Chain(h)
        y = c.project(x)
        for cap in range(1, 7):
            bits = 4*(D-7*h)+h*min(v["exact_bits"] for v in choices if v["max_group"] <= cap)
            assert bits == 64+4*h*(ceil(6/cap)-1)
            z = encode(c, y, cap)
            assert np.array_equal(decode(c, z, cap), y)
            assert z.shape[1] == (bits+31)//32
            if cap == 6:
                assert np.array_equal(z, c.encode(x, "joint"))
            checks.append(dict(channels=c.r, max_group=cap, bits=bits, words=(bits+31)//32,
                               vectors=len(x), mismatches=0))
    save(out / "partitions.csv", choices)
    save(out / "groups.csv", checks)
    return dict(partitions=len(parts), grouped_tests=len(checks), grouped_vectors=len(x)*len(checks))
