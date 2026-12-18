"""Exact bit layout checks, independent integer reference and replay on V7 inputs."""
from hashlib import sha256
from itertools import product
from pathlib import Path
from math import gcd
import sys
import numpy as np

from bounds import save, D, S, M, Q
from codec import Chain, SCHEMES, pack, unpack

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(1, str(ROOT / "separability"))
from rank import cycle, rank_real
from readout import corpus, two_words


def scalar_word(row, widths):
    shift = 0
    number = 0
    for t, bits in zip(row, widths, strict=True):
        number += int(t) * 2**shift
        shift += bits
    return number.to_bytes(4*((shift+31)//32), "little")


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError("Invalid input was accepted")


def layouts():
    for h in (0, 1, 2):
        c = Chain(h)
        target = np.asarray(cycle(D, 5, 26, h), dtype=np.int64)
        assert np.array_equal(c.U @ c.V, target)
        assert rank_real(target.tolist()) == rank_real(c.V.tolist()) == D-h
        assert all(gcd(*row.tolist()) == 1 for row in c.V)
        r = (target-S*np.eye(D, dtype=np.int64)+M//2) % M - M//2
        assert int((r*r).sum()) == 6*h
        assert max(abs(c.U).max(), abs(c.V).max()) < 1 << 31
        yield c


def corruption():
    c = Chain(2)
    x = np.zeros((1, 16), dtype=np.uint32)
    a = c.project(x)
    for val in (1, 16, 496):
        v = a.copy()
        v[0, 0] = val
        reject(c.encode_channels, v, "image")
    z = c.encode(x, "image")
    z[0, -1] |= 1 << 31
    reject(c.decode, z, "image")
    reject(c.decode, z[:, :-1], "image")
    reject(c.encode, x[:, :15])
    reject(c.encode, x+16)
    reject(c.encode, x, "invalid")
    reject(Chain, 3)
    reject(pack, x+16, [4]*16)
    reject(unpack, x, [4]*16)


def stress_fields():
    rng = np.random.default_rng(23141)
    checks = 0
    for n in (1, 7, 14, 15, 16, 24):
        for _ in range(17):
            widths = rng.integers(1, 32, size=n).tolist()
            x = np.stack([rng.integers(1 << w, size=13, dtype=np.uint32) for w in widths], axis=1)
            x[0] = 0
            x[1] = [(1 << w)-1 for w in widths]
            z = pack(x, widths)
            assert np.array_equal(unpack(z, widths), x)
            for row, words in zip(x, z):
                assert scalar_word(row, widths) == words.astype("<u4").tobytes()
                checks += 1
    return checks


def verify_transports(out, bounds):
    raw, sizes = [], []
    data = list(corpus())
    # All ordered pairs at every position, including at word boundaries.
    pairs = np.asarray(list(product(range(16), repeat=2)), dtype=np.uint32)
    data.append(("all_adjacent_pairs", np.tile(pairs, (1, 8))))
    for c in layouts():
        for scheme in SCHEMES:
            widths = c.widths(scheme)
            bits = sum(widths)
            nwords = (bits+31)//32
            if scheme != "joint":
                p = next(r for r in bounds if r["scheme"] == scheme and r["channels"] == c.r)
                assert bits == p["upper"] and nwords == p["min_words"]
            else:
                assert bits == 64 and nwords == 2
            sizes.append(dict(linear_channels=c.r, scheme=scheme, bits=bits, words=nwords,
                              padding=32*nwords-bits, fields=" ".join(map(str, widths))))
            for label, x in data:
                v = c.project(x)
                z = c.encode_channels(v, scheme)
                assert z.shape == (len(x), nwords)
                assert np.array_equal(c.decode_channels(z, scheme), v)
                assert np.array_equal(c.decode(z, scheme), x)
                if scheme == "joint":
                    assert np.array_equal(two_words(x), x)
                    assert z.tobytes() == pack(x, [4]*D).tobytes()
                if label == "all_adjacent_pairs":
                    assert all(len(np.unique(v[:, i])) == 256 for i in range(c.pairs))
                    for src, words in zip(x, z):
                        if scheme == "joint":
                            fields = src
                        else:
                            base = 16 if scheme == "image" else 32
                            fields = [base*int(src[7*t+i])+int(src[7*t+i+1])
                                      for t in range(c.h) for i in range(6)]
                            fields += src[7*c.h:].tolist()
                        assert scalar_word(fields, widths) == words.astype("<u4").tobytes()
                raw.append(dict(channels=c.r, scheme=scheme, panel=label, vectors=len(x),
                                words=nwords, errors=0,
                                payload_sha256=sha256(z.astype("<u4").tobytes()).hexdigest()))
    save(out / "transport.csv", sizes)
    save(out / "payload_checks.csv", raw)
    corruption()
    return dict(vectors_per_configuration=sum(len(x) for _, x in data), configurations=len(sizes),
                field_reference_tests=stress_fields(), end_to_end_errors=0)
