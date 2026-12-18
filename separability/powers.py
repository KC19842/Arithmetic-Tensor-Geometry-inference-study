"""Direct tensor-power tests for the projection in PROOF.md, using only integer products."""
from itertools import product
from math import comb, log2
import numpy as np
from io_utils import save, summary


def words_of_type(d, counts):
    return [w for w in product(range(d), repeat=sum(counts))
            if tuple(w.count(i) for i in range(d)) == tuple(counts)]


def coordinates(k, d, counts):
    # Each tuple of retained words describes one output entry after local projection.
    w = np.array(words_of_type(d, counts), dtype=np.int64)
    sites = np.indices((len(w),)*k).reshape(k, -1)
    seq = w[sites]
    indices = sum(seq[i]*d**(k-i-1) for i in range(k))
    return indices, seq, len(w)


def test_type(k, d, b, q, counts, masks, perturbations, label):
    n = sum(counts)
    s, modulus = 1 << b, 1 << (b+q)
    base = sum(d**i for i in range(k))
    y = np.zeros(d**k, dtype=np.int64)
    y[::base] = s
    idx, seq, size = coordinates(k, d, counts)
    equal = np.all(seq == seq[0], axis=(0, 2))
    claims = checks = split_claims = 0
    for r in perturbations:
        z = y + np.asarray(r) + modulus*masks
        support = [i for i, v in enumerate(r) if v]
        c = np.array(np.unravel_index(support[0], (d,)*k)) if support else np.zeros(k, dtype=int)
        letters = sorted(set(c))
        # An on-diagonal perturbation is handled first by a local diagonal
        # rescaling. Balancing alone need not make that coefficient integral.
        if support and len(letters) == 1:
            z[:, np.arange(d**k)//(d**(k-1)) == c[0]] *= s
        assert int(abs(z).max())**n < 1 << 62
        split = np.zeros(len(z), dtype=bool)
        if len(letters) == 2 and b == q:
            a, f = letters
            flip = np.ravel_multi_index(tuple(a+f-c), (d,)*k)
            split = (masks[:, flip] % 2 == 1)
            left, right = seq[c == a], seq[c == f]
            same_a = np.all(left == left[0], axis=(0, 2))
            same_b = np.all(right == right[0], axis=(0, 2))
            common = np.all(np.where((left[0] == a) | (left[0] == f), -1, left[0]) ==
                            np.where((right[0] == a) | (right[0] == f), -1, right[0]), axis=1)
            two = same_a & same_b & common
            assert int(two.sum()) == size * comb(counts[a]+counts[f], counts[a])
        else:
            two = equal
        # Multiply entries of the original tensor directly. Do not expand the proof's
        # four monomials or preselect units with a divisibility test.
        batch = max(1, 1000000 // (len(idx)*n))
        for i in range(0, len(z), batch):
            value = z[i:i+batch, idx].prod(axis=-1)
            expected = np.where(split[i:i+batch, None], two, equal)
            assert not np.any(value % (s**n))
            assert np.array_equal((value // (s**n)) % 2, expected)
            checks += value.size
        claims += len(z)
        split_claims += int(split.sum())
    return dict(test=label, k=k, d=d, b=b, q=q, power=n, type_counts=" ".join(map(str, counts)),
                local_words=size, tensors=claims, split=split_claims, entries=checks, errors=0)


def projected(out):
    from small import residuals
    rows = []
    changes = list(residuals(8))
    all_masks = np.array(list(product(range(2), repeat=8)), dtype=np.int64)
    for counts, b, q in [((1, 1), 1, 1), ((2, 2), 1, 1), ((2, 2), 1, 2), ((2, 2), 2, 2)]:
        rows.append(test_type(3, 2, b, q, counts, all_masks, changes, "all_H_bits"))
    rng = np.random.default_rng(22763)
    for k, d, b, q, counts, trials in [
        (3, 2, 2, 2, (3, 3), 12),
        (4, 2, 1, 1, (2, 2), 12),
        (3, 3, 2, 2, (1, 1, 1), 16),
        (3, 3, 2, 2, (2, 1, 1), 8),
        (3, 3, 2, 3, (2, 1, 1), 8),
        (3, 4, 2, 2, (1, 1, 1, 1), 4)]:
        h = rng.integers(-5, 6, size=(trials, d**k), dtype=np.int64)
        rows.append(test_type(k, d, b, q, counts, h, list(residuals(d**k)), "signed_H"))
    save(out / "power_checks.csv", rows)
    return sum(r["tensors"] for r in rows), sum(r["entries"] for r in rows)


def finite(out):
    """Finite lower estimates from balanced words. Logarithms here are descriptive."""
    data = []
    for d, w, m in ((2, 4, 2), (2, 5, 1), (16, 102, 51), (16, 103, 1), (16, 86, 43), (16, 87, 1)):
        limit = w*log2(d-2+2**(m/w))
        for n in (2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
            # Equal counts for the two exceptional symbols. Others are free.
            # Compare integer products before displaying logarithms.
            best = (0, 0)
            for j in range(0 if d > 2 else n, n+1, 2):
                h = comb(n, j)*(d-2)**(n-j)
                r = comb(j, j//2)
                best = max(best, (h**w * r**m, j))
            value = log2(best[0])/n
            assert -1e-10 <= limit-value <= w*(1+2*log2(n+1))/n + 1e-10
            data.append(dict(d=d, W=w, m=m, power=n, exceptional_letters=best[1],
                             finite_lower=round(value, 12), limit=round(limit, 12),
                             gap=round(limit-value, 12)))
    save(out / "power_limits.csv", data)
    return len(data)


def run(out):
    n, tests = projected(out)
    result = dict(projected_tensors=n, integer_entries=tests, limit_checks=finite(out))
    summary(out / "powers.json", result)
    return result
