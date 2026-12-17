"""Small, exact CPU checks for the learned-table reduction. No dataset required."""
from decimal import Decimal, localcontext
from math import prod

import numpy as np

from planner import binary_rank, field_ranks, screen
from task import score


def minor(p):
    """Independently select rows and pivot columns, then invert that minor mod 2."""
    a = p.copy() % 2
    labels = np.arange(len(p))
    cols = []
    for k in range(len(p)):
        j = len(cols)
        candidates = np.flatnonzero(a[j:, k])
        if candidates.size:
            i = j + candidates[0]
            a[[i, j]] = a[[j, i]]
            labels[[i, j]] = labels[[j, i]]
            a[j+1:] ^= a[j+1:, k:k+1] * a[j]
            cols.append(k)
    r = len(cols)
    rows = labels[:r]
    m = p[np.ix_(rows, cols)]
    identity = np.eye(r, dtype=np.int64)
    a = np.hstack([m % 2, identity])
    for j in range(r):
        i = j + np.flatnonzero(a[j:, j])[0]
        a[[i, j]] = a[[j, i]]
        mask = a[:, j].astype(bool)
        mask[j] = False
        a[mask] ^= a[j]
    u = a[:, r:]
    np.testing.assert_array_equal((u @ m) % 2, identity)
    return rows, np.asarray(cols), u


def transfer(f):
    # The low field varies fastest in the packed integer.
    a, b, c = f.astype(np.int64)
    p = np.kron(c, np.kron(b, a))
    rows, cols, u = minor(p)
    r = len(rows)
    assert r == binary_rank(p) == prod(field_ranks(f))
    d = len(p)
    queries = np.indices((d,)*4).reshape(4, -1).T
    t = score(queries, f, 1).reshape((d,)*4)
    cross = np.einsum("il,jk->ijkl", p, p)
    direct = np.einsum("ik,jl->ijkl", p, p)
    np.testing.assert_array_equal(t, 2*direct - cross)
    np.testing.assert_array_equal(t % 2, (-cross) % 2)
    assert np.any((t + cross) % 4)  # Dropping direct fails already at q=2.

    def transform(x):
        return np.einsum("ai,bj,ijkl->abkl", u, u, x[np.ix_(rows, rows, cols, cols)])

    identity = np.eye(r, dtype=np.int64)
    expected = np.einsum("ik,jl->ijkl", identity, identity)
    rng = np.random.default_rng(21)
    i = u.sum(0).argmax()
    for q, bits in ((2, 1), (4, 2), (26, 1)):
        g = (1 << q) * rng.integers(-2, 3, size=t.shape, dtype=np.int64)
        scale = 1 << bits
        # L=err/scale, X=x/scale. No floating-point operations are needed.
        err = np.zeros_like(t)
        err[rows[i], rows[i], cols[0], cols[0]] = 1
        err[rows[0], rows[-1], cols[-1], cols[-1]] = -1
        x = scale*(t-g) - err
        assert (err**2).sum() <= scale**2  # absolute squared budget 1
        assert np.any((x + scale*cross) % (2*scale))
        z = x + err + scale*cross
        assert not (z % (2*scale)).any()
        np.testing.assert_array_equal(transform(z // (2*scale)) % 2, expected)
        # Two simple terms stay simple even when their entry support spreads.
        e0 = np.outer(u[:, i], u[:, i])
        e1 = np.outer(u[:, 0], u[:, -1])
        moved = np.zeros_like(expected)
        moved[:, :, 0, 0] += e0
        moved[:, :, -1, -1] -= e1
        np.testing.assert_array_equal(transform(err), moved)
        assert np.count_nonzero(moved) > np.count_nonzero(err)


def enclosures():
    # High-precision diagnostic independent of the integer enclosure code.
    with localcontext() as ctx:
        ctx.prec = 65
        two = Decimal(2)
        for r in (1_999_996, 16_711_680, 133_171_200, 1 << 27):
            n = Decimal(r).ln() / two.ln()
            for k in (r, 2*r+1, 4*r, r*r):
                w = Decimal((k+2)//2)
                z = min(w.ln() / (2*two.ln()), n/two.sqrt())
                result = screen(r, k, 26, budget2=5, b=2)
                unit = Decimal(result["scale"])
                assert Decimal(result["lower"])/unit <= two**(n*two.sqrt())
                assert Decimal(result["upper_banks"])/unit >= 2*two**(z+(n*n-z*z).sqrt())
                assert result["support"] == 80
                assert result["square_reject"] == (result["margin_numerator"] > 0)


def run():
    f = np.array([[[1,1],[2,3]], [[3,2],[7,5]], [[5,1],[2,1]]], dtype=np.uint8)
    transfer(f)
    f[1] = [[2,4],[7,5]]
    assert field_ranks(f) == (2,1,2)
    transfer(f)
    f.fill(1)
    assert np.all(score(np.indices((8,)*4).reshape(4,-1).T, f, 1) == 1)
    assert prod(field_ranks(f)) == 1
    assert screen(1, 1, 26)["decision"] == "open"
    assert screen(0, 1, 26)["decision"] == "open"
    assert screen(1<<27, 1, 1)["decision"] == "crossed"
    assert screen(1<<27, 1, 1, rho=1)["decision"] == "open"
    for args in ((-1,1,2), (1,-1,2), (1,1,0), (1,1,27), (1,1,2,-1),
                 (1,1,2,0,-1), (1,1,2,0,0,0), (True,1,2), (1,1.5,2)):
        try:
            screen(*args)
        except (ValueError, TypeError):
            continue
        raise AssertionError(f"Accepted invalid screen arguments {args}")
    enclosures()


if __name__ == "__main__":
    run()
    print("Signed transfer and enclosure tests passed.")
