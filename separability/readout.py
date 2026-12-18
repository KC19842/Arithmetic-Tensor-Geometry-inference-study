"""Exact CPU reference for decoded digit vectors. No GPU code, timing or device calls."""
from itertools import product
import sys
import numpy as np
from io_utils import ROOT, save, summary
from rank import cycle, rank_real, rank_lift, matrix

D = 16
Q = 1 << 26


def branching():
    """An acyclic graph with 16 signed paths of length six, all with net sign +1."""
    edges = [(0, 1, 1), (0, 2, -1)]
    for i in (1, 3, 5):
        for a, b in product(range(2), repeat=2):
            edges.append((i+a, i+2+b, 1 if a == b else -1))
    edges += [(7, 9, 1), (8, 9, -1), (9, 10, 1)]
    x = matrix(D, 32, edges)
    x[10][0] = -32*Q
    return x


def factor(x, s, removed):
    """Compute integral row relations by forward substitution. Verify the exact product."""
    keep = [i for i in range(D) if i not in removed]
    assert sorted(keep+list(removed)) == list(range(D))
    v = [x[i] for i in keep]
    u = []
    for target in x:
        row = target.copy()
        weights = []
        for i in keep:
            a, r = divmod(row[i], s)
            assert not r
            row = [p-a*q for p, q in zip(row, x[i])]
            weights.append(a)
        assert not any(row)
        u.append(weights)
    assert all(sum(u[i][j]*v[j][k] for j in range(len(keep))) == x[i][k]
               for i, k in product(range(D), repeat=2))
    return u, v


def channels(x, b, removed):
    """Return integer factors for a rank-reduced encoded map. x is the scaled matrix."""
    s = 1 << b
    u, v = factor(x, s, removed)
    assert max(abs(z) for row in u+v for z in row) < 1 << 31
    return np.array(u, dtype=np.int64), np.array(v, dtype=np.int64)


def apply(u, v, b, digits):
    """Compute using 32-bit modular products. Round once after both linear maps."""
    a = np.asarray(digits)
    if a.ndim != 2 or a.shape[1] != D or a.dtype.kind not in "iu" or a.min() < 0 or a.max() > 15:
        raise ValueError("Expected a nonempty matrix with rows of sixteen four-bit integers")
    if not 1 <= b <= 6:
        raise ValueError("Round-and-mask requires at most 32 output bits before rescaling")
    low = a.astype(np.uint32) @ v.T.astype(np.uint32)
    y = low @ u.T.astype(np.uint32)
    assert low.dtype == y.dtype == np.uint32
    return ((y + np.uint32(1 << (b-1))) >> b) & (Q-1)


def two_words(x):
    """Strong conventional comparator with a nonlinear unpack step."""
    a = x.reshape(-1, 2, 8).astype(np.uint32)
    shift = np.arange(8, dtype=np.uint32)*4
    packed = np.bitwise_or.reduce(a << shift, axis=2)
    return ((packed[:, :, None] >> shift) & 15).reshape(-1, D)


def corpus():
    eye = np.eye(D, dtype=np.int64)
    yield "one_hot", eye
    yield "three_times", 3*eye
    yield "digits", np.arange(16, dtype=np.int64)[None, :]
    yield "vertices", 15*((np.arange(1 << D)[:, None] >> np.arange(D)) & 1)
    yield "random", np.random.default_rng(127861).integers(0, 16, size=(16384, D))
    with np.load(ROOT / "scores/results/model.npz", allow_pickle=False) as model:
        for h in (7, 8, 9):
            yield f"table_h{h}", model[f"f{h}"].reshape(-1, D).astype(np.int64)


def score_replay(out, systems):
    """Reconstruct static tables once, then score the V6 confirmation inputs on CPU."""
    sys.path.insert(0, str(ROOT / "phase2"))
    from cases import definitions, prepare, read, sha, score
    model = dict(np.load(ROOT / "scores/results/model.npz", allow_pickle=False))
    tables = {}
    for h in (7, 8, 9):
        original = model[f"f{h}"]
        values = original.reshape(-1, D).astype(np.int64)
        tables[h] = {"pack_two": two_words(values).reshape(original.shape)}
        for name, b, x, removed in systems:
            u, v = channels(x, b, removed)
            tables[h][name] = apply(u, v, b, values).reshape(original.shape)
    rows = []
    for panel in ("confirm_small", "confirm_large"):
        checks = {int(r["case"]): r for r in read(ROOT / "planning/results" / panel / "checks.csv")
                  if r["plan"] == "packed"}
        for k, job in enumerate(definitions(panel)):
            h, n, kind, seed = job
            x, f, _, y = prepare(model, *job)
            cap = checks[k]
            assert (sha(x), sha(f), sha(y)) == (cap["input_hash"], cap["table_hash"], cap["output_hash"])
            for name, t in tables[h].items():
                got = (score(x, t.astype(np.int64), h) % Q).astype(np.int32)
                errors = int(np.count_nonzero(got != y))
                if name != "quarter":
                    assert not errors and sha(got) == cap["output_hash"]
                rows.append(dict(panel=panel, case=k, h=h, n=n, kind=kind, seed=seed, plan=name,
                                 mismatches=errors, output_sha256=sha(got)))
    save(out / "score_replay.csv", rows)
    return {name: sum(r["mismatches"] for r in rows if r["plan"] == name) for name in tables[7]}, sum(
        r["n"] for r in rows if r["plan"] == "pack_two")


def run(out):
    systems = [
        ("quarter", 2, cycle(D, 2, 26), (13,)),
        ("two_chains", 5, cycle(D, 5, 26, 2), (6, 13)),
        ("branching", 5, branching(), (10,)),
    ]
    tables = list(corpus())
    tests, results, factors = [], [], []
    for case, a in tables:
        assert np.array_equal(two_words(a), a)
        tests.append(dict(plan="pack_two", case=case, vectors=len(a), incorrect_vectors=0,
                          incorrect_entries=0, max_error=0))
    for name, b, x, removed in systems:
        s = 1 << b
        u, v = channels(x, b, removed)
        n = np.asarray(x, dtype=np.int64)
        raw = n-s*np.eye(D, dtype=np.int64)
        r = (raw+s*Q//2) % (s*Q) - s*Q//2
        assert np.all((raw-r) % (s*Q) == 0)
        k = int((r*r).sum())
        assert k < s*s
        assert k == {"quarter": 13, "two_chains": 12, "branching": 17}[name]
        assert rank_real(x) == rank_lift(x, s*Q) == D-len(removed)
        assert rank_real((n-r).tolist()) == D and rank_real((n-raw+r).tolist()) == D
        # Exact worst-case over all 16^16 inputs. Each coordinate is linear on the box.
        error = 15*max(int(np.maximum(r, 0).sum(axis=1).max()), int(np.maximum(-r, 0).sum(axis=1).max()))
        assert (2*error < s) == (name != "quarter")
        assert all((z+s//2)//s % Q == int(i == j)
                   for i, row in enumerate(x) for j, z in enumerate(row))
        fits = bool(n.min() >= -(1 << 31) and n.max() < 1 << 31)
        assert fits == (name != "two_chains")
        for matrix_name, a in (("S_Z", n), ("U", u), ("V", v), ("R", r)):
            for i, row in enumerate(a):
                factors.append(dict(plan=name, matrix=matrix_name, row=i,
                                    entries=" ".join(map(str, row))))
        assert int(abs(n).max())*D*15 < 1 << 62
        for case, a in tables:
            got = apply(u, v, b, a)
            reference = ((a @ n.T + s//2)//s) % Q
            assert np.array_equal(got, reference)
            diff = np.abs(got.astype(np.int64)-a)
            bad = int(np.any(diff, axis=1).sum())
            tests.append(dict(plan=name, case=case, vectors=len(a), incorrect_vectors=bad,
                              incorrect_entries=int(np.count_nonzero(diff)), max_error=int(diff.max())))
            if name != "quarter" or case == "one_hot":
                assert not bad
            elif case == "three_times":
                assert bad == 13
        results.append(dict(plan=name, b=b, q=26, K=k, real_rank=D-len(removed), channels=len(v),
                            max_abs_row_error_scaled=error, denominator=s, universal=int(2*error < s),
                            S_Z_fits_i32=int(fits), U_nnz=int(np.count_nonzero(u)),
                            V_nnz=int(np.count_nonzero(v)), U_max=int(abs(u).max()), V_max=int(abs(v).max()),
                            min_S_Z=int(n.min()), max_S_Z=int(n.max())))
    save(out / "readouts.csv", results)
    save(out / "readout_tests.csv", tests)
    save(out / "matrices.csv", factors)
    errors, n = score_replay(out, systems)
    result = dict(vectors_per_plan=sum(len(x) for _, x in tables), universal_linear_lifts=2,
                  score_queries_per_plan=n, score_mismatches=errors,
                  conventional_packed_words=2, controls_with_failure=1)
    summary(out / "readout.json", result)
    return result
