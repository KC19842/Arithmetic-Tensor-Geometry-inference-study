"""Fit integer pair-score tables from the original trained MLP and verified MNIST."""
import argparse
import gzip
import hashlib
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
WEIGHT_HASH = "67fa309c111b36d4cc74f95879589e076ebcc9f80f68dee5cec880a491d75c5a"
HASHES = ("440fcabf73cc546fa21475e81ea370265605f56be210a4024d2ca8f203523609",
          "8d422c7b0a1c1c79245a5bcf07fe86e33eeafee792b84584aec276f5a2dbc4e6",
          "3552534a0a558bbed6aed32b30c495cca23d567ec52cac8be1a0730e8010255c",
          "f7ae60f92e00ec6debd23a6088c31dbd2371eca3ffa0defaefb259924204aec6")
FIT = 59000
WIDTHS = (7, 8, 9)


def images(data):
    arrays = []
    for kind, offset in (("images-idx3", 16), ("labels-idx1", 8)):
        for part in ("train", "t10k"):
            raw = (data / f"{part}-{kind}-ubyte.gz").read_bytes()
            if hashlib.sha256(raw).hexdigest() != HASHES[len(arrays)]:
                raise ValueError("Unexpected MNIST data")
            arrays.append(np.frombuffer(gzip.decompress(raw), np.uint8, offset=offset))
    return np.concatenate(arrays[:2]).reshape(-1, 784), np.concatenate(arrays[2:])


def features(root, x):
    file = root / "atg_gpu/weights/mlp.npz"
    if hashlib.sha256(file.read_bytes()).hexdigest() != WEIGHT_HASH:
        raise ValueError("Unexpected MLP weights")
    with np.load(file, allow_pickle=False) as state:
        w = {k: state[k].astype(np.float64) for k in state.files}
    def layer(z, i):
        return z @ w[f"{i}.weight"].T + w[f"{i}.bias"]
    blocks = []
    for start in range(0, len(x), 2048):
        z = (x[start:start+2048].astype(np.float64) / 255 - 0.1307) / 0.3081
        for i in (1, 3):
            z = np.maximum(0, layer(z, i))
        blocks.append(z)
    z = np.vstack(blocks)
    return z, layer(z, 5)


def encode(z, normals, cuts):
    """Apply the frozen three median trees to rows of the last hidden layer."""
    codes = np.zeros((len(z), 3), np.int32)
    for field, normal in enumerate(normals):
        proj = z @ normal.T
        for level in range(normal.shape[0]):
            idx = codes[:, field]
            idx[:] = 2*idx + (proj[:, level] > cuts[field, (1 << level)-1 + idx])
    return codes


def tables(codes, teacher, h):
    f = []
    for field in range(3):
        u = codes[:FIT, field] >> (max(WIDTHS)-h)
        sums = np.zeros((1 << h, 10))
        np.add.at(sums, u, teacher)
        posterior = (sums + .1) / (np.bincount(u)[:, None] + 1)
        f.append(np.rint(14 * (posterior @ posterior.T)) + 1)
    return np.array(f, dtype=np.uint8)


def fit(data, root, out):
    x, labels = images(data)
    z, logits = features(root, x)
    top = logits.argmax(1).astype(np.uint8)
    soft = np.exp((logits[:FIT] - logits[:FIT].max(1, keepdims=True))/4)
    teacher = (np.eye(10)[labels[:FIT]] + soft / soft.sum(1, keepdims=True)) / 2
    normals = np.random.default_rng(517).standard_normal((3, max(WIDTHS), z.shape[1]))
    cuts = np.empty((3, (1 << max(WIDTHS))-1))
    for f, normal in enumerate(normals):
        proj = z[:FIT] @ normal.T
        idx = np.zeros(FIT, np.int32)
        for level in range(max(WIDTHS)):
            med = np.array([np.median(proj[idx == node, level]) for node in range(1 << level)])
            cuts[f, (1 << level)-1:(2 << level)-1] = med
            idx = 2*idx + (proj[:, level] > med[idx])
    codes = encode(z, normals, cuts)
    out.mkdir(exist_ok=True, parents=True)
    artifacts = dict(normals=normals, cuts=cuts, labels=labels[FIT:], top=top[FIT:],
                     codes=codes[FIT:].astype(np.uint16))
    for h in WIDTHS:
        artifacts[f"f{h}"] = tables(codes, teacher, h)
    np.savez_compressed(out / "model.npz", **artifacts)
    print("Test MLP top-1", (top[60000:] == labels[60000:]).mean(), flush=True)
    for h in WIDTHS:
        a = artifacts[f"f{h}"]
        print(h, a.shape, a.min(), a.max(), "odd fractions", (a%2).mean((1,2)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=HERE.parent)
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--out", type=Path, default=HERE/"rerun")
    a = p.parse_args()
    fit(a.data, a.root, a.out)
