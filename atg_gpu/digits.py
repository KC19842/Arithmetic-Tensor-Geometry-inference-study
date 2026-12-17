"""Reproducible training examples and checksum-verified MNIST input."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import struct
import time
import urllib.request

import numpy as np
import torch
from torch import nn


HERE = Path(__file__).resolve().parent
_LOCAL_DATA = HERE.parent.parent / "work" / "mnist"
DATA = _LOCAL_DATA if (_LOCAL_DATA.is_dir() and not (HERE/"data").exists()) else HERE/"data"
WEIGHTS = HERE / "weights"
BASE_URL = "https://storage.googleapis.com/cvdf-datasets/mnist/"
FILES = {
    "train-images-idx3-ubyte.gz": "440fcabf73cc546fa21475e81ea370265605f56be210a4024d2ca8f203523609",
    "train-labels-idx1-ubyte.gz": "3552534a0a558bbed6aed32b30c495cca23d567ec52cac8be1a0730e8010255c",
    "t10k-images-idx3-ubyte.gz": "8d422c7b0a1c1c79245a5bcf07fe86e33eeafee792b84584aec276f5a2dbc4e6",
    "t10k-labels-idx1-ubyte.gz": "f7ae60f92e00ec6debd23a6088c31dbd2371eca3ffa0defaefb259924204aec6",
}


def download(directory):
    directory.mkdir(exist_ok=True, parents=True)
    for name, sha in FILES.items():
        target = directory / name
        if target.exists():
            data = target.read_bytes()
        else:
            print("Downloading", name, flush=True)
            with urllib.request.urlopen(BASE_URL + name, timeout=90) as stream:
                data = stream.read(12_000_000)
        if hashlib.sha256(data).hexdigest() != sha:
            raise ValueError(f"Unexpected SHA256 for {target}. Supply a verified MNIST archive.")
        if not target.exists():
            target.write_bytes(data)


def _read(directory, name, device):
    path = directory / name
    if not path.is_file():
        raise FileNotFoundError(f"Missing {path}. Run digits.py --download with the same --data folder.")
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != FILES[name]:
        raise ValueError(f"MNIST checksum mismatch for {path}")
    buf = gzip.decompress(raw)
    code, n = struct.unpack(">II", buf[:8])
    if code == 2051:
        tensor = torch.from_numpy(np.frombuffer(buf, np.uint8, offset=16).copy())
        return preprocess(tensor.to(device).reshape(n, 1, 28, 28))
    if code == 2049:
        return torch.from_numpy(np.frombuffer(buf, np.uint8, offset=8).copy()).to(device).long()
    raise ValueError("Unknown MNIST format.")


def preprocess(images):
    """Normalize 0-255 grayscale digits with white foreground and black background."""
    return (images.float() / 255.0 - 0.1307) / 0.3081


def dataset(directory, device, train=False):
    kind = "train" if train else "t10k"
    return (_read(directory, kind+"-images-idx3-ubyte.gz", device),
            _read(directory, kind+"-labels-idx1-ubyte.gz", device))


class ParallelBlock(nn.Module):
    def __init__(self, cin, cout):
        super().__init__()
        self.spatial = nn.Sequential(nn.Conv2d(cin, cout, 3, padding=1, bias=False),
                                     nn.BatchNorm2d(cout))
        self.point = nn.Sequential(nn.Conv2d(cin, cout, 1, bias=False), nn.BatchNorm2d(cout))
        self.relu = nn.ReLU()
        self.pool = nn.MaxPool2d(2)

    def forward(self, x):
        return self.pool(self.relu(self.spatial(x) + self.point(x)))


def build(name):
    if name == "conv":
        return nn.Sequential(ParallelBlock(1, 16), ParallelBlock(16, 32),
                             ParallelBlock(32, 64), nn.Flatten(), nn.Linear(64*3*3, 10))
    if name == "mlp":
        # Real nonlinearities between each pair of projections prevent folding.
        return nn.Sequential(nn.Flatten(), nn.Linear(784, 256), nn.ReLU(),
                             nn.Linear(256, 128), nn.ReLU(), nn.Linear(128, 10))
    raise ValueError(f"Unknown architecture {name!r}")


def load_model(name, device, weights=WEIGHTS):
    model = build(name)
    with np.load(weights / (name+".npz"), allow_pickle=False) as state:
        model.load_state_dict({k: torch.from_numpy(state[k]) for k in state}, strict=True)
    return model.to(device).requires_grad_(False).eval()


def train_one(name, data, out, seed, epochs):
    torch.manual_seed(seed)
    x, y = data
    device = x.device
    model = build(name).to(device)
    train_count = 59000
    batch = 256
    optim = torch.optim.AdamW(model.parameters(), lr=0.002)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(optim, T_max=epochs, eta_min=0.00015)
    start = time.perf_counter()
    validation = []
    for epoch in range(epochs):
        model.train()
        for idx in torch.randperm(train_count, device=device).split(batch):
            optim.zero_grad(set_to_none=True)
            logits = model(x.index_select(0, idx))
            loss = nn.functional.cross_entropy(logits, y.index_select(0, idx))
            loss.backward()
            optim.step()
        sched.step()
        model.eval()
        with torch.no_grad():
            correct = (model(x[train_count:]).argmax(1) == y[train_count:]).sum().item()
        validation.append(correct)
        print(f"{name}  epoch {epoch+1}/{epochs}  validation {correct}/1000", flush=True)
    out.mkdir(exist_ok=True, parents=True)
    state = {k: t.detach().cpu().numpy() for k, t in model.state_dict().items()}
    np.savez_compressed(out / (name+".npz"), **state)
    return dict(seed=seed, epochs=epochs, train_count=train_count, validation_count=1000,
                validation_correct=validation, seconds=time.perf_counter()-start,
                batch_size=batch, torch=str(torch.__version__), device=str(device))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=DATA)
    p.add_argument("--download", action="store_true", help="Fetch the four public MNIST files.")
    p.add_argument("--train", action="store_true", help="Train new models using the training split.")
    p.add_argument("--out", type=Path, default=HERE/"trained")
    p.add_argument("--epochs", type=int, default=5)
    p.add_argument("--device", choices=["cuda","cpu"], default="cuda")
    args = p.parse_args()
    if args.download:
        download(args.data)
    if args.train:
        if args.epochs < 1:
            p.error("--epochs must be positive")
        data = dataset(args.data, args.device, train=True)
        record = {name: train_one(name, data, args.out, 1984+i, args.epochs)
                  for i, name in enumerate(("conv", "mlp"))}
        (args.out / "training.json").write_text(json.dumps(record, indent=2), encoding="utf-8")
    if not (args.train or args.download):
        p.print_help()


if __name__ == "__main__":
    main()
