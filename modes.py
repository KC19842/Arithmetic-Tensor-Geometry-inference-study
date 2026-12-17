"""An order-sensitive training harness. The mode maps commute in exact arithmetic."""
from pathlib import Path
import hashlib
import json
import numpy as np
import torch
from torch import nn
from atg_gpu import digits

HOME = Path(__file__).resolve().parent
DATA = HOME / "data" if (HOME/"data").exists() else HOME.parent.parent/"work"/"mnist"
SHAPE = (4, 7, 4, 7)
TARGET = (5, 9, 3, 5)
NATIVE = (0, 1, 2, 3)
WEIGHTS = HOME/"modes.npz"


class ModeClassifier(nn.Module):
    def __init__(self):
        super().__init__()
        self.maps = nn.ModuleList([nn.Linear(a, b, bias=False) for a,b in zip(SHAPE, TARGET)])
        self.tail = nn.Sequential(nn.Flatten(), nn.Linear(675, 128), nn.ReLU(), nn.Linear(128, 10))
        self.order = NATIVE

    def forward(self, x):
        x = x.reshape(-1, *SHAPE)
        for k in self.order:
            y = x.movedim(k+1, -1).contiguous()
            x = self.maps[k](y).movedim(-1, k+1)
        return self.tail(x.contiguous())


def load(name, device):
    if name != "modes":
        return digits.load_model(name, device)
    model = ModeClassifier()
    with np.load(WEIGHTS, allow_pickle=False) as f:
        model.load_state_dict({k:torch.from_numpy(f[k]) for k in f})
    return model.to(device).eval().requires_grad_(False)


def train(path=WEIGHTS, device="cuda", seed=2927, epochs=6):
    torch.manual_seed(seed)
    x,y = digits.dataset(DATA, device, train=True)
    net = ModeClassifier().to(device)
    opt = torch.optim.AdamW(net.parameters(), lr=0.003)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(opt, epochs, eta_min=0.00025)
    trace = []
    for _ in range(epochs):
        net.train()
        for idx in torch.randperm(59000, device=device).split(256):
            opt.zero_grad(set_to_none=True)
            loss = nn.functional.cross_entropy(net(x[idx]), y[idx])
            loss.backward()
            opt.step()
        scheduler.step()
        with torch.no_grad():
            correct = net.eval()(x[59000:]).argmax(-1).eq(y[59000:]).sum().item()
            trace.append(correct)
            print("Validation correct / 1000", correct, flush=True)
    np.savez_compressed(path, **{k:p.detach().cpu().numpy() for k,p in net.state_dict().items()})
    path.with_suffix(".json").write_text(json.dumps(dict(
        seed=seed, train=59000, validation=1000, correct=trace, batch=256,
        epochs=epochs, torch=str(torch.__version__),
        sha256=hashlib.sha256(path.read_bytes()).hexdigest()), indent=2))


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, default=HOME/"retrained.npz")
    train(p.parse_args().out)
