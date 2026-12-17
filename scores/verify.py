"""CPU-only release audit. Recompute decisions, scores, hashes, timing statistics and plots."""
import hashlib
import json
import tempfile
from pathlib import Path
from xml.etree import ElementTree
from analyze import (HERE, read, check_outputs, summarize, chart, np, SEEDS, REPEAT,
                     MODES, PACKING, WIDTHS)
from panel import analyze
from packing import pack, amortize
from test_transfer import run


def verify(src):
    if not __debug__:
        raise RuntimeError("Assertions required for verification")
    run()
    file = src/"model.npz"
    model = dict(np.load(file, allow_pickle=False))
    for h in WIDTHS:
        f = model[f"f{h}"]
        z = pack(f)
        assert np.array_equal(z & 15,f[:,:,::2]) and np.array_equal(z >> 4,f[:,:,1::2])
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        analyze(model, out)
        for sub,modes,seeds in [("",MODES,SEEDS),("packing",PACKING,SEEDS),("repeat",PACKING,REPEAT)]:
            meta = json.loads((src/sub/"run.json").read_text(encoding="utf8"))
            assert meta["model_sha256"] == hashlib.sha256(file.read_bytes()).hexdigest()
            assert (meta["warmups"],meta["trials"],meta["unroll"]) == (5,21,64)
            check_outputs(src/sub, model, modes, seeds)
            values = summarize(src/sub, out/sub, modes, seeds)
            if not sub:
                chart(src,out,values)
                ElementTree.parse(out/"overview.svg")
        amortize(src,out)
        for path in out.rglob("*"):
            if path.is_file():
                assert path.read_bytes() == (src/path.relative_to(out)).read_bytes(), path.name
    panel = read(src/"panel.csv")
    assert len(panel) == 324
    for q in ("2","26"):
        group = [r for r in panel if r["q"]==q]
        assert [sum(r["decision"]==k for r in group) for k in ("rank","square","open")] == [12,31,65]
        assert not any(r["capped_decision"]=="square" for r in group)
        assert all(r["no_wrap_square_reject"]=="1" for r in group if r["decision"]=="square")
    assert sum(r["decision"]=="crossed" for r in panel)==108
    assert all(r["catalog_at_rank"]=="open" for r in read(src/"catalog.csv"))
    for name,count in (("planning.csv",21), ("conversion.csv",31)):
        rows = read(src/name)
        for h in WIDTHS:
            assert sorted(int(r["trial"]) for r in rows if int(r["h"])==h) == list(range(count))
    manifest = HERE/"SHA256SUMS.txt"
    for line in manifest.read_text(encoding="utf8").splitlines():
        expected, name = line.split("  ",1)
        assert hashlib.sha256((HERE/name).read_bytes()).hexdigest() == expected, name
    print("V5 verified. 324 capacity cases, 432 CUDA output hashes and 9072 timing records.")


if __name__ == "__main__":
    verify(HERE/"results")
