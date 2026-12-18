"""Recompute V10 on CPU. No hardware measurements or external calls."""
import argparse
from pathlib import Path
import tempfile
import certify
from io_utils import summary
import chain
import exact
import graphics
import independent

HERE = Path(__file__).resolve().parent


def export(dest):
    data = dest/"results"
    bounds = certify.audit(data,certify.cases())
    backup = independent.verify(data)
    assert all(bounds[k] == backup[k] for k in ("plans","pairs_per_mode","safe_log2_K","group_log2_K"))
    print("Recomputed global limits for",bounds["plans"],"plans and",bounds["pairs_per_mode"],
          "pairs per ranking",flush=True)
    examples = chain.examples(data)
    search = chain.exhaustive(data)
    assert search["first"]==6 and search["first_reversal_disagreeing_with_path"]==13
    scale = chain.scaling(data)
    second = exact.check(data)
    assert (examples,search["pairs"]) == (second["examples"],second["pair_signs"])
    small = exact.matrices(data)
    print("Checked",search["pairs"],"class pairs and",small["lifts"]["matrices"],"finite lifts",flush=True)
    summary(data/"summary.json",dict(bounds=bounds,independent=backup,search=search,
             examples=examples,scaling=scale,integer_check=second,small=small))
    graphics.placements(data,dest/"global.svg")
    graphics.scaling(data,dest/"scaling.svg")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,help="Generate a separate copy in a new directory")
    a = p.parse_args()
    if not __debug__:
        raise RuntimeError("Leave assertions enabled")
    if a.out:
        a.out.mkdir(parents=True,exist_ok=False)
        export(a.out)
        return
    with tempfile.TemporaryDirectory() as folder:
        dest = Path(folder)
        export(dest)
        expected = [p.relative_to(HERE) for p in (HERE/"results").glob("*")]
        expected += [Path("global.svg"),Path("scaling.svg")]
        created = sorted(f.relative_to(dest) for f in dest.rglob("*") if f.is_file())
        assert created == sorted(expected)
        for f in created:
            assert (dest/f).read_bytes() == (HERE/f).read_bytes(),f
        print("V10 verified",len(created),"files byte for byte.")


if __name__ == "__main__":
    main()
