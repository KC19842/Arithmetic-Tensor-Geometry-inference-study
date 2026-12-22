"""Reconstruct the V18 proof certificates, controls and decision replay offline."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/"v17"
PRIOR=HERE.parent/"v16"
V17="7d4ab67ffb7c80df6424d73c3c699575d1be2ab4"
PINS={OLD:("b0777efcafb0706cae3c61be09df27bebafd023836d9dd874002ed9f00cc1707",62),
      PRIOR:("452fb76e3f910111a41c23d89a4ba5f0886927fd1b92a4f64405d2b67ab93890",58)}


def require(value,*message):
    if not value:
        raise ValueError(message)


def verify(folder,pin=None):
    data=(folder/"SHA256SUMS.txt").read_bytes()
    if pin:
        require(sha256(data).hexdigest()==pin[0],"changed inventory",folder.name)
    paths=set()
    for line in data.decode("utf8").splitlines():
        expected,name=line.split("  ",1)
        path=(folder/name).resolve()
        require(folder in path.parents and path.relative_to(folder).as_posix()==name and name not in paths,name)
        require(sha256(path.read_bytes()).hexdigest()==expected,"checksum",name)
        paths.add(name)
    require("run.py" in paths and "results/summary.json" in paths)
    if pin:
        require(len(paths)==pin[1])
    return paths


def build(out):
    from certify import ATG,dump,check,ROOT
    import algebra
    import bounds
    import controls
    import crossing
    import decisions
    import finite
    import limits
    import obstacles
    import stress
    import verify_numbers
    import verify_crossing
    from geometry16 import panels
    from evidence import Source
    out.mkdir(parents=True,exist_ok=False)
    check(ROOT==OLD)
    src=Source()
    try:
        archive,hardware,fresh=panels(src)
        plan=fresh["354"][2]
        print("Verified the V16 and V17 inventories and reconstructed the V15 inputs.",flush=True)
        basic=bounds.run(out)
        independent={str(n)+"/"+str(b):row for (n,b),row in
                     verify_numbers.verify(out/"profiles.csv").items()}
        print("Basic triangle coefficient",basic["8"],flush=True)
        directed=crossing.run(plan,out)
        independent_grid=verify_crossing.verify(out)
        check(directed["loss_up"]==independent_grid["loss_up"])
        print("Eight-reader grid coefficient",directed["loss_up"],flush=True)
        aux=algebra.run(out)
        tests=stress.run(out)
        local=controls.run(plan,out)
        small=finite.run(plan,out)
        ablated=limits.run(plan,out)
        obstacle=obstacles.run(out)
        print("Verified both finite proofs, local controls, signed kernels and marker expansions.",flush=True)
        replay=decisions.run(src,archive,hardware,fresh,out)
        check(independent_grid["positive_units"]==replay["sensitivity"]["margins"][-1]["gap_units"])
        print("Newly resolved comparison records",replay["pairs"]["fresh_new"],
              "distinct input and plan pairs",replay["pairs"]["unique_input_pairs"],flush=True)
        dump(out/"summary.json",dict(version=18,parent=V17,manuscript=ATG,
            status=dict(eight_reader_three_halves="proved conditional on cited ATG inputs",
                        general_three_halves="open",group354_price_first="g64",
                        hardware_measurements=0,external_review=False),
            triangle=basic,grid=directed,independent_triangle=independent,
            independent_grid=independent_grid,algebra=aux,stress=tests,controls=local,
            finite=small,ungraded=ablated,ungraded_limitation=obstacle,replay=replay))
    finally:
        src.archive.close()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,help="Generate into a new directory instead of comparing.")
    args=parser.parse_args()
    require(sys.version_info>=(3,10))
    for folder,pin in PINS.items():
        verify(folder,pin)
    if not args.out or (HERE/"SHA256SUMS.txt").exists():
        listed=verify(HERE)
        wanted={p.name for p in (HERE/"results").iterdir()}
        require({"results/"+s for s in wanted}=={p for p in listed if p.startswith("results/")})
    sys.path[:0]=[str(HERE),str(OLD),str(PRIOR)]
    if args.out:
        build(args.out)
        return
    with TemporaryDirectory() as d:
        out=Path(d)/"results"
        build(out)
        names={p.name for p in out.iterdir()}
        require(wanted==names,"output inventory",wanted^names)
        for name in sorted(names):
            require((HERE/"results"/name).read_bytes()==(out/name).read_bytes(),"output mismatch",name)
        print("Verified all",len(names),"V18 results byte for byte.")


if __name__=="__main__":
    main()
