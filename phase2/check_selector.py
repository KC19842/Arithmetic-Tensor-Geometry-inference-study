"""Exercise every available selection method, including partial blocks. CUDA optional."""
import argparse
from infer import (np, ROOT, validate, arrange, score, METHODS, prepare, layout, run_gpu)


def check(cuda):
    if not __debug__:
        raise RuntimeError("Use assertions")
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    for h,n in [(7,17),(8,65536),(9,3073)]:
        x=validate(prepare(model,h,65536,"stride",123)[0][:n],h)
        f=model[f"f{h}"]
        original=score(x,f,h)
        for method in METHODS:
            choices=arrange(x,h,method,2,ROOT/"planning/results")
            t=layout(f,choices)
            assert 0 < len(choices) <= 10 and t.dtype==np.uint8
            if cuda:
                p,out=run_gpu(x,h,choices,t,374)
                assert p in choices
                np.testing.assert_array_equal(original,out)
    for test in [np.full((4,4),-1),np.full((3,4),1<<24),np.empty((0,4),int),
                 np.ones((30,3),int),np.zeros((2,4),"float32")]:
        try:
            validate(test,8)
        except ValueError:
            continue
        raise RuntimeError("Invalid input was accepted")
    print(len(METHODS),"methods checked on three batch sizes, CUDA =",cuda)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cuda",action="store_true")
    check(parser.parse_args().cuda)
