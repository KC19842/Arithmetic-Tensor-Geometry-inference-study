"""Benchmark actual dense factor arrays versus sparse and direct controls."""
from datetime import datetime,timezone
import argparse,random,time,json,hashlib,subprocess,platform
from pathlib import Path
import numpy as np
import torch
from cuda_bridge import Kernels
from factors import build
from cases import (arms,probes,target,SEEDS,MOD_BITS,SIZES,PANELS,ROUNDS,WARM,METHODS,BATCH)
from audit import write

ROOT=Path(__file__).resolve().parent

def digest(data):
    return hashlib.sha256(data).hexdigest()

def now():
    return datetime.now(timezone.utc).isoformat()

def sync():
    torch.cuda.synchronize()
    return time.perf_counter_ns()

def as_words(matrix,packed):
    if packed:
        matrix=np.packbits(matrix&1,axis=1,bitorder='little')
    matrix=np.pad(matrix,((0,0),(0,(-matrix.shape[1])%4)))
    return np.ascontiguousarray(matrix).view(np.int32)

def prepare(n,q,method,records):
    start=sync()
    matrices=[f for bank in range(2) for f in build(n,q,method,bank)]
    assert all(a.shape==matrices[0].shape and a.dtype==np.int8 for a in matrices)
    width=matrices[0].shape[1]
    assert 2*width*128**2<2**31
    build_ms=(sync()-start)/1e6
    prepared={}
    for packed in ([False,True] if q==1 else [False]):
        start=sync()
        name=method+('_packed' if packed else '_byte')
        arrays=[as_words(m,packed) for m in matrices]
        mats=[torch.from_numpy(a).cuda() for a in arrays]
        pack_ms=(sync()-start)/1e6
        prepared[name]=mats
        records.append(dict(n=n,q=q,method=name,width=width,physical_width=mats[0].shape[1]*(32 if packed else 4),
                       factor_bytes=sum(a.nbytes for a in arrays),build_ms=build_ms,pack_upload_ms=pack_ms,
                       hashes=' '.join(digest(a) for a in arrays)))
    return prepared

@torch.no_grad()
def run(folder):
    if not __debug__:raise RuntimeError('Assertions required')
    folder.mkdir(parents=True,exist_ok=False)
    torch.set_num_threads(1)
    meta=dict(start=now(),gpu=torch.cuda.get_device_name(),torch=str(torch.__version__),
          python=platform.python_version(),numpy=np.__version__,cuda=torch.version.cuda,
          driver=subprocess.check_output(['nvidia-smi','--query-gpu=driver_version','--format=csv,noheader'],text=True).strip(),
          seeds=SEEDS,rounds=ROUNDS,warmups=WARM,queries=BATCH,
          source={s:digest((ROOT/s).read_bytes()) for s in ('benchmark.py','lookup.cu','factors.py',
                      'cuda_bridge.py','PROTOCOL.md','cases.py','audit.py')})
    # Establish the primary CUDA context on this thread before loading the module.
    torch.empty(1,device='cuda')
    kernels=Kernels()
    trials=[];setup=[]
    begin,end=[torch.cuda.Event(enable_timing=True) for _ in range(2)]
    begin.record()
    end.record()
    sync()
    rng=random.Random(388253)
    for n,q in rng.sample([(n,q) for n in SIZES for q in MOD_BITS],len(SIZES)*len(MOD_BITS)):
        print('Staging',n,q,flush=True)
        methods=arms(q)
        mats={}
        for m in METHODS:
            mats.update(prepare(n,q,m,setup))
        out=torch.empty(BATCH,dtype=torch.int32,device='cuda')
        for seed in SEEDS:
            for panel in rng.sample(PANELS,len(PANELS)):
                host=probes(n,seed,panel)
                assert host.min()>=0 and host.max()<(1<<n) and host.flags.c_contiguous
                x=torch.from_numpy(host).cuda()
                expected=target(host)
                assert expected.min()==0 and expected.max()==1
                calls={}
                stream=torch.cuda.Stream()
                for m in methods:
                    with torch.cuda.stream(stream):
                        stream.wait_stream(torch.cuda.default_stream())
                        # One launch per graph. All pointer and layout checks are outside timing.
                        kernels.launch_query(m,x,out,n,q,mats.get(m))
                        sync()
                        graph=torch.cuda.CUDAGraph()
                        with torch.cuda.graph(graph,stream=stream):
                            kernels.launch_query(m,x,out,n,q,mats.get(m))
                        calls[m]=graph
                    graph.replay()
                    assert np.array_equal(out.cpu().numpy(),expected),(n,q,seed,panel,m)
                out_hash=digest(expected)
                for rep in range(-WARM,ROUNDS):
                    for position,m in enumerate(rng.sample(methods,len(methods))):
                        start=sync()
                        begin.record()
                        calls[m].replay()
                        end.record()
                        stop=sync()
                        device=begin.elapsed_time(end)
                        got=digest(out.cpu().numpy())
                        if got!=out_hash:raise AssertionError((n,q,seed,panel,m,rep))
                        trials.append(dict(n=n,q=q,seed=seed,panel=panel,trial=rep,position=position,
                                    method=m,wall_ms=(stop-start)/1e6,device_ms=device,sha256=got))
                calls.clear()
                del graph
        mats.clear()
        torch.cuda.empty_cache()
    meta.update(finish=now(),peak_allocated=torch.cuda.max_memory_allocated())
    write(folder/'trials.csv',trials)
    write(folder/'setup.csv',setup)
    (folder/'run.json').write_text(json.dumps(meta,indent=2),encoding='utf8')
    kernels.close()
    print(len(trials),'verified launches')

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out',type=Path,required=True)
    run(cli.parse_args().out)
