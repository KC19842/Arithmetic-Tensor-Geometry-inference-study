"""CUDA graph benchmark for an immutable collection of handwritten digits."""
import argparse,csv,gzip,hashlib,json,platform,random,subprocess,time
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
import torch
from torch import nn
from model import (SEEDS,STEPS,BATCH,PANELS,WARM,ROUNDS,METHODS,N_BITS,room,
                   stream,sparse,direct,stress_fields)
from kernel import Heads

ROOT=Path(__file__).resolve().parent
IMAGE='t10k-images-idx3-ubyte.gz'
LABEL='t10k-labels-idx1-ubyte.gz'
HASHES={IMAGE:'8d422c7b0a1c1c79245a5bcf07fe86e33eeafee792b84584aec276f5a2dbc4e6',
        LABEL:'f7ae60f92e00ec6debd23a6088c31dbd2371eca3ffa0defaefb259924204aec6',
        'mlp.npz':'67fa309c111b36d4cc74f95879589e076ebcc9f80f68dee5cec880a491d75c5a'}

def now():
    return datetime.now(timezone.utc).isoformat()

def sync():
    torch.cuda.synchronize()
    return time.perf_counter_ns()

def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()

def cuda_test(heads):
    # Check all methods including cancellations and the exact first folded slot.
    rng=np.random.default_rng(8009)
    r=room(N_BITS)
    values=np.concatenate([stress_fields(N_BITS,r),rng.integers(1<<N_BITS,size=(8192,4))])
    digits=torch.as_tensor((values[:,:,None]//10**np.arange(6,-1,-1))%10,device='cuda')
    out=torch.empty((len(values),5),device='cuda',dtype=torch.int32)
    for m in METHODS:
        a=r if m.startswith('fold') else 0
        heads(m,digits,out)
        got=out.cpu().numpy()
        assert np.array_equal(got[:,:4],values)
        assert np.array_equal(got[:,4],direct(values,N_BITS,a))
        assert np.array_equal(got[:,4],sparse(values,N_BITS,a))
    return len(values)

def setup(data):
    for file in (ROOT/'mlp.npz',data/IMAGE,data/LABEL):
        assert sha(file)==HASHES[file.name],file
    x=np.frombuffer(gzip.decompress((data/IMAGE).read_bytes()),dtype=np.uint8,offset=16).copy()
    y=np.frombuffer(gzip.decompress((data/LABEL).read_bytes()),dtype=np.uint8,offset=8).copy()
    images=(torch.as_tensor(x.reshape(10000,784),device='cuda').float()/255.-.1307)/.3081
    net=nn.Sequential(nn.Flatten(),nn.Linear(784,256),nn.ReLU(),nn.Linear(256,128),
                      nn.ReLU(),nn.Linear(128,10))
    with np.load(ROOT/'mlp.npz',allow_pickle=False) as z:
        net.load_state_dict({k:torch.from_numpy(z[k]) for k in z})
    return images,y,net.eval().requires_grad_(False).cuda()

def save(folder,filename,records):
    with (folder/filename).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]))
        w.writeheader()
        w.writerows(records)

@torch.no_grad()
def run(data,folder):
    if not __debug__:raise ValueError('Run without -O')
    torch.set_num_threads(1)
    torch.set_float32_matmul_precision('highest')
    meta=dict(start=now(),device=torch.cuda.get_device_name(),cuda=torch.version.cuda,
              python=platform.python_version(),numpy=np.__version__,torch=str(torch.__version__),
              driver=subprocess.check_output(['nvidia-smi','--query-gpu=driver_version','--format=csv,noheader'],text=True).strip(),
              seeds=SEEDS,warmups=WARM,rounds=ROUNDS,batch=BATCH,steps=STEPS,panels=PANELS,
              source={p:sha(ROOT/p) for p in ('model.py','benchmark.py','head.cu','kernel.py','PROTOCOL.md','mlp.npz')},
              data=HASHES)
    imgs,labels,mlp=setup(data)
    heads=Heads()
    meta['cuda_probes_per_kernel']=cuda_test(heads)
    # Evaluate the complete cache once per setup trial, after burn-in.
    build=[]
    for rep in range(-WARM,ROUNDS):
        start=sync()
        cache=mlp(imgs).argmax(-1)
        build.append(dict(trial=rep,ms=(sync()-start)/1e6))
    save(folder,'cache.csv',build)
    classes=cache.cpu().numpy()
    meta.update(cache_bytes=cache.numel()*cache.element_size(),digit_correct=int((classes==labels).sum()))
    np.savez_compressed(folder/'classes.npz',truth=labels,predicted=classes.astype(np.uint8))
    ids=torch.zeros((STEPS,BATCH*28),device='cuda',dtype=torch.int64)
    pairs=[(hit,m) for hit in (0,1) for m in METHODS]
    graphs={}
    js=[]
    work=torch.cuda.Stream()
    work.wait_stream(torch.cuda.current_stream())
    with torch.cuda.stream(work):
        for hit,m in pairs:
            # Materialize identical digit and output buffers for auditing in every path.
            out=torch.empty((STEPS,BATCH,5),device='cuda',dtype=torch.int32)
            predicted=torch.empty_like(ids)
            def forward():
                for step in range(STEPS):
                    dest=predicted[step]
                    if hit:
                        torch.index_select(cache,0,ids[step],out=dest)
                    else:
                        dest.copy_(mlp(imgs.index_select(0,ids[step])).argmax(-1))
                    heads(m,dest,out[step])
            for _ in range(3):
                forward()
            sync()
            graph=torch.cuda.CUDAGraph()
            start=sync()
            with torch.cuda.graph(graph,stream=work):
                forward()
            js.append(dict(cached=hit,method=m,capture_ms=(sync()-start)/1e6))
            graphs[hit,m]=graph,predicted,out
    save(folder,'capture.csv',js)
    sync()
    begin,end=(torch.cuda.Event(enable_timing=True) for _ in range(2))
    begin.record()
    end.record()
    sync()
    trials=[]
    quality=[]
    for seed in SEEDS:
        rng=random.Random(seed)
        for panel in rng.sample(PANELS,len(PANELS)):
            ix,target=stream(seed,panel,labels)
            ids.copy_(torch.from_numpy(ix.reshape(STEPS,-1)))
            expected_digits=classes[ix]
            decoded=(expected_digits*(10**np.arange(6,-1,-1))).sum(-1)%(1<<N_BITS)
            truth=direct(target,N_BITS)
            exact=direct(decoded,N_BITS)
            refs={}
            for m in METHODS:
                fold=room(N_BITS) if m.startswith('fold') else 0
                result=direct(decoded,N_BITS,fold)
                assert np.array_equal(result,sparse(decoded,N_BITS,fold))
                ideal=direct(target,N_BITS,fold)
                count=truth.size
                row=dict(seed=seed,panel=panel,method=m,queries=count,
                        unique_images=len(np.unique(ix)),digit_requests=ix.size,
                        source_positives=int(truth.sum()),correct=int((truth==result).sum()),
                        false_positive=int(((truth==0)&(result==1)).sum()),
                        false_negative=int(((truth==1)&(result==0)).sum()),
                        changed_from_exact=int((result!=exact).sum()),
                        ideal_changed=int((ideal!=truth).sum()),
                        wrong_digits=int((labels[ix]!=expected_digits).sum()))
                quality.append(row)
                refs[m]=np.concatenate([decoded,result[...,None]],axis=-1).astype(np.int32)
            checks={}
            for a,(graph,stored,out) in graphs.items():
                graph.replay()
                assert np.array_equal(stored.cpu().numpy(),expected_digits.reshape(STEPS,-1))
                assert np.array_equal(out.cpu().numpy(),refs[a[1]])
                checks[a]=hashlib.sha256(refs[a[1]].tobytes()).hexdigest()
            for rep in range(-WARM,ROUNDS):
                for pos,a in enumerate(rng.sample(pairs,len(pairs))):
                    graph,stored,out=graphs[a]
                    start=sync()
                    begin.record()
                    graph.replay()
                    end.record()
                    stop=sync()
                    wall=(stop-start)/1e6
                    device=begin.elapsed_time(end)
                    digest=hashlib.sha256(out.cpu().numpy().tobytes()).hexdigest()
                    assert digest==checks[a]
                    trials.append(dict(seed=seed,panel=panel,trial=rep,position=pos,
                        cached=a[0],method=a[1],wall_ms=wall,device_ms=device,output_sha256=digest))
            print(seed,panel,[v['correct'] for v in quality[-4:]],flush=True)
    meta.update(end=now(),peak_allocated=torch.cuda.max_memory_allocated())
    save(folder,'trials.csv',trials)
    save(folder,'quality.csv',quality)
    (folder/'run.json').write_text(json.dumps(meta,indent=2),encoding='utf8')
    graphs.clear()
    del graph
    heads.close()
    print('Measured',len(trials),'streams including warmups')

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--data',type=Path,required=True)
    cli.add_argument('--out',type=Path,required=True)
    args=cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    run(args.data,args.out)
