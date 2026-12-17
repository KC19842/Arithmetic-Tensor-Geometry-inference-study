"""Randomized complete blocks of cold-cache inference. Run validate_math.py first."""
from pathlib import Path
from datetime import datetime, timezone
import argparse, csv, gc, hashlib, json, os, platform, random, subprocess, time
from dataclasses import asdict
import numpy as np
import torch
import modes, workloads, conventional, reuse, quality
from planning import ARMS
from atg_gpu import digits

ROOT=Path(__file__).resolve().parent

def save(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf-8')

def utc():
    return datetime.now(timezone.utc).isoformat()

def hashed(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def run_stream(runner,stream):
    runner.clear()
    torch.cuda.synchronize()
    start=time.perf_counter_ns()
    values=[runner(x) for x,_ in stream]
    torch.cuda.synchronize()
    elapsed=(time.perf_counter_ns()-start)*1e-6
    return values,elapsed/len(stream)

def report_metrics(meta,arm,runner,n,peak):
    setup=meta['strategies'][arm]
    route=meta['paths'][setup['key']]
    counts=route['profile']
    use=runner.misses/n
    assert runner.hits+runner.misses==n
    return dict(hit_rate=runner.hits/n,cache_payload_bytes=runner.payload,
        peak_bytes=peak,graph_live_bytes=route['graph_live_bytes'],
        parameter_bytes=route['parameter_bytes'],hardware_dram_bytes=None,
        h2d_bytes=counts['input_bytes']*use,d2h_bytes=counts['output_bytes']*use,
        **{k:counts[k]*use for k in ('operators','flops','read_bytes','write_bytes')})

@torch.no_grad()
def experiment(name,batch,cal,test,task_seed,args,out,writer,fh,checks,scans,plans):
    model=modes.load(name,'cuda')
    funcs,meta,scan=conventional.build(model,name,batch,cal,task_seed)
    scans.extend(scan)
    plans.append(meta)
    for p in meta['paths'].values():
        if p['profile']['unknown_flop_ops']:
            raise RuntimeError(p['profile']['unknown_flop_ops'])
    print(name,batch,'orders:',{a:v['order'] for a,v in meta['strategies'].items()},flush=True)
    assert meta['strategies']['D']['key']==meta['strategies']['E']['key']
    assert meta['strategies']['D']['key']==meta['strategies']['D-R']['key']
    runners={a:reuse.Runner(funcs[s['key']],s['capacity']) for a,s in meta['strategies'].items()}
    # Each model sees the same streams for a given batch, seed and trial.
    fixed=workloads.streams(test,batch,args.requests,args.seed+batch)
    block=random.Random(task_seed)
    names=list(fixed)
    block.shuffle(names)
    for scenario in names:
        stream=fixed[scenario]
        ref=torch.cat([model(x.cuda()).cpu() for x,_ in stream])
        labels=torch.cat([y for _,y in stream])
        trace=workloads.digest(stream)
        order=list(runners)
        block.shuffle(order)
        for arm in order:
            runner=runners[arm]
            # Warm-up also verifies outputs with a fresh cache before every timing block.
            for _ in range(args.warmup):
                run_stream(runner,stream)
            torch.cuda.synchronize()
            torch.cuda.reset_peak_memory_stats()
            initial=torch.cuda.memory_allocated()
            result,_=run_stream(runner,stream)
            peak=torch.cuda.max_memory_allocated()-initial
            truth=quality.evaluate(torch.cat(result),ref,labels)
            checks.append(dict(model=name,batch=batch,workload=scenario,arm=arm,trace=trace,
                       **report_metrics(meta,arm,runner,len(stream),peak),**truth))
            if not truth['passed']:
                print('Quality failure',name,batch,scenario,arm,truth,flush=True)
        for trial in range(args.rounds):
            block.shuffle(order)
            for position,arm in enumerate(order):
                runner=runners[arm]
                values,ms=run_stream(runner,stream)
                check=quality.evaluate(torch.cat(values),ref,labels)
                writer.writerow(dict(model=name,batch=batch,workload=scenario,trial=trial,
                    position=position,arm=arm,ms=ms,hits=runner.hits,misses=runner.misses,
                    **check))
                if not check['passed']:
                    raise ArithmeticError(f'{name} {batch} {scenario} {arm} did not meet quality targets')
            fh.flush()
        for r in runners.values():
            r.clear()
    save(out/'plans.json',plans)
    save(out/'quality_and_memory.json',checks)
    save(out/'order_scan.json',scans)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=ROOT/'new_run')
    p.add_argument('--data',type=Path,default=modes.DATA)
    p.add_argument('--seed',type=int,default=43167)
    p.add_argument('--rounds',type=int,default=15)
    p.add_argument('--requests',type=int,default=16)
    p.add_argument('--warmup',type=int,default=2)
    p.add_argument('--batches',type=int,nargs='+',default=[1,16,64])
    p.add_argument('--models',nargs='+',default=['modes','conv','mlp'],choices=['modes','conv','mlp'])
    args=p.parse_args()
    if not torch.cuda.is_available(): p.error("CUDA PyTorch required for the matched graph study.")
    if not (4<=args.requests<=64 and args.rounds>=2 and args.warmup>=1 and
            min(args.batches)>=1 and max(args.batches)<=128 and max(args.batches)*args.requests<=6000):
        p.error("Invalid schedule.")
    out=args.out
    out.mkdir(exist_ok=True,parents=True)
    math_path=ROOT/'results'/'math.json'
    audit=json.loads(math_path.read_text(encoding='utf-8'))
    assert audit['passed']>0 and all(t['passed'] for t in audit['tests'])
    gpu=torch.cuda.get_device_name()
    driver=subprocess.check_output(['nvidia-smi','--query-gpu=driver_version','--format=csv,noheader'],text=True).strip()
    torch.manual_seed(args.seed)
    torch.set_num_threads(1)
    torch.backends.cudnn.conv.fp32_precision="ieee"
    torch.backends.cudnn.benchmark=False
    torch.set_float32_matmul_precision('highest')
    state=dict(started=utc(),math_validated=audit['completed_utc'],device=gpu,driver=driver,
        precision='FP32, cuDNN ieee, highest matmul',torch=str(torch.__version__),cuda=str(torch.version.cuda),
        python=platform.python_version(),os=platform.system(),cpu_threads=torch.get_num_threads(),
        seed=args.seed,rounds=args.rounds,requests=args.requests,warmup=args.warmup,batches=args.batches,
        models=args.models,quality=quality.LIMITS,arms={k:asdict(v) for k,v in ARMS.items()},
        hashes={str(f.relative_to(ROOT)):hashed(f) for f in [modes.WEIGHTS,*digits.WEIGHTS.glob('*.npz')]})
    save(out/'run.json',state)
    cal=[t[-1000:].clone() for t in digits.dataset(args.data,'cpu',train=True)]
    test=digits.dataset(args.data,'cpu')
    checks,scans,plans=[],[],[]
    header='model batch workload trial position arm ms hits misses relative_l2 kl_nats max_abs changed count correct passed'.split()
    with (out/'trials.csv').open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=header)
        writer.writeheader()
        schedule=[(name,b) for name in args.models for b in args.batches]
        random.Random(args.seed).shuffle(schedule)
        state['schedule']=schedule
        for i,(name,batch) in enumerate(schedule):
            experiment(name,batch,cal,test,args.seed+123*i,args,out,writer,f,checks,scans,plans)
            gc.collect()
            torch.cuda.empty_cache()
    state['finished']=utc()
    save(out/'run.json',state)
    print('Completed',len(checks),'workload/arm combinations',flush=True)

if __name__=='__main__':
    main()
