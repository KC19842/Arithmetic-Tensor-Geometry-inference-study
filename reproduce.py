"""Run a clean replication under a NEW directory, keeping all published files intact."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys

HERE=Path(__file__).resolve().parent

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True,help='New directory for scripts, results and weights')
    p.add_argument('--data',type=Path,help='Local folder with four gzip MNIST files')
    p.add_argument('--download',action='store_true',help='Download missing verified MNIST files into the new directory')
    args=p.parse_args()
    dest=args.out.resolve()
    if dest.exists(): p.error('Choose a new folder. Existing results are preserved.')
    data=(args.data or (HERE/'data' if (HERE/'data').is_dir() else HERE.parent.parent/'work'/'mnist')).resolve()
    if args.download:
        if args.data: p.error('Use --download or --data.')
        data=dest/'data'
    elif not data.is_dir():
        p.error('Supply --data for the existing MNIST directory or --download for a new local copy.')
    if sys.flags.optimize: p.error('Use Python without -O to keep validation enabled.')
    dest.mkdir(parents=True)
    for path in [*HERE.glob('*.py'),HERE/'modes.npz',HERE/'modes.json',HERE/'PROTOCOL.md']:
        shutil.copy2(path,dest/path.name)
    shutil.copytree(HERE/'atg_gpu',dest/'atg_gpu',ignore=shutil.ignore_patterns('__pycache__','data'))
    def call(*args):
        print('Running',*args,flush=True)
        subprocess.run([sys.executable,'-B',*map(str,args)],cwd=dest,check=True)
    call('validate_math.py')
    call('ablate_arithmetic.py')
    if args.download: call('atg_gpu/digits.py','--download','--data',data)
    call('test_study.py')
    call('metrics.py')
    call('probe_traffic.py')
    for seed,run in [('43167','primary'),('81493','repeat')]:
        call('run_study.py','--out','results/'+run,'--seed',seed,'--data',data)
    call('validate_results.py')
    call('reuse_study.py','--data',data)
    call('analyze.py')
    call('placement_check.py')
    call('figures.py')
    call('dashboard.py')
    call('check_tables.py')
    print('Completed',dest/'results'/'dashboard.html')

if __name__=='__main__':
    main()
