"""Add one independent arm to the twelve controls in a separate experiment.
Common output quality targets may be tightened in this process.
"""
import argparse,math,sys
from pathlib import Path
from planning import Arm,ARMS
from quality import LIMITS
from run_study import main as benchmark

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    p.add_argument('--out',required=True,type=Path,help='New directory for custom raw data')
    p.add_argument('--rule',choices=['native','size','mac','line','axes','tuned'],default='native')
    for feature in ('conventional','graph','cache','arithmetic'):
        p.add_argument('--'+feature,action='store_true')
    p.add_argument('--relative-l2',type=float,default=LIMITS['relative_l2'])
    p.add_argument('--kl-nats',type=float,default=LIMITS['kl_nats'])
    args,others=p.parse_known_args()
    if args.out.exists(): p.error('Use a new output directory.')
    if args.rule=='tuned' and not args.graph:
        p.error('The conventional calibration measures replay and needs --graph.')
    for name in ('relative_l2','kl_nats'):
        n=getattr(args,name)
        if not math.isfinite(n) or not 0<=n<=LIMITS[name]:
            p.error('Custom quality limits can only be tightened.')
        LIMITS[name]=n
    ARMS['X']=Arm(args.rule,args.conventional,args.graph,args.cache,args.arithmetic,
                  'Custom experiment. Keep separate from the primary analysis.')
    sys.argv=[sys.argv[0],'--out',str(args.out),*others]
    benchmark()
