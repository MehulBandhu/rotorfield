"""Same frozen model and seeds; exact weighted quantile replaces a full sort."""
import argparse
import run
from kernel_fast import filt
run.filt=filt
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1);p.add_argument('--audit',action='store_true');a=p.parse_args();run.run(a.shard,a.shards,a.audit)
