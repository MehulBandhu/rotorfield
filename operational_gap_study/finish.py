"""Run the frozen final plan after corrected development checks complete."""
import os,sys,time,subprocess
from pathlib import Path
R=Path(__file__).resolve().parent;P=R.parent
def call(script,args=()):subprocess.run([sys.executable,str(R/script),*args],cwd=P,check=True)
def stage(audit=False):
 workers=[];logs=[]
 for i in range(10):
  log=(R/f"{'final_audit' if audit else 'final_main'}_{i}.log").open('w');logs.append(log);workers.append(subprocess.Popen([sys.executable,str(R/'run.py'),'--shard',str(i),'--shards','10']+(['--audit'] if audit else []),cwd=P,stdout=log,stderr=subprocess.STDOUT))
 dest=R/('audit' if audit else 'results');last=-1
 while any(w.poll() is None for w in workers):
  count=len(list(dest.glob('*.csv')))
  if count!=last:print('audit' if audit else 'main','complete',count,flush=True);last=count
  if any(w.poll() not in [None,0] for w in workers):raise RuntimeError('Simulation worker failed; inspect stage logs')
  time.sleep(2)
 assert all(w.returncode==0 for w in workers)
 for log in logs:log.close()
while len(list((R/'validation/nav_results').glob('*.csv')))<12 or len(list((R/'validation/audit_results').glob('*.csv')))<4:time.sleep(2)
time.sleep(3);call('freeze_plan.py');stage();stage(True);call('analyze.py');print('ANALYSIS COMPLETE',flush=True)
