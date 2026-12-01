"""Finish this authorized study, then render the report for visual review."""
from pathlib import Path
import sys,time,subprocess,os
P=Path(__file__).resolve().parent;R=P/'ground_velocity_study';last=None
# Numerical checks are fixed before observing the full performance results.
procs=[]
for i in range(4) if len(list((R/'numerical/results').glob('mission_*.csv')))<8 else []:
 log=open(R/f'numerical_{i}.log','w');procs.append(subprocess.Popen([sys.executable,str(P/'ground_numerical_checks.py'),'--shard',str(i),'--shards','4'],stdout=log,stderr=subprocess.STDOUT))
while True:
 n=len(list((R/'results').glob('site_*.csv')));c=len(list((R/'launch_calibration/results').glob('site_*.csv')));q=len(list((R/'numerical/results').glob('mission_*.csv')));z=len(list((R/'z_control/results').glob('site_*.csv')))
 if (n,c,q,z)!=last:print('Main',n,'/100; launch calibration',c,'/100; numerical',q,'/8; Z route',z,'/100',flush=True);last=(n,c,q,z)
 if n==100 and c==100 and q==8 and z==100 and len(list((R/'high_count/results').glob('mission_*.csv')))==8:break
 for proc in procs:
  if proc.poll() is not None and proc.returncode!=0:raise RuntimeError('Numerical worker failed; inspect numerical logs')
 time.sleep(10)
for proc in procs:assert proc.wait()==0
for name,python in [('analyze_ground_study.py',sys.executable),('build_ground_report.py','/Users/mehulbandhu/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3')]:
 print('Running',name,flush=True);subprocess.run([python,str(P/name)],check=True)
subprocess.run(['/opt/homebrew/bin/pdftoppm','-scale-to','1100','-png',str(R/'GROUND_VELOCITY.pdf'),str(R/'tmp/page')],check=True);print('READY_FOR_REVIEW',flush=True)
