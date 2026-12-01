"""Wait for primary completion, then run secondary references and the paired audit."""
import os,time,json,subprocess,concurrent.futures
from pathlib import Path
R=Path(__file__).resolve().parent;PY='/Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python';ENV=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MPLCONFIGDIR='/private/tmp/ppm_mpl')
def job(spec):
 kind,mid=spec
 if kind=='reference':cmd=[PY,str(R/'run_references.py'),'--mission',str(mid)]
 elif kind=='reference_audit':cmd=[PY,str(R/'run_references.py'),'--mission',str(mid),'--audit']
 else:cmd=[PY,str(R/'run_fast.py'),'--audit','--shard',str(mid),'--shards','10']
 log=R/f'{kind}_{mid:03d}.log'
 with log.open('a') as f:subprocess.run(cmd,env=ENV,stdout=f,stderr=subprocess.STDOUT,check=True)
 return spec
if __name__=='__main__':
 old=-1
 while True:
  n=len(list((R/'results').glob('*.csv')))
  if n!=old:print('Primary complete',n,100,flush=True);old=n
  if n==100:break
  time.sleep(10)
 subprocess.run([PY,str(R/'fingerprint_inputs.py')],env=ENV,check=True)
 tasks=[('audit',i) for i in range(10)]+[('reference_audit',i) for i in [0,10,20,30,40,50,60,70,80,90]]+[('reference',i) for i in range(100)]
 with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
  futures=[ex.submit(job,x) for x in tasks]
  for i,f in enumerate(concurrent.futures.as_completed(futures)):print('Completed secondary task',i+1,len(tasks),f.result(),flush=True)
 subprocess.run([PY,str(R/'analyze.py')],env=ENV,check=True)
 subprocess.run([PY,str(R/'progression.py')],env=ENV,check=True)
 subprocess.run([PY,str(R/'secondary_checks.py')],env=ENV,check=True)
 print('ALL SIMULATIONS AND ANALYSIS COMPLETE',flush=True)
