"""Finalize only when all fixed evaluation and convergence runs are complete."""
import os,time,subprocess
from pathlib import Path
P=Path(__file__).resolve().parent;R=P/'field_operation';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MPLCONFIGDIR='/private/tmp/ppm_mpl');python='/Users/mehulbandhu/Projects/orca-magnav-drive/.venv/bin/python';reportpython='/Users/mehulbandhu/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3';last=None
while True:
 n=len(list((R/'results').glob('mission_*.csv')))
 if n!=last:print('Corrected evaluation missions:',n,'/100',flush=True);last=n
 if n==100 and (R/'results/particle_checks.csv').exists():break
 time.sleep(30)
for exe,name in [(python,'analyze_field_operation.py'),(python,'verify_field_operation.py'),(python,'field_animation.py'),(reportpython,'build_field_report.py')]:
 print('Running',name,flush=True);subprocess.run([exe,str(P/name)],env=env,check=True)
subprocess.run(['/opt/homebrew/bin/pdftoppm','-scale-to','1100','-png',str(R/'FIELD_OPERATION.pdf'),str(R/'tmp/page')],check=True);print('READY_FOR_REVIEW',flush=True)
