"""Complete the current authorized sweep and render its report."""
from pathlib import Path
import sys,time,subprocess
P=Path(__file__).resolve().parent;R=P/'destination_sensitivity';last=None
while True:
 n=len(list((R/'results').glob('mission_*.csv')));m=len(list((R/'results/calibrated').glob('mission_*.csv')))
 if (n,m)!=last:print('Sensitivity missions',n,'/100; calibration missions',m,'/100',flush=True);last=(n,m)
 if n==100 and m==100 and (R/'results/particle_checks.csv').exists() and (R/'results/particle_checks_extended.csv').exists():break
 time.sleep(10)
for script,python in [('analyze_destination_sensitivity.py',sys.executable),('build_destination_report.py','/Users/mehulbandhu/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3')]:
 print('Running',script,flush=True);subprocess.run([python,str(P/script)],check=True)
subprocess.run(['/opt/homebrew/bin/pdftoppm','-scale-to','1100','-png',str(R/'DESTINATION_SENSITIVITY.pdf'),str(R/'tmp/page')],check=True)
print('READY_FOR_REVIEW',flush=True)
