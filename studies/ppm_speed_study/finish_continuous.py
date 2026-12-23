import os,sys,time,subprocess
from pathlib import Path
P=Path(__file__).resolve().parent;R=P/'realistic_navigation';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1');python=sys.executable;reportpython=os.environ.get('ROTORFIELD_REPORT_PYTHON', sys.executable)
previous=None
while True:
 counts=tuple(len(list((R/name).glob('route_*.csv'))) for name in ['tracking','regional'])
 if counts!=previous:print('Completed routes / 100: tracking',counts[0],'regional',counts[1],flush=True);previous=counts
 if counts==(100,100):break
 time.sleep(30)
for exe,name in [(python,'analyze_continuous.py'),(python,'verify_continuous.py'),(reportpython,'build_continuous_report.py')]:
 print('Running',name,flush=True);subprocess.run([exe,str(P/name)],env=env,check=True)
subprocess.run(['pdftoppm','-scale-to','1100','-png',str(R/'CONTINUOUS_NAVIGATION.pdf'),str(R/'tmp/page')],check=True)
print('READY_FOR_VISUAL_REVIEW',flush=True)
