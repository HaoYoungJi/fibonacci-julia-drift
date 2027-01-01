"""Reproduce the analytic and row bounds from decimal centers and grid weights."""
import sys,hashlib,os,subprocess,argparse
from pathlib import Path
if not __debug__ or os.environ.get("PYTHONOPTIMIZE") not in ('',None,'0'):
    raise RuntimeError('Enable assertions')
p=argparse.ArgumentParser()
p.add_argument('--degree',type=int,choices=list(range(4,33,2)))
p.add_argument('--workers',type=int,default=4)
p.add_argument('--stage',choices=['files','maps','rows','bounds','all'],default='all')
a=p.parse_args()
if a.workers<1:p.error('Use a positive number of processes')
base=Path(__file__).resolve().parent
for line in (base/'SHA256SUMS').read_text().splitlines():
    digest,f=line.split('  ',1)
    assert hashlib.sha256((base/f).read_bytes()).hexdigest()==digest,f
print('Inputs matched',flush=True)
if a.stage=='files':sys.exit()
subprocess.run([sys.executable,'-B','budget.py'],cwd=base,check=True)
for l in [a.degree] if a.degree else range(4,33,2):
    env=dict(os.environ,DEG=str(l),DRIFT32_BITS='144')
    for stage,cmd in [('maps',['mapcheck.py']), ('rows',['rows.py',str(a.workers)]),('bounds',['constants.py'])]:
        if a.stage not in (stage,'all'):continue
        print(l,stage,flush=True)
        subprocess.run([sys.executable,'-B']+cmd,cwd=base,env=env,check=True)
print('Requested checks passed. Mathematical lemmas require independent review.')
