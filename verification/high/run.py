"""Full replay from decimal polynomials and integer step functions."""
import os,sys,subprocess,hashlib,time,argparse
from pathlib import Path
import flint
if not __debug__ or os.environ.get('PYTHONOPTIMIZE') not in (None,'','0'):
    raise RuntimeError("Enable assertions")
p=argparse.ArgumentParser()
p.add_argument('--degree',choices=['64','128','both'],default='both')
p.add_argument('--bits',type=int,choices=[112,128,144,160,192,256],default=144)
p.add_argument('--workers',type=int,default=4)
a=p.parse_args()
assert a.workers>=1
root=Path(__file__).resolve().parent
print("python",sys.version,"python-flint",flint.__version__,flush=True)
for line in (root/'CHECKSUMS').read_text().splitlines():
    hexd,name=line.split('  ',1)
    assert hashlib.sha256((root/name).read_bytes()).hexdigest()==hexd, name
print('Input files matched',flush=True)
for d in (['64','128'] if a.degree=='both' else [a.degree]):
    env=dict(os.environ, DEG=d,DRIFT32_BITS=str(a.bits))
    for script in ['mapcheck','rows' if d=='64' else 'groupcheck','scalars']:
        args=[str(a.workers)] if script in ('rows','groupcheck') else []
        start=time.monotonic()
        print('Checking',d,script,flush=True)
        subprocess.run([sys.executable,'-B','-u','code/'+script+'.py',*args],env=env,cwd=root,check=True)
        print('Seconds',round(time.monotonic()-start,1),flush=True)
    print('ALL NUMERICAL CHECKS PASSED FOR DEGREE',d,flush=True)
