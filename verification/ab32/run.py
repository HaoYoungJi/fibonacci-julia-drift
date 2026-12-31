"""Run the degree 32 map, transfer, and excursion checks on a fresh copy."""
from pathlib import Path
import os, subprocess, sys
if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
    raise RuntimeError("Python assertions must be enabled")
root=Path(__file__).resolve().parent
os.environ.setdefault("DRIFT32_BITS","144")
os.environ.pop("DRIFT32_SEARCH",None)
n=int(sys.argv[1]) if len(sys.argv)>1 else 4
if n<=0 or len(sys.argv)>2:raise ValueError('run.py [worker_count]')
for args in [('base/replay.py',str(n)),('excursions.py',)]:
    subprocess.run([sys.executable,'-B','-u',*args],cwd=root,check=True)
print('ALL NUMERICAL CHECKS PASSED')
