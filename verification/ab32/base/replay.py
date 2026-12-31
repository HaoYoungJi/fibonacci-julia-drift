"""Run both proof stages from scratch. The search programs are not used."""
from pathlib import Path
import subprocess
import sys
import flint
if not __debug__ or sys.flags.optimize:raise RuntimeError("Run without -O or -OO")
root=Path(__file__).resolve().parent
print('Python',sys.version,'python-flint',flint.__version__,flush=True)
workers=int(sys.argv[1]) if len(sys.argv)>1 else 4
for step in [['checkmap.py'],['verifycells.py',str(workers)]]:
    subprocess.run([sys.executable,'-u',*step],cwd=root,check=True)
print('Both proof stages passed.')
