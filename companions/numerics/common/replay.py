"""Verify the supplied data. Use CPython without -O and python-flint 0.6.0."""
import argparse, os, sys, subprocess
from pathlib import Path
if not __debug__: raise RuntimeError("Run with assertions enabled")
root=Path(__file__).resolve().parent
groups={64:(62,64,66),68:(66,68,70,72),128:(126,128)}
def run(name,ell,base,extra=()):
    env=dict(os.environ,DEG=str(ell),BASE=str(base),DRIFT32_BITS="112")
    subprocess.run([sys.executable,"-B",str(root/name),*extra],check=True,cwd=root,env=env)
if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--base",type=int,choices=tuple(groups))
    ap.add_argument("--workers",type=int,default=1,help="Use fork for multiple workers")
    args=ap.parse_args()
    if args.workers<=0: ap.error("--workers must be positive")
    tests=[(g,l) for g,degs in groups.items() if args.base in (g,None) for l in degs]
    for ell in sorted({l for g,l in tests}):
        run("low.py" if ell==62 else "mapcheck.py",ell,ell)
    for g,ell in tests:
        print("checking base",g,"degree",ell,flush=True)
        run("normcalc.py",ell,g)
        if args.workers==1: run("row.py",ell,g)
        else: run("batch.py",ell,g,[str(args.workers)])
    print("Completed",len(tests),"degree and grid pairs")
