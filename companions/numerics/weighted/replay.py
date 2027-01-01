"""Replay the interval checks included with the research note."""
import argparse
import os
import subprocess
import sys
from pathlib import Path
base=Path(__file__).resolve().parent
cases={74:('d74',78398),76:('d76',101849),78:('d78_82',102194),
       80:('d78_82',102764),82:('d78_82',103104)}
def run(path,env,expected):
    print('Checking',path.relative_to(base),flush=True)
    proc=subprocess.Popen([sys.executable,'-B','-u',path.name],cwd=path.parent,
                          env=env,stdout=subprocess.PIPE,text=True)
    found=False
    for line in proc.stdout:
        print(line,end='',flush=True)
        if line.startswith(expected): found=True
    if proc.wait() or not found:
        raise SystemExit('Missing success record for '+str(path))
def main():
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE') not in ('','0',None):
        raise SystemExit('Run with assertions enabled')
    parser=argparse.ArgumentParser()
    parser.add_argument("targets",nargs="*",help="kernel, high or any of 74 76 78 80 82. Default runs all.")
    targets=parser.parse_args().targets or ['kernel','high']+list(map(str,cases))
    for target in targets:
        env=os.environ.copy()
        if target=='kernel':
            run(base/'kernel_bounds.py',env,'Threshold conversion passed')
        elif target=='high':
            run(base/'high'/'run_review.py',env,'PASS. Finite certificate checked.')
        elif target in set(map(str,cases)):
            d=int(target)
            name,n=cases[d]
            env.update(DEG=target,DRIFT32_BITS='112')
            run(base/name/'mapcheck.py',env,'MAP PASS '+target)
            run(base/name/'verifyrows.py',env,f'FULL PASS {n} ')
        else:
            parser.error('Unknown target '+target)
    print('All requested checks passed.')
if __name__=='__main__':main()
