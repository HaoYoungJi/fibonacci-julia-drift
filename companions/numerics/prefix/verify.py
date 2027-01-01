"""Run a fresh isolated check for each degree, complete with the analytic validation."""
import argparse, os, subprocess, sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
if not __debug__:
    raise RuntimeError("Assertions are mandatory")
def run(degree):
    here=Path(__file__).resolve().parent
    grid=344 if degree<=32 else 288 if degree<=52 else 420 if degree<=56 else 544
    env=dict(os.environ,DEG=str(degree),GRID=str(grid),PYTHONDONTWRITEBYTECODE='1')
    outputs=[]
    for unit in ['validate.py', 'main.py' if degree<=16 else 'forms.py', 'residual.py']:
        task=subprocess.run([sys.executable,'-B',str(here/unit)],cwd=here,env=env,
                            stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        outputs.append(task.stdout)
        if task.returncode:raise RuntimeError(f'Failed at {degree}, {unit}\n'+task.stdout)
    return f'CHECK {degree}\n'+''.join(outputs)+f'VERIFIED {degree}\n'
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('degrees',nargs='*',type=int)
    p.add_argument('--jobs',default=1,type=int)
    args=p.parse_args()
    degrees=args.degrees or list(range(6,65,2))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for line in pool.map(run, degrees):print(line,flush=True)
    print('COMPLETE',len(degrees))
