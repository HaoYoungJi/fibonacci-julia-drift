"""Run selected unmodified v1.0.0 jobs in a fresh verified extraction.
Use CPython 3.12, numpy 2.3.5, mpmath 1.3.0. macOS needs x86_64 execution
for the independent accumulator. No claim of full release replay."""
from pathlib import Path
import subprocess as sp
import sys,os,time,json,hashlib,platform
from datetime import datetime,timezone
p=Path(sys.argv[1]).resolve()
logs=Path(sys.argv[2]).resolve()
logs.mkdir(parents=True,exist_ok=True)
if not __debug__ or os.getenv('PYTHONOPTIMIZE'): raise RuntimeError("enable assertions")
os.environ['PYTHONDONTWRITEBYTECODE']='1'
sys.path.insert(0,str(p))
import reproduce as driver
assert driver.P==p
def job(label,cwd,args):
    started=time.monotonic()
    print('start',label,flush=True)
    with (logs/(label+'.log')).open('w') as f:
        r=sp.run(args,cwd=cwd,stdout=f,stderr=sp.STDOUT)
    info=dict(time_utc=datetime.now(timezone.utc).isoformat(),status=r.returncode,
          seconds=round(time.monotonic()-started,2),job=label,
          cmd=[a.replace(str(p),'.').replace(sys.executable,'python3') for a in args],
          cwd=str(cwd.relative_to(p)))
    print(info,flush=True)
    with (logs/'phases.jsonl').open('a') as f:f.write(json.dumps(info)+'\n')
    if r.returncode:raise RuntimeError(label)
for ph in sys.argv[3:]:
    if ph=='ikernel':
        ks=driver.jobs('kernel')
        for i in range(2,6):
            cwd,cmd=ks[i]
            if i==3 and platform.system()=='Darwin':
                cmd=['clang++','-arch','x86_64']+cmd[1:]
            if i==4 and platform.system()=='Darwin':
                cmd=['arch','-x86_64']+cmd
            job('ikernel'+str(i),cwd,cmd)
    else:
        assert ph in ['integrity','local','accounting','geometry']
        for i,(cwd,cmd) in enumerate(driver.jobs(ph)):job(ph+str(i),cwd,cmd)
