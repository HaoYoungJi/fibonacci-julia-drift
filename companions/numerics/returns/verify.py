from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os, subprocess,sys
base=Path(__file__).resolve().parent
def run(deg):
    for label,script in [('map','mapcheck.py'),('group','grouped.py'),('bounds','bounds.py')]:
        path=base/str(deg)/(label+'.log')
        with path.open('w') as fp:
            subprocess.run([sys.executable,'-B',script],stdout=fp,stderr=subprocess.STDOUT,env=dict(os.environ,DEG=str(deg),DRIFT32_BITS='112'),cwd=base,check=True)
        print(deg,path.read_text().splitlines()[-1],flush=True)
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 4) as pool:
    list(pool.map(run,map(int,sys.argv[2:]) if len(sys.argv)>2 else range(34,64,2)))
