"""Replay all analytic enclosures, entire grid input, large-j bounds,
scalar checks and ONE designated row per certificate. No interpolation."""
from pathlib import Path
import sys,os,csv,re,subprocess,ast
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent
if not __debug__ or os.environ.get('PYTHONOPTIMIZE'): raise SystemExit('Enable assertions')
def run(r):
    n=int(r['ell']);s=r['source']; d=root/s;g=n
    check='mapcheck.py';scalar='';mod=''; bits=112
    if s=='propagation':
        log=(d/str(n)/'row.log').read_text(); scalar='constants.py';mod='rows';bits=144
    elif s=='returns':
        log=(d/'verified.log').read_text().split('MAP PASS '+str(n)+'\n')[1].split('Degree ')[0]
        scalar='bounds.py';mod='grouped'
    elif s=='common':
        g=int(re.search(r'row(\d+)_',r['log'])[1])
        log=(d/r['log']).read_text(); scalar='normcalc.py';mod='row'
        if n==62:check='low.py'
    elif s=='weighted':
        d=next(d.glob('d*/'+str(n))).parent;log=(d/str(n)/'checked.log').read_text();mod='verifyrows'
    else:
        assert s=='drift_v3'
        log=(d/'logs'/('ab32.log' if n==32 else 'high160.log')).read_text()
        if n==32:
            d=d/'verification/ab32/base';scalar='../excursions.py';mod='verifycells';bits=144;check='checkmap.py'
        else:
            d=d/'verification/high/code';scalar='scalars.py';mod='rows' if n==64 else 'groupcheck';bits=160
    line=next(x for x in log.splitlines() if x.startswith('FULL PASS '+r['cells']+' ') and r['max_ratio_display'] in x)
    mat=re.fullmatch(r'FULL PASS (\d+) (?:terms )?(\d+) \(([0-9.]+), (\([-\d, ]+\))\).*',line)
    assert list(mat.groups()[:3])==[r[i] for i in ['cells','terms','max_ratio_display']]
    addr=ast.literal_eval(mat[4])
    env=dict(os.environ,DEG=str(n),BASE=str(g),DRIFT32_BITS=str(bits))
    def call(*args):
        p=subprocess.run([sys.executable,'-B',*args],cwd=d,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        if p.returncode:raise RuntimeError((s,n,p.stdout[-1200:]))
        return p.stdout
    report=call(check)
    assert 'MAP PASS' in report
    if scalar:report+=call(scalar)
    report+=call('-c',f"""
from {mod} import *
n={n}; ad={addr}
assert ad in data and len(data)=={r['cells']}
assert abs(Q-B('{r['q']}')) < B('1e-22')
N=len(data); c=sum(a[3] for a in data)
if '{mod}'=='groupcheck':
    cells=set((i*FAR//(M<<l),j*FAR//(M<<l)) for i,j,l,p in data)
    count=len(cells)*(n*n-106)+106*N-c
    i,j,l,p=ad
    test=verifygroup(((i*FAR//(M<<l),j*FAR//(M<<l)),[ad]))[1][0]
else:
    count=n*(n+6 if '{s}' in ('propagation','returns') else n)*N-c
    test=verify(ad)[1]
assert count=={r['terms']}
assert abs(test-{r['max_ratio_display']})<1e-11, (test,ad)
th=B('3.2')/n
assert (-2*rho/n+th).exp()<1
b={{32:'-.2326',64:'-.10025',128:'-.04002'}}.get(n) if '{s}'=='drift_v3' else None
cap=B(b) if b else (-B('.0063')*n if n<=32 else -B(n)/dict(returns=32000,common=64000,weighted=3200)['{s}'])
assert Q.log()/th < cap
print('CHECKED', '{s}', {g}, n, N, count, ad, test, 'bound',cap.str(9))
""")
    return report
if __name__=='__main__':
    with (root/'tables/fibonacci_degree_checks.csv').open() as f:rows=list(csv.DictReader(f))
    assert len(rows)==47
    with ThreadPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 1) as pool:
        for result in pool.map(run,rows):print(result,flush=True)
    print('COMPLETE',len(rows))

