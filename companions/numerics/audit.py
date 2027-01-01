"""Record audit, Python standard library only. Does not recompute all grid rows."""
from pathlib import Path
from decimal import Decimal as D, getcontext
import csv,re,math,statistics,hashlib,sys
from collections import Counter
if not __debug__: raise SystemExit('Run with assertions enabled')
getcontext().prec=55
root=Path(__file__).resolve().parent
def read(f):return (root/f).read_text()
def rows(fn):
    with (root/'tables'/(fn+'.csv')).open() as f:return list(csv.DictReader(f))
tex=read('fibonacci_numerics.tex')
def check_tex(fields):
    line=' & '.join(map(str,fields))+r'\\'
    assert tex.count(line)==1,line
def close(a,b):
    assert math.isclose(float(a),float(b),abs_tol=3e-14,rel_tol=1e-13),(a,b)
checks=rows('fibonacci_degree_checks')
degs=rows('degrees')
summ={int(r['ell']):r for r in rows('fibonacci_degree_summary')}
exact={int(r['ell']):r for r in rows('interval-bounds')}
labels={'propagation':'A','returns':'B','common':'C','weighted':'D','drift_v3':'E'}
threshold={'A':'.98','B':'.9999','C':'.99995','D':'.999'}
ns=set(range(4,83,2))|{126,128}
assert len(checks)==47 and set(int(r['ell']) for r in checks)==ns and len(ns)==42
assert set(summ)==ns|{256,512} and set(exact)=={32,64,128}
spot=read('replay/spot.log')
assert spot.count('CHECKED ')==47 and 'COMPLETE 47' in spot
seen=set()
for r in checks:
    n=int(r['ell']);f=r['source'];t=labels[f];tag=t;g=n
    if t=='A':
        log=read(f'propagation/{n}/row.log')
        assert f'MAP PASS {n}' in read(f'propagation/{n}/map.log')
    elif t=='B':
        log=read('returns/verified.log').split(f'MAP PASS {n}\n')[1].split('Degree ')[0]
    elif t=='C':
        g=int(re.search(r'row(\d+)_',r['log'])[1])
        tag='C$_{'+str(g)+'}$';log=read('common/'+r['log'])
        assert f'MAP PASS {n}' in read(f'common/logs/map{n}.log')
        assert f'MARGIN PASS {g} {n}' in read(f'common/logs/margin{g}_{n}.log')
    elif t=='D':
        d=next((root/'weighted').glob('d*/'+str(n)))
        log=read(d/'checked.log');assert f'MAP PASS {n}' in read(d/'map.log')
    else:
        log=read('drift_v3/logs/'+('ab32.log' if n==32 else 'high160.log'))
        assert 'SCALAR PASS' in log and 'MAP PASS' in log
        assert exact[n]['max_display']==r['max_ratio_display'] and exact[n]['cells']==r['cells']
    assert (tag,n) not in seen;seen.add((tag,n))
    assert r['theta']=='3.2/'+str(n)
    assert f"CHECKED {f} {g} {n} {r['cells']} {r['terms']} " in spot
    patt="FULL PASS "+r['cells']+" (?:terms )?"+r['terms']+r" \("+re.escape(r['max_ratio_display'])+","
    assert re.search(patt,log),(tag,n)
    if (tag,n) in [('A',4),('E',32)]:assert re.search(patt,read('replay/'+('quartic.log' if n==4 else 'new32.log')))
    q=D(r['q']);assert D(r['max_ratio_display'])<q==D(threshold[t] if t!='E' else exact[n]['q'])
    # The displayed ratio is descriptive. q is the checker's threshold.
    b={'A':-D('.0063')*n,'B':-D(n)/32000,'C':-D(n)/64000,'D':-D(n)/3200}
    cap=b[t] if t!='E' else D(exact[n]['d_upper'])
    assert q.ln()*n/D('3.2')<cap<0
    check_tex([n,tag,r['cells'],r['terms'],format(float(r['max_ratio_display']),'.9f'),r['q']])
for n in ns:
    candidates=[r for r in checks if int(r['ell'])==n]
    assert D(summ[n]['winning_q'])==min(D(r['q']) for r in candidates)
    best=exact[n]['d_upper'] if n in exact else ('-0.0063*ell' if n<=32 else '-ell/32000' if n<=62 else '-ell/64000' if n<=72 or n==126 else '-ell/3200')
    assert summ[n]['d_strict_upper_from_interval_test']==best
for n,N,c in [(32,92,'.971'),(32,100,'.436'),(32,120,'.059'),(32,150,'.003'),(64,250,'.87'),(128,630,'.87')]:
    assert D(exact[n]['C_R'])*(-D('3.2')*N/n).exp()<D(c)
print('47 grid records at 42 degrees, all rational thresholds, 6 depth examples and TeX rows agree.')
pref=read('replay/prefix.log')
assert 'COMPLETE 30' in pref and [int(r['degree']) for r in degs]==list(range(6,65,2))
for r in degs:
    n=int(r['degree']);m=int(r['depth_m']);err=r['error_ball']
    key=f"RETURN_TAIL {n} {m} [{r['D1_ball']}] [{err}]"
    assert key in pref and key in read('prefix/recheck.log') and f'VERIFIED {n}\n' in pref
    assert f'PASS {n} ' in pref and int(r['last_p_index'])==2*m and m<=16
    assert int(summ[n]['finite_comparison_depth_m'])==m
    v,h=map(D,err.split(' +/- '));assert v+h<D('.009')
    cap=(v+h).quantize(D('.000001'),rounding='ROUND_CEILING')
    beta=['.69','.75','.81','.83','.87','.89','.865','.875','.89','.89','.895','.90','.90','.90'][n//2-3] if n<34 else '.91'
    k='.87' if n<=16 else '.85' if n<=24 else '.84' if n<=32 else '.81' if n<=54 else '.795'
    check_tex([n,beta,k,r['visits_p'],r['matrix_dimension'],r['Taylor_cutoff'],int(r['grid_radial']) or '---',format(D(r['theta']),'.2f'),m,cap])
print('30 full matrix replays, disk tail bounds and TeX rows agree.')
assert 'Reference and regenerated integer matrices match byte for byte.' in read('replay/auxiliary.log')
assert 'Exact positive definiteness checked in reverse order' in read('replay/auxiliary.log')
assert '8.1532905756' in read('replay/auxiliary.log')
assert D('8.221')-D('.061')-D('.006612')-D('.000099')==D('8.153289')
assert D('8.33e-9')+D('.00008474')+D('.95')*D('.00001300')+D('.00000102')<D('.000099')
depth=read('replay/depth.log')
assert re.findall(r'necessary n >= (\d+)',depth)==['10','23','54','120','270']
assert '5905 rows.' in depth and '22 selected jobs' in depth
assert -D('0.25')*(D(2128573712302080)/2160534643703221).ln()>D('.00372589')
print('Auxiliary matrix ledger, depth floors and archived support-row checks agree.')
histbase='drift_v3/verification/samples/'
total=0
for r in rows('orbit-results'):
    n=int(r['ell']);steps=80000 if n<256 else 160000
    hist=Counter();batches=[];parts=[0]*4
    for tag in 'ab':
        vals=[]
        for line in read(histbase+tag+str(n)+'.txt').splitlines():
            items=line.split();q=list(map(int,items[:4]))
            h=dict(tuple(map(int,p.split(':'))) for p in items[4:])
            assert len(h)==len(items)-4 and all(k>=0 and v>0 for k,v in h.items())
            assert sum(h.values())==steps and sum((k-2)*v for k,v in h.items())==sum(q)
            hist.update(h);vals.append(sum(q)/steps);parts=[i+j for i,j in zip(parts,q)]
        assert len(vals)==300
        close(statistics.mean(vals),r['drift_'+tag]);batches.append(vals)
    a,b=batches;d=statistics.mean(a+b);se=statistics.stdev(a+b)/math.sqrt(600)
    count=sum(hist.values());total+=count
    assert count==int(r['blocks'])==600*steps and int(r['orbits'])==600 and max(hist)==int(r['max_r'])
    gain=sum((j-2)*v for j,v in hist.items() if j>2)/count;loss=(2*hist[0]+hist[1])/count
    prob=sum(v for j,v in hist.items() if j>2)/count
    close(d,gain-loss)
    for field,value in dict(drift=d,orbit_se=se,ln_ell_drift=d*math.log(n),ln_ell_se=se*math.log(n),mean_r=2+d,positive_part=gain,loss=loss,prob_r0=hist[0]/count,prob_r1=hist[1]/count,prob_r_gt2=prob,mean_r_minus_2_if_r_gt2=gain/prob).items():
        close(value,r[field])
    for i,x in enumerate(parts):close(4*x/count,r['quarter'+str(i+1)])
    for s,f in [('sample_drift','drift'),('sample_orbit_se','orbit_se'),('sample_log_ell_times_drift','ln_ell_drift'),('sample_returns','blocks')]:close(summ[n][s],r[f])
    if n in [256,512]:assert not summ[n]['winning_q'] and not summ[n]['d_strict_upper_from_interval_test']
    for k in [16,32,64,128,256,512]:
        events=sum(v for j,v in hist.items() if j>=k);net=sum((j-2)*v for j,v in hist.items() if j>=k)
        assert f'r >= {k} count {events} net {net} ' in read('replay/tails.log')
        if n==512:assert re.search(rf'^{k}\s*&\s*{events}\s*&\s*{net}\s*&',tex,re.M)
    for head,fields in [([n,count//1000000],['drift','orbit_se','ln_ell_drift','ln_ell_se']),([n],['prob_r_gt2','mean_r_minus_2_if_r_gt2','positive_part','loss','max_r']),([n],['drift_a','drift_b'])]:
        key=' & '.join(map(str,head))+' & '
        lines=[l for l in tex.splitlines() if l.startswith(key)]
        def match(line):
            try: return all(abs(float(x)-float(r[f]))<=0.500001*10**(-len(x.split('.')[-1])) if '.' in x else float(x)==float(r[f]) for x,f in zip(line[len(key):].strip('\\').split(' & '),fields))
            except ValueError:return False
        assert any(match(line) for line in lines),(head,fields)
assert total==336000000
assert '500 blocks 40000000 sum r 36061680' in read('replay/legacy.log')
for rec in ['218156 -116895','79877 239931']:assert rec in read('replay/dimensions.log')
print('3,000 orbit records, 336,000,000 returns, 30 tail counts, older histograms and exit summaries agree.')
print('Record audit complete. Full row validation requires the separate exhaustive commands.')

