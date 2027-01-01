"""Recompute all numerical estimates from per-orbit counts without running the orbit code."""
import numpy as np, csv
from pathlib import Path
D=Path(__file__).resolve().parent
with (D/'results.csv').open('w',newline='') as summary:
 writer=csv.writer(summary)
 writer.writerow('ell,orbits,blocks,drift,orbit_se,ln_ell_drift,ln_ell_se,mean_r,drift_a,drift_b,max_r,prob_r0,prob_r1,prob_r_gt2,mean_r_minus_2_if_r_gt2,positive_part,loss,quarter1,quarter2,quarter3,quarter4'.split(','))
 for l in [32,64,128,256,512]:
    num=80000 if l<256 else 160000
    hist=np.zeros(8192,dtype=np.int64)
    runs=[];parts=[]
    for tag in 'ab':
        rows=(D/f'{tag}{l}.txt').read_text().strip().splitlines()
        assert len(rows)==300
        vals=[]
        for row in rows:
            f=row.split();q=list(map(int,f[:4]));counts=dict(tuple(map(int,i.split(':'))) for i in f[4:])
            assert len(counts)==len(f)-4 and sum(counts.values())==num
            assert sum((j-2)*n for j,n in counts.items())==sum(q)
            for j,n in counts.items():hist[j]+=n
            vals.append(sum(q)/num);parts.append(q)
        runs.append(vals)
    a,b=np.array(runs);data=np.array(runs).ravel()
    n=len(data);d=data.mean();se=data.std(ddof=1)/n**.5
    f=hist/hist.sum();r=np.arange(len(f));loss=f[0]*2+f[1];gain=np.dot(r[3:]-2,f[3:]);p=f[3:].sum()
    assert hist.sum()==num*n and abs(gain-loss-d)<1e-12
    quarters=np.array(parts).mean(axis=0)*4/num
    zn=(a.mean()-b.mean())/(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))**.5
    print(l,'d %.8f SE %.8f scaled %.7f SE %.7f'%(d,se,d*np.log(l),se*np.log(l)),'trials diff in SE %.3f'%zn, 'init means',data[::2].mean(),data[1::2].mean())
    print('  gain %.6f - loss %.6f P+ %.6f cond %.5f'%(gain,loss,p,gain/p),'quarters',quarters)
    writer.writerow([l,n,n*num,d,se,np.log(l)*d,np.log(l)*se,2+d,a.mean(),b.mean(),np.flatnonzero(hist)[-1],f[0],f[1],p,gain/p,gain,loss,*quarters])
