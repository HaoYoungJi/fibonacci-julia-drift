"""Recount orbit histograms and check the printed tables against the saved logs.
Run from the root of the archive. This is a consistency check, not a proof checker.
"""
import csv, math, statistics as st, json, sys, re
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q
from flint import arb as B, ctx
if not __debug__: raise RuntimeError('Python assertions must be on')
ctx.prec=192
V=Path('verification')
tex=Path('fibonacci_drift.tex').read_text()
logs=Path(sys.argv[sys.argv.index('--logdir')+1]) if '--logdir' in sys.argv else Path('logs')
def log(name):
    base=Path('logs') if name in ('initial','interpolation') else logs
    return (base/(name+'.log')).read_text()
def table(name):
    a=tex.split(r'\tabtitle{tab:'+name+'}')[1].split(r'\midrule',1)[1].split(r'\bottomrule',1)[0]
    clean=lambda c:c.strip().replace('$','').replace(r'\,','').replace(r'\%','').replace(' ','')
    return [[clean(c) for c in r.split('&')] for r in a.split(r'\\') if r.strip()]
def check(name,i,values):
    row=table(name)[i]
    assert len(row)==len(values),(name,i,row)
    for j,(v,t) in enumerate(zip(values,row)):
        if isinstance(v,str):
            assert v==t,(name,i,j,v,t)
        elif isinstance(v,int):
            assert str(v)==t,(name,i,j,v,t)
        else:
            assert abs(float(t)-v)<=.500001*10**(-len(t.split('.')[-1])),(name,i,j,v,t)
def match(pattern,s):
    x=re.search(pattern,s,re.M)
    assert x,pattern
    return x.groups()
def ball(s):
    a,b=s.split(' +/- ')
    return B(a)+B(0,b)
def measure(s,name):
    return ball(match('^'+re.escape(name)+r' \[([^]]+)\]',s)[0])
def frac(t):
    return Q(t.replace(r'\cdot10^{','e').replace('}',''))
def arb(t):
    x=frac(t)
    return B(x.numerator)/x.denominator
def logged(s,name):return match('^'+re.escape(name)+r' \[([^]]+)\]',s)[0]
out={'version':3,'time_unit':'return to S_B, displacement r-2','logarithm':'natural','fixed':{},'samples':{},'depth':{},'earlier':{}}
samples=V/'samples'
compare=list(csv.DictReader((samples/'results.csv').open()))
for i,l in enumerate([32,64,128,256,512]):
    hist=Counter(); qs=[0]*4; averages=[]; tail=[]; m=80000 if l<=128 else 160000
    for tag in 'ab':
        lines=(samples/(tag+str(l)+'.txt')).read_text().splitlines()
        assert len(lines)==300
        for line in lines:
            f=line.split(); q=list(map(int,f[:4]))
            counts=dict(tuple(map(int,x.split(':'))) for x in f[4:])
            assert len(counts)==len(f)-4 and min(counts)>=0 and min(counts.values())>=0
            assert sum(counts.values())==m and sum((j-2)*n for j,n in counts.items())==sum(q)
            hist.update(counts); qs=[x+y for x,y in zip(qs,q)]
            averages.append(sum(q)/m)
            tail.append(sum((j-2)*n for j,n in counts.items() if j>=64)/m)
    n=600*m; net=sum(qs); d=net/n; a,b=st.mean(averages[:300]),st.mean(averages[300:])
    gain=sum((j-2)*k for j,k in hist.items() if j>2); loss=2*hist[0]+hist[1]
    positive=sum(k for j,k in hist.items() if j>2)
    assert net==gain-loss and sum(hist.values())==n
    se=st.stdev(averages)/math.sqrt(600); lnd=d*math.log(l); lnse=se*math.log(l)
    vals=[l,600,n,d,se,lnd,lnse,2+d,a,b,max(hist),hist[0]/n,hist[1]/n,positive/n,gain/positive,gain/n,loss/n]+[4*v/n for v in qs]
    row=compare[i]
    assert len(row)==len(vals) and all(abs(float(x)-y)<2e-12 for x,y in zip(row.values(),vals))
    check('orbits',i,[l,n,d,se,lnd,lnse])
    check('gains',i,[l,positive/n,gain/positive,gain/n,loss/n,max(hist)])
    t=st.mean(tail); tse=st.stdev(tail)/math.sqrt(600)
    check('batches',i,[l,a,b,t,tse,t*n/gain*100])
    tails={}
    for k,cut in enumerate([16,32,64,128,256,512]):
        count=sum(r for j,r in hist.items() if j>=cut)
        offset=sum((j-2)*r for j,r in hist.items() if j>=cut)
        tails[str(cut)]=dict(count=count,net=offset,contribution=offset/n,remaining_mean=(net-offset)/(n-count))
        if l==512 and k:check('tail',k-1,[cut,count,offset/n,(net-offset)/(n-count)])
    out['samples'][str(l)]=dict(**dict(zip(row.keys(),vals)),net=net,gain_sum=gain,loss_sum=loss,orbit_range=[min(averages),max(averages)],tail64_se=tse,tail64_share=t*n/gain,tail64_A=st.mean(tail[:300]),tail64_B=st.mean(tail[300:]),tail64_balance=t-d,tails=tails)
assert tails['512']['net']==80013 and max(averages)<0
assert abs((t-d)-1.128803)<.0000005
print('A.4–A.7  3000 orbit histograms, 336000000 returns, quarter totals and CSV verified')
depth=log('depth')
for i,rec in enumerate(depth.split('\nell ')[1:]):
    l,M,low,n1,upper,n=table('depth')[i]
    assert rec.startswith(l+' R ') and abs(ball(match(r'R \[([^]]+)\]',rec)[0])-B(M))<B('1e-6')
    assert ball(match(r'gap \[([^]]+)\]',rec)[0])>0
    x,y=match(r'lower bound on a3/P \[([^]]+)\] balanced n >= (\d+)',rec)
    z,w,j=match(r'upper bound on gamma/P \[([^]]+)\] n-1 > \[([^]]+)\] necessary n >= (\d+)',rec)
    assert ball(x)>B(low) and ball(z)<B(upper) and y==n1 and j==n
    assert int(n)-2<ball(w)<int(n)-1
    out['depth'][l]=dict(M=M,a3_over_P_lower=x,gamma_over_P_upper=z,floor_argument=w,balanced_n_min=int(y),necessary_n_min=int(n))
assert len(out['depth'])==5 and 'Uniform rho < 6 check passed' in depth
quartic=log('quartic')
a,g,r=match(r'A3 upper (\S+) paper gamma (\S+) ratio (\S+)',quartic)
assert Q(a)/Q(g)==Q(r) and all(r'\frac{'+s.replace('/','}{')+'}' in tex for s in (a,g,r))
chi=-arb(r).log()/4
assert chi>B('0.00372589') and '5905 rows' in quartic and '22 selected jobs' in quartic
out['quartic']=dict(source='Zhang Proposition 12.1, partial replay only',A3_upper=a,gamma=g,theta=r,chi_lower=chi.str(18))
print('Table A.8 and subsection A.5  depth obstructions, quartic inputs and rate',chi.str(14))
high=log('high160')
parts=[log('ab32'),high.split('Checking 128 mapcheck')[0],high.split('Checking 128 mapcheck')[1]]
for i,l in enumerate([32,64,128]):
    s=parts[i]
    assert 'MAP PASS' in s and 'SCALAR PASS' in s and 'ALL NUMERICAL CHECKS PASSED'+('' if i==0 else ' FOR DEGREE '+str(l)) in s
    nc,nt,ratio=match(r'FULL PASS (\d+) (?:terms )?(\d+) \(([\d.]+),',s)
    a=table('excursions')[i]
    degree,th,q,ca,cb,cr,du=a
    assert int(degree)==l and float(ratio)<float(q) and arb(q).log()/arb(th)<arb(du)
    assert (th,q)==[('1/10','0.977'),('1/20','0.995'),('1/40','0.999')][i]
    assert measure(s,'A exponential prefactor upper')<arb(ca) and measure(s,'B lower')>arb(cb)
    assert measure(s,'ratio exponential prefactor upper')<arb(cr)
    x=table('area')[i]
    assert x[0]==degree and x[1:4]==[['.98','2.18','120'],['.99','3','750'],['.99','4.45','3900']][i]
    for key,t in zip(['H lower','H upper','excess upper','C'],x[4:]):
        if key=='H lower':assert measure(s,key)>arb(t)
        else:assert measure(s,key)<arb(t)
    assert arb(x[4])/arb(x[-1])>arb(x[6])
    mesh,k0,radius=[(24,100,'.65'),(40,150,'.735'),(108,210,'.81')][i]
    check('verified',i,[l,mesh,k0,radius,int(nc),int(nt),float(ratio),q.lstrip('0')])
    check('driftcaps',i,[l,th,q,du,th,str(2*Q(th))])
    count,skip,groups,terms=map(int,match('^'+degree+r' cells (\d+) max state-1 angle \S+ omissions (\d+) groups (\d+) terms (\d+)',log('cells')))
    assert count==int(nc) and terms==int(nt)
    assert terms==((l*l-106)*groups+106*count-skip if groups else l*l*count-skip)
    if l==32:
        assert 'FULL PASS '+nc+' '+nt+' ('+ratio in log('order32') and B('0.98').log()*10<B('-.202')
    else:
        trial=['try28','group72'][i-1]; trialmesh=['1/28','1/72'][i-1]
        r0=float(re.findall(r'max ([\d.]+) x ',(V/'high/logs'/(trial+'.log')).read_text())[-1])
        check('searches',i-1,[l,trialmesh,r0,'1/'+str(mesh),float(ratio)])
        pars=table('localinput')[i-1]
        assert pars==[['64','3.836142836471477580','.56','200','800','1200','1.094','.971'],['128','4.011024420196160456','.655','300','1650','2400','1.115','.990']][i-1]
        assert pars[1] in (V/'high/code/analytic.py').read_text()
        assert len((V/'high'/degree/('center'+pars[3]+'.txt')).read_text().splitlines())==int(pars[3])+2
    out['fixed'][degree]=dict(theta=th,q=q,C_A=int(ca),c_B=cb,C_R=int(cr),d_upper=du,log_q_over_theta=(arb(q).log()/arb(th)).str(18),cell_bits=[144,160,160][i],cells=count,terms=terms,groups=groups,omitted=skip,max_display=float(ratio),area_logs={k:logged(s,k) for k in ('C','H lower','H upper','excess upper','Y lower','B lower','A exponential prefactor upper','ratio exponential prefactor upper')},ratios={})
for row in table('ratios'):
    for l,n,cap in (row[:3],row[3:]):
        x=out['fixed'][l]; v=x['C_R']*(-arb(n)*arb(x['theta'])).exp()
        assert v<arb(cap)
        x['ratios'][n]=dict(printed_upper=cap,enclosure=v.str(16))
print('3–6, A.1, A.2 and A.9  row counts, extrema, scalars and excursion bounds verified')
f=log('functional')
assert all(k in f for k in ('positive leading minors 61','Reference and regenerated integer matrices match byte for byte.','scalar margins pass for degree exponent 1000000','PASS. Finite certificate checked.'))
assert all(k in log('inverse') for k in ('blocks 1876','Ternary subdivision count 2293','PASS.'))
errors=table('formerrors')
def texnum(s):
    return arb(s.replace(r'0.95\cdot','').replace(r'\cdot10^','e').replace('{','').replace('}',''))*(B('.95') if s.startswith(r'0.95\cdot') else 1)
bounds=[texnum(t[-1]) for t in errors]
items=[ball(match(p+r' \[([^]]+)\]',f)[0]) for p in ('analytic quadrature error','^G nodes 111012 .* truncation','^F nodes 25092 .* truncation','higher order tail error')]
items[2]*=B('.95')
assert all(0<x<b for x,b in zip(items,bounds))
assert sum(bounds[:-1])<B('.0000990000') and bounds[-1].overlaps(B('.000099'))
assert measure(f,'centralization error')<B('.006612')
assert Q('8.221')-Q('.061')-Q('.006612')-Q('.000099')==Q('8.153289')
assert measure(f,'lower bound')>B('8.153289')
e=1000000
assert 21000-Q(e,3)<-20001 and 30+12+2*40000-e<-600000 and 10000-e+1<-7
assert (1-B(10)**(-100))*(B('8.15')-120/B(10)**1000-B('.01'))>B('8.13')
limit=B('8.15')-2*B.pi(); upper=2*B.pi()+B('.01')-B('8.13')
assert limit>B('1.8668') and upper<B('-1.83')
assert all(x in tex for x in [r'10^{21000-e/3}<10^{-20001}',r'10^{30+12+2\cdot40000-e}<10^{-600000}',r'5\cdot10^{10000-e}<10^{-7}',r'8.153289>8.15',r'8.15-2\pi>1.8668',r'\Dr<2\pi+0.01-8.13<-1.83'])
out['high_degree']=dict(ell0='10^1000000',K='10^1000',functional_lower_enclosure=logged(f,'lower bound'),functional_rounded_lower='8.153289',matrix_error_upper='.006612',other_error_upper='.000099',limit_constant_lower=limit.str(18),retained_lower='8.13',scaled_drift_upper=upper.str(18),scale='d_ell divided by M_ell/c_ell',scope='Scalar consequences subject to the geometric and analytic estimates in the manuscript')
print('1–2, A.3  error budget, functional, exponent comparisons and sign margins verified')
early=out['earlier']
early['degree32_fit']=[]
for i,rec in enumerate(log('previous').split('files ')[1:]):
    nr,asc,net,d,se=match(r'blocks (\d+) sum r (\d+) net (-?\d+) drift (\S+)\nSE across trajectories (\S+)',rec)
    assert int(asc)-2*int(nr)==int(net)
    check('legacy',i,[[48,64,'Combined'][i],[512,2048,''][i],int(nr),int(asc),float(d),float(se)])
    early['degree32_fit'].append(dict(returns=int(nr),ascents=int(asc),d=float(d),se=float(se)))
assert len(early['degree32_fit'])==3 and '462  p=0.000011550  contribution=+0.000480850' in rec
early['interpolation']=[]
for i,rec in enumerate(log('interpolation').split('\nmesh ')[1:]):
    nodes=int(match(r' n (\d+) ',rec)[0])
    eig=float(match(r'^lead \d+ (\S+)',rec)[0]); d=float(match(r' drift (\S+)',rec)[0])
    check('interp',i,[nodes,[3,3,4][i],[60,80,96][i],eig,d])
    early['interpolation'].append(dict(nodes=nodes,leading=eig,displacement=d))
assert len(early['interpolation'])==3
early['finite_polynomial']={}
for i,(tag,law) in enumerate([('real_','Length'),('','Area')]):
    nr,ds,lo,up,left=map(int,match('^'+tag+r'traces9.txt (\d+) (-?\d+) \S+ lower upper undecided (\d+) (\d+) (\d+)',log('itineraries')))
    check('polynomial',i,[law,lo,up,left,str(ds)+'/'+str(nr)])
    assert lo+up+left==16000
    early['finite_polynomial'][law]=dict(lower=lo,upper=up,unresolved=left,net=ds,returns=nr)
early['initial']=log('initial').strip()
early['clock']=(V/'earlier/drift32/principal/group.log').read_text().splitlines()[0]
early['alternate_clock']=log('itineraries').splitlines()[:6]
assert '-0.695922' in early['initial'] and '0.00256266' in early['initial']
assert '-0.5934667271' in early['clock'] and '-1.096812' in early['clock']
assert all(x in log('itineraries') for x in ('4.5568652','-0.5945592','All histograms agree.'))
print('A.10–A.12  earlier degree-32 runs, interpolation and finite itineraries verified')
out['tables']={k:table(k) for k in re.findall(r'\\tabtitle\{tab:([^}]+)\}',tex)}
assert len(out['tables'])==18
file=Path('data/results.json')
if '--write' in sys.argv:
    file.parent.mkdir(exist_ok=True)
    file.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
else:
    def same(x,y):
        if isinstance(x,dict):return x.keys()==y.keys() and all(same(x[k],y[k]) for k in x)
        if isinstance(x,list):return len(x)==len(y) and all(same(a,b) for a,b in zip(x,y))
        if isinstance(x,float):return math.isclose(x,y,rel_tol=2e-13,abs_tol=2e-14)
        return x==y
    assert same(out,json.loads(file.read_text())), 'Differences from stored dataset. Compare the logs and the JSON before overwriting.'
    print('Saved data agree.')
print('PASS. Table and record checks only. Analytic statements require separate review.')
