"""Independent proof checker. No binary64 evaluations of the branches.
Run only after checking the analytic lemma in mapcheck.py. python-flint 0.6.0.
"""
from analytic import *
x=center(n0)
n=n0
from flint import acb_poly
from multiprocessing import get_context
import sys, os
if not __debug__:raise RuntimeError('Enable assertions')
G=int(os.environ['BASE'])
M,FAR,src,ls={64:(48,8,'w64x66m48.txt',[62,64,66]),68:(56,8,'w68x72m56.txt',[66,68,70,72]),128:(108,12,'w128x126m108.txt',[126,128])}[G]
assert L in ls
cent=[B(v).mid() for v in (root/str(G)/f"center{200 if G<=72 else 300}.txt").read_text().split()[:2]]

ctx.prec=int(os.environ.get("DRIFT32_BITS","96"))
assert 96<=ctx.prec<=384
rho=x[0]+B(0,'1e-40')
s=x[1]+B(0,'1e-40')
h=l0
Q=B('.99995')
theta=B('3.2')/L
baseR,baseS=[q+B(0,'1e-40') for q in cent]
scale=rho/baseR
def to_base(t):return baseS+(t-s)/scale
J=L
k0=150 if L<=72 else 210
rr0='.735' if L<=66 else '.75' if L<=72 else '.81'

eps0=B('1e-40')

# derive the polynomial anew from the center; use the same error allowances
# for the *exact* center coefficients, not importing any fitted floats.
co=[B(1)]+[x[i+1]/R**i for i in range(1,k0+1)]
def prepare():
    r=B(rr0); k=k0+1; a=r/B('.98')
    er=eps0*max(B(1),r/R)**k0+65*a**k/(1-a)
    ed=eps0*k0*max(B(1),r/R)**k0/r+65/r*a**k*(k/(1-a)+a/(1-a)**2)
    edd=eps0*k0**2*max(B(1),r/R)**k0/r**2+65/r**2*a**k*(k*k/(1-a)+(2*k+1)*a/(1-a)**2+2*a*a/(1-a)**3)
    assert er<B('1e-12') and ed<B('1e-11') and edd<B('1e-7'),(L,er,ed,edd)
    for r,m in [('.3','5.5'),('.45','8'),('.6','14'),('.7','23'),('.75','31'),('.81','55')]:
        r=min(B(r),B(rr0))
        assert sum(i*(i-1)*abs(co[i])*r**(i-2) for i in range(2,k))+edd<B(m),(L,r)
    result=[]
    for r,t in [('.12',16),('.2',20),('.3',26),('.45',38),('.6',60),('.7',81),('.75',106),('.81',149)]:
        r=min(B(r),B(rr0))
        assert er+sum(abs(co[i])*r**i for i in range(t+1,k))<B('2e-10'),(L,r,t)
        assert ed+sum(i*abs(co[i])*r**(i-1) for i in range(t+1,k))<B('2e-10'),(L,r,t)
        P=acb_poly(co[:t+1]);result.append((r,P,P.derivative()))
    return result
polys=prepare()
zeta=[C(B(2*k)/L).exp_pi_i() for k in range(L)]
fac=[((-s-(j-1)*rho)/L).exp() for j in range(J)]
weights=[(B(j-2)*theta).exp() for j in range(J)]
# The grid tree is reconstructed from integer labels, independently of the search.
data={}; ancestors=set()
for row in (root/src).read_text().splitlines():
    i,j,l,p,u=map(int,row.split())
    assert 0<=l<=7 and p in (0,1) and j>=0 and u>0
    addr=(i,j,l,p)
    assert addr not in data
    data[addr]=B(u)
    while l:
        i//=2;j//=2;l-=1
        ancestors.add((i,j,l,p))
assert not data.keys() & ancestors
assert len(data)>0
assert all((y+1)<3*(M<<l) for i,y,l,p in data if p==1)
assert all(y<(B.pi()*(M<<l)) for i,y,l,p in data)

mult=2**32
def index(u):
    # u is an exact lower/upper endpoint. This rounds the image *out*
    # to subgrid tiles of width 1/(M*mult); no floating-point indexing.
    return int((u*(M*mult)).lower().floor().unique_fmpz())
def high(u):
    return int((u*(M*mult)).upper().floor().unique_fmpz())
pimax=high(B.pi())
def locate(xmin,xmax,ymin,ymax,p):
    assert xmin<=xmax and ymin<=ymax
    def walk(i,j,l,d):
        key=(i,j,l,p)
        if key in data:return data[key]
        assert key in ancestors,('uncovered',key,(xmin,xmax,ymin,ymax),p)
        b=d//2
        return max(walk(i1,j1,l+1,b)
            for i1 in range(max(2*i,xmin//b),min(2*i+1,xmax//b)+1)
            for j1 in range(max(2*j,ymin//b),min(2*j+1,ymax//b)+1))
    return max(walk(i,j,0,mult)
        for i in range(xmin//mult,xmax//mult+1)
        for j in range(ymin//mult,ymax//mult+1))
def large_j():
    t=((B('1.95' if L==4 else '1.65')-s-(J-1)*rho)/L).exp()
    assert t<B('.033') and t>0 and 0<h<B('.95')
    # Use the positive real parts of both square roots.
    w=h*(1+h)*t/(4*(1-h*t))
    assert w<B('.013')
    dphi=(1+w*w)*h*(1+h)/(4*(1-h*t)*(1-h*h*t))
    dc=sum(i*abs(co[i])*w**(i-1) for i in range(1,k0+1))+B('1e-11')
    assert dc*w<1
    D=dphi*dc/(1-dc*w)
    assert D*t<B('.04')
    cost=D**2*t**2*(theta*(J-2)).exp()/(L*(1-(theta-rho*2/L).exp()))
    b=B('.04')
    print('tail',cost.str(10),to_base(-b),to_base(b),flush=True)
    factor=locate(index(to_base(-b)),high(to_base(b)),0,high(b),1)
    return cost*factor
tail=large_j()
eps=B('2e-10')
rr=[B(1)/((M<<l)*B(2).sqrt()) for l in range(8)]
vr=[(r/L).expm1() for r in rr]
H=h*(1+h)
rsmall=B('.65');r30=B('.30');r45=B('.45');r65=B(rr0);r6=B('.6');r7=B('.7');r75=B('.75')
d2small=B("5.5")

def classify(j,k):
    a=min(k,L-k,abs(k-L//2))
    if (j<=4 and a<=3) or (j<=10 and a<=1):return 0
    return 1
sets=[[] for _ in range(2)]
for j in range(J):
    for typ in range(2):
        ks=[k for k in range(L) if classify(j,k)==typ]
        if ks:sets[typ].append((j,ks))
assert classify(1,0)==0
sizes=[sum(len(v) for j,v in sets[i]) for i in range(2)]
assert sum(sizes)==L*J
def chunk(i,j,l,p,box,typ):
    den=(M<<l)
    rr={l:B(box)*max(scale.upper(),B(1))/(den*B(2).sqrt())}
    vr={l:(rr[l]/L).expm1()}
    z=C(2*i+box,2*j+box)/(2*(M<<l))
    z=C(s+scale*(z.real-baseS),z.imag)
    assert z.real+rr[l]<B('1.95' if L==4 else '1.65')
    base=(z/L).exp()
    cost=B(0)
    count=0
    for m,items in sets[typ]:
        b=base*fac[m]
        dt=abs(b)*vr[l]
        sub=B(0)
        for k in items:
            if p and m==1 and k==0:continue
            t=b*zeta[k]
            a=1+h*t; f=1-h*h*t
            assert a.real>h*dt and f.real>h*h*dt
            u=a.sqrt(); v=f.sqrt()
            w=(u-v)/(u+v)
            W=abs(w)
            # first use |phi|<1 on the full disk of t, then sharpen.
            factor=H/(4*(abs(a)-h*dt)*(abs(f)-h*h*dt))
            d0=2*factor*dt
            dw=(abs(1-w*w)+d0*(2*W+d0))*factor*dt
            assert W+dw<r65
            d2=d2small if W+dw<r30 else (8 if W+dw<r45 else 14 if W+dw<r6 else 23 if W+dw<r7 else 31 if W+dw<r75 else 55)
            for bound,P,D in polys:
                if W<bound:break
            g=P(w); G=abs(g); deriv=abs(D(w))+eps
            lower=G-eps-dw*(deriv+d2*dw/2)
            assert lower>0
            dlog=(deriv+d2*dw)*(abs(1-w*w)+dw*(2*W+dw))*factor*(abs(b)+dt)/(L*lower)
            # folded angle, distance to 2*pi*Z, is 1-Lipschitz across the cut.
            v0=g.log()
            rad=rr[l]*dlog+eps/(G-eps)
            X=v0.real;Y=abs(v0.imag)
            u0=locate(index(to_base(X-rad).lower()),high(to_base(X+rad).upper()),
                 max(0,index((Y-rad).lower())),min(pimax,high((Y+rad).upper())),int(m>=2))
            sub+=dlog*dlog*u0
            count+=1
        cost+=weights[m]*sub

    assert count==sizes[typ]-p
    return cost
assert M%FAR==0 and sizes[0]==106
from functools import lru_cache
@lru_cache(None)
def common(i,j):
    return chunk(i,j,0,0,M//FAR,1)
def verify(addr):
    i,j,l,p=addr
    width=(M//FAR)<<l
    X=i//width; Y=j//width
    assert X*width<=i<i+1<=(X+1)*width and Y*width<=j<j+1<=(Y+1)*width
    cost=tail+chunk(i,j,l,p,1,0)+common(X*(M//FAR),Y*(M//FAR))
    assert cost<Q*data[addr],(addr,cost/data[addr])
    return 1,float((cost/data[addr]).upper()),addr

if __name__=='__main__':
    from collections import Counter
    c=Counter()
    best=(-1,None)
    print('degree',L,'prec',ctx.prec,'cells',len(data),'classes',sizes,flush=True)
    for n,ad in enumerate(sorted(data,key=lambda v:(v[1]//(8<<v[2]),v[0]//(8<<v[2]),v)),1):
        r,v,a=verify(ad)
        c[r]+=1
        best=max(best,(v,a))
        if n%1000==0:print(n,c,best,common.cache_info(),flush=True)
    assert n==len(data)
    print('FULL PASS',n,n*J*L-sum(p for i,j,l,p in data),best,c,flush=True)
