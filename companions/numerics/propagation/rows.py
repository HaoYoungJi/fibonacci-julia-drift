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
M=18 if L==4 else 8+L//2
ctx.prec=int(os.environ.get("DRIFT32_BITS","96"))
assert 96<=ctx.prec<=384
rho=x[0]+B(0,'1e-40')
s=x[1]+B(0,'1e-40')
h=l0
Q=B('0.98')
theta=B('3.2')/L
J=L+6
k0=140
rr0='.36' if L==4 else '.45' if L<=8 else '.56' if L<=16 else '.65'
eps0=B('1e-40')

# derive the polynomial anew from the center; use the same error allowances
# for the *exact* center coefficients, not importing any fitted floats.
co=[B(1)]+[x[i+1]/R**i for i in range(1,k0+1)]
def prepare():
    r=B(rr0); k=k0+1; a=r/B('.98')
    er=eps0*max(B(1),r/R)**k0+65*a**k/(1-a)
    ed=eps0*k0*max(B(1),r/R)**k0/r+65/r*a**k*(k/(1-a)+a/(1-a)**2)
    edd=eps0*k0**2*max(B(1),r/R)**k0/r**2+65/r**2*a**k*(k*k/(1-a)+(2*k+1)*a/(1-a)**2+2*a*a/(1-a)**3)
    assert er<B('1e-12') and ed<B('1e-11') and edd<B('1e-7'),(er,ed,edd)
    for r,m in [('.3','9' if L==4 else '5.5'),('.45','16' if L==4 else '8'),('.6','30' if L==4 else '14'),('.65','40' if L==4 else '18')]:
        r=min(B(rr0),B(r))
        assert sum(i*(i-1)*abs(co[i])*B(r)**(i-2) for i in range(2,k))+edd<B(m),(r,L)
    result=[]
    for r,t in [('.12',16),('.2',20),('.3',26),('.45',38),('.55',50),('.65',72)]:
        r=min(B(rr0),B(r))
        assert er+sum(abs(co[i])*r**i for i in range(t+1,k))<B('2e-10')
        assert ed+sum(i*abs(co[i])*r**(i-1) for i in range(t+1,k))<B('2e-10')
        P=acb_poly(co[:t+1]);result.append((r,P,P.derivative()))
    return result
polys=prepare()
zeta=[C(B(2*k)/L).exp_pi_i() for k in range(L)]
fac=[((-s-(j-1)*rho)/L).exp() for j in range(J)]
weights=[(B(j-2)*theta).exp() for j in range(J)]
# The grid tree is reconstructed from integer labels, independently of the search.
data={}; ancestors=set()
for row in (here/f'candidate{M}.txt').read_text().splitlines():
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
    assert cost<B('.002' if L==4 else '.0066')
    b=B('.04')
    return B('.002' if L==4 else '.0066')*locate(index(-b),high(b),0,high(b),1)
tail=large_j()
eps=B('2e-10')
rr=[B(1)/((M<<l)*B(2).sqrt()) for l in range(8)]
vr=[(r/L).expm1() for r in rr]
H=h*(1+h)
r30=B('.30');r45=B('.45');r65=B(rr0);r6=B('.6');r7=B('.7');r75=B('.75')
d2small=B('9' if L==4 else '5.5')
def verify(addr):
    i,j,l,p=addr
    z=C(2*i+1,2*j+1)/(2*(M<<l))
    assert z.real+rr[l]<B('1.95' if L==4 else '1.65')
    base=(z/L).exp()
    cost=tail
    count=0
    for m in range(J):
        b=base*fac[m]
        dt=abs(b)*vr[l]
        sub=B(0)
        for k in range(1 if p and m==1 else 0,L):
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
            d2=d2small if W+dw<r30 else ((16 if W+dw<r45 else 30 if W+dw<r6 else 40) if L==4 else (8 if W+dw<r45 else 14 if W+dw<r6 else 18))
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
            u0=locate(index((X-rad).lower()),high((X+rad).upper()),
                 max(0,index((Y-rad).lower())),min(pimax,high((Y+rad).upper())),int(m>=2))
            sub+=dlog*dlog*u0
            count+=1
        cost+=weights[m]*sub
    assert cost<Q*data[addr],(addr,cost/data[addr])
    return count,float((cost/data[addr]).upper()),addr
def launch():
    tasks=list(data)
    print("degree",L,"theta",theta,"cells",len(data),"tail",tail,flush=True)
    print('Cell precision',ctx.prec,flush=True)
    assert len(sys.argv)<=2
    nt=int(sys.argv[1]) if len(sys.argv)>1 else 4
    with get_context('spawn').Pool(nt) as pool:
        total=0; best=(-1,None)
        for k,(cnt,q,ad) in enumerate(pool.imap(verify,tasks,chunksize=8),1):
            total+=cnt
            best=max(best,(q,ad))
            if k%500==0:print(k,total,best,flush=True)
    if len(tasks)==len(data):assert total==J*L*len(data)-sum(p for i,j,l,p in data)
    print('FULL PASS' if len(tasks)==len(data) else 'Partial test',len(tasks),total,best,flush=True)
if __name__=='__main__':launch()
