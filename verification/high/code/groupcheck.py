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
M=108
ctx.prec=int(os.environ.get("DRIFT32_BITS","96"))
assert 96<=ctx.prec<=384
rho=x[0]+B(0,'1e-40')
s=x[1]+B(0,'1e-40')
h=l0
Q=B(995 if L==64 else 999)/ (1000)
theta=B('3.2')/L
J=L
k0=150 if L==64 else 210
rr0='.735' if L==64 else '.81'
eps0=B('1e-40')

# derive the polynomial anew from the center; use the same error allowances
# for the *exact* center coefficients, not importing any fitted floats.
co=[B(1)]+[x[i+1]/R**i for i in range(1,k0+1)]
def prepare():
    r=B(rr0); k=k0+1; a=r/B('.98')
    er=eps0*(r/R)**k0+65*a**k/(1-a)
    ed=eps0*k0*(r/R)**k0/r+65/r*a**k*(k/(1-a)+a/(1-a)**2)
    edd=eps0*k0**2*(r/R)**k0/r**2+65/r**2*a**k*(k*k/(1-a)+(2*k+1)*a/(1-a)**2+2*a*a/(1-a)**3)
    assert er<B('1e-12') and ed<B('1e-11') and edd<B('1e-7'),(er,ed,edd)
    for r,m in [('.3','5'),('.45','8'),('.6','14'),('.7','23'),('.75','31'),('.81','55')]:
        if B(r)>B(rr0):r=rr0
        assert sum(i*(i-1)*abs(co[i])*B(r)**(i-2) for i in range(2,k))+edd<B(m)
    result=[]
    for r,t in [('.12',14),('.2',17),('.3',22),('.45',33),('.6',51),('.7',73),('.75' if L==128 else rr0,95),(rr0,145)]:
        r=B(r)
        assert er+sum(abs(co[i])*r**i for i in range(t+1,k))<B('2e-10')
        assert ed+sum(i*abs(co[i])*r**(i-1) for i in range(t+1,k))<B('2e-10')
        P=acb_poly(co[:t+1]);result.append((r,P,P.derivative()))
    return result
polys=prepare()
zeta=[C(B(2*k)/L).exp_pi_i() for k in range(L)]
fac=[((-s-(j-1)*rho)/L).exp() for j in range(L)]
weights=[(B(j-2)*theta).exp() for j in range(L)]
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
assert len(data)==(39903 if L==64 else 296607)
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
    t=((B('1.65')-s-(L-1)*rho)/L).exp()
    assert t<B('.033') and t>0 and 0<h<B('.95')
    # Use the positive real parts of both square roots.
    w=h*(1+h)*t/(4*(1-h*t))
    assert w<B('.013')
    dphi=(1+w*w)*h*(1+h)/(4*(1-h*t)*(1-h*h*t))
    dc=sum(i*abs(co[i])*w**(i-1) for i in range(1,k0+1))+B('1e-11')
    assert dc*w<1
    D=dphi*dc/(1-dc*w)
    assert D*t<B('.04')
    cost=D**2*t**2*(theta*(L-2)).exp()/(L*(1-(theta-rho*2/L).exp()))
    assert cost<B('.0026' if L==64 else '.00105')
    b=B('.04')
    return B('.0026' if L==64 else '.00105')*locate(index(-b),high(b),0,high(b),1)
tail=large_j()
eps=B('2e-10')
rr=[B(1)/((M<<l)*B(2).sqrt()) for l in range(8)]
vr=[(r/L).expm1() for r in rr]
H=h*(1+h)
r30=B('.30');r45=B('.45');r65=B(rr0);r6=B('.6');r7=B('.7');r75=B('.75')
d2small=B('5')
assert L==128 and M==108 and len(data)==296607
FAR=12
def near(j,k):
    a=abs((k+L//4)%(L//2)-L//4)
    return j<=4 and a<=3 or j<=10 and a<=1
nearsets=[[k for k in range(L) if near(j,k)] for j in range(L)]
farsets=[[k for k in range(L) if not near(j,k)] for j in range(L)]
assert sum(map(len,nearsets))==106
def part(i,j,den,p,local):
    z=C(2*i+1,2*j+1)/(2*den)
    radius=B(1)/(den*B(2).sqrt())
    variation=(radius/L).expm1()
    assert z.real+radius<B('1.65')
    base=(z/L).exp()
    cost=B(0)
    count=0
    for m in range(11 if local else L):
        b=base*fac[m]
        dt=abs(b)*variation
        sub=B(0)
        for k in (nearsets if local else farsets)[m]:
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
            rad=radius*dlog+eps/(G-eps)
            X=v0.real;Y=abs(v0.imag)
            u0=locate(index((X-rad).lower()),high((X+rad).upper()),
                 max(0,index((Y-rad).lower())),min(pimax,high((Y+rad).upper())),int(m>=2))
            sub+=dlog*dlog*u0
            count+=1
        cost+=weights[m]*sub
    assert count==(106-p if local else L*L-106)
    return cost
def verifygroup(pair):
    (a,b),addrs=pair
    common=part(a,b,FAR,0,False)
    best=(-1,None)
    for addr in addrs:
        i,j,l,p=addr
        den=M<<l
        assert den%FAR==0
        assert a*den<=i*FAR and (i+1)*FAR<=(a+1)*den
        assert b*den<=j*FAR and (j+1)*FAR<=(b+1)*den
        cost=common+part(i,j,den,p,True)+tail
        assert cost<Q*data[addr],(addr,cost/data[addr])
        best=max(best,(float((cost/data[addr]).upper()),addr))
    return len(addrs),best
def launch():
    tasks={}
    for addr in data:
        i,j,l,p=addr
        tasks.setdefault((i*FAR//(M<<l),j*FAR//(M<<l)),[]).append(addr)
    print("precision",ctx.prec,"classes",len(tasks),"fine cells",len(data),flush=True)
    total=0;best=(-1,None)
    nt=int(sys.argv[1]) if len(sys.argv)>1 else 5
    with get_context('spawn').Pool(nt) as pool:
        for i,(count,q) in enumerate(pool.imap_unordered(verifygroup, sorted(tasks.items(),key=lambda x:-len(x[1]))),1):
            total+=count
            best=max(q,best)
            if i%100==0:print(i,total,best,flush=True)
    assert total==len(data)
    print("FULL PASS",total,"terms",len(tasks)*(L*L-106)+106*total-sum(key[3] for key in data),best,flush=True)
if __name__=='__main__':launch()
