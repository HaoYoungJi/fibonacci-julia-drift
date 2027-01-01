"""Arb proof of the bound on the inverse function. The center is input data only."""
from analytic import *
if not __debug__:raise RuntimeError("Assertions required")
x=center(n0)
eps=B('1e-40')
assert len(x)==n0+2 and sum(abs(t) for t in x[2:])<5
assert 0<l0<1
assert abs(x[0]-r0)<B('1e-7')
assert B('.2')<x[1]<B('.93')
assert inv(R*B('1.12'))<1/l0**2 and inv(-R*B('1.12'))>-1/l0
assert abs(phi(B(1)))<R*B('.99') and abs(phi((-(-2*(x[0]+B(0,eps))/L).exp())))<R*B('.99')
v1=B('1.08' if L<=32 else '1.099')
v0=B('.951' if L<=32 else '.976')
K,m=(470,1150) if L<=32 else (800,1350)
bound=(B('1.65') if L==4 else B('1.18'))
global_bound=(x[0]+eps).exp()*bound
def check_arcs():
    ctx.prec=160
    c=[B(1)]+x[2:]; d=diff(c)
    def controlled(co,z):
        a=z.mid()
        b=abs(z-a).upper()
        assert abs(z)<v1 and abs(a)<v1
        return P(co,a)+C(B(0,(5 if co is c else 12)*b),B(0,(5 if co is c else 12)*b))
    for co in [c,d]:
        assert sum(abs(y)*v1**(i-1)*i for i,y in enumerate(co) if i)>0
        assert sum(abs(y)*v1**(i-1)*i for i,y in enumerate(co) if i)<(5 if co is c else 12)
    for small in [False,True]:
        err=B(0,'1e-6') if small else B(0)
        rho=C(x[0]+err,err); s=C(x[1]+err,err)
        rad=B('1.001' if small else '1.12')
        N=8192 if L<=32 else 16384
        for j in range(N//2):
            w=R*rad*C(B(2*j+1,1)/N).exp_pi_i()
            t=-(-2*rho/L).exp()*inv(w)
            for rx in (1+l0*t,1-l0*l0*t):assert rx.real>0 or abs(rx.imag)>0,(j,rx)
            u=phi(t)/R
            assert abs(u)<(v0 if small else v1),(j,u,abs(u))
            Y=controlled(c,u)+C(err,err)
            assert Y.real>B('.03'),(j,Y)
            b=((Y.log()-s)/L).exp()
            assert (1+l0*b).real>0 and (1-l0*l0*b).real>0
            v=phi(b)/R
            assert abs(v)<B('.94'),(j,v)
            F=rho.exp()*(P(c,v)+C(err,err))
            D=rho.exp()*P(d,v)*Dphi(b,R*v)*b/(L*R)
            H=D/Y
            Dr=F-H*controlled(d,u)*Dphi(t,R*u)*t*2/(L*R)
            assert abs(H)<20 and abs(D)<150 and abs(Dr)<150 and abs(F)<150,(j,H,D,Dr,F)
        print('circle',rad.str(7),'PASS',flush=True)
    # Univalence on |z|<=0.99, using the maximum principle.
    N=4096
    for j in range(N//2):
        z=B('.99')*C(B(2*j+1,1)/N).exp_pi_i()
        assert P(d,z).real+eps*10000 < B('-.1'),(j,P(d,z))
    tmax=B(((global_bound.log()-x[1]+eps)/L).exp().upper().__float__()+.00005)
    assert global_bound<65 and ((global_bound.log()-x[1]+eps)/L).exp()<tmax
    J=96 if L==4 else 12
    for j in range(J):
      for i in range(512):
        b=tmax*B(2*i+1,1)/1024*C(B(2*j+1,1)/(2*J*L)).exp_pi_i()
        v=phi(b)/R
        assert abs(v)<B('.99') and abs(P(c,v))+eps<bound,(i,j,v,P(c,v))
    print('sector and derivative PASS',flush=True)
    ctx.prec=512
def sabs(a):return sum(abs(t).upper() for t in a)
def matnorm(A):return max(sabs(v).upper() for v in A.transpose().tolist())
def check_derivative():
    A,b=mat(x)
    T=A.inv().mid()
    I=M([[int(i==j) for i in range(n0+2)] for j in range(n0+2)])
    assert matnorm(T*A-I)<B('1e-60') and matnorm(T)<64,matnorm(T)
    assert sabs(b)<B('1e-55')
    ctx.cap=m
    c,F,Dr,Ds,e,H,u,v=data(x)
    assert sabs(F.coeffs()[n0+1:])<B('1e-43'),sabs(F.coeffs()[n0+1:])
    for d in (Dr,Ds):assert sabs(d.coeffs()[n0+1:])<B('1e-35')
    a,b=H,e
    worst=B(0)
    for k in range(1,K+1):
        a=a*u;b=b*v
        vals=(a+b).coeffs()
        err=sabs(vals[n0+1:])
        if k>n0:
            err+=64*(sabs(vals[:n0+1])+abs((phi(B(1))/R)**k))
        assert err<B('.02'),(k,err)
        worst=max(worst,err.upper())
    print('finite columns through',K,'bound',worst.str(9),flush=True)
    r=B('1.12')
    assert 150*r**(-m)/(1-1/r)<B('1e-43')
    assert (20*v1**K+60)*r**(-m)/(1-1/r)<B('1e-20')
    assert phi(B(1))/R<B('.94') and (x[0]+eps).exp()<60
    assert 64*(1001*(20*v0**K+60*B('.94')**K)+B('.94')**K)<B('.10')
    assert 64*160000/B('4e-7')**2<B('7e19')
    assert B('7e19')*eps+B('.10')<B('.11')
    assert B('3e-43')+B('.11')*eps<eps
    print('analytic tails and contraction PASS',flush=True)
def export():
    lam=(-2*(x[0]+B(0,eps))/L).exp()
    t=R*B('1.12')
    assert inv(t)*lam < 1/l0 and -inv(-t)*lam <1/l0**2
    assert inv(B('.98'))<1/lam**2 and inv(B('-.98'))>-1/lam
    print('rho,s',x[0].str(27),x[1].str(27),flush=True)
    print('MAP PASS',L,flush=True)
if __name__=='__main__':
    check_arcs();check_derivative();export()
