"""Rigorous enclosure of the normalized inverse. Run with assertions enabled."""
from analytic import *
if not __debug__: raise RuntimeError('requires assertions')
x=center(n0)
eps=B('1e-24')
assert len(x)==n0+2 and sum(abs(t) for t in x[2:])<6
assert 0<l0<1 and abs(x[0]-r0)<B('1e-12')
assert B('2.9')<x[0]<B('3.9') and B('.36')<x[1]<B('.90')
assert abs(phi(B(1)))<R*B('.95') and abs(phi(-(-2*(x[0]+B(0,eps))/L).exp()))<R*B('.95')
assert inv(R*B('1.12'))<(B('1.5e-6')+(-x[0])*2/L).exp()**(-1)/l0
assert inv(-R*B('1.12'))>-(B('1.5e-6')+(-x[0])*2/L).exp()**(-1)/l0**2
v1=B('1.08' if L<=32 else '1.12')
v0=B('.95' if L<=32 else '.985')
K,m=(400,900) if L<=32 else (1190,1800)
def check_arcs():
    ctx.prec=160
    c=[B(1)]+x[2:]; d=diff(c)
    for small in (False,True):
        err=B(0,'1e-6') if small else B(0)
        rho=C(x[0]+err,err); s=C(x[1]+err,err)
        rad=B('1.003' if small else '1.12')
        N=4096 if L<=32 else 8192
        for j in range(N//2):
            w=R*rad*C(B(2*j+1,1)/N).exp_pi_i()
            t=-(-2*rho/L).exp()*inv(w)
            for rx in (1+l0*t,1-l0*l0*t): assert rx.real>0 or abs(rx.imag)>0,(j,rx)
            u=phi(t)/R
            assert abs(u)<(v0 if small else v1),(j,u,abs(u))
            Y=P(c,u)+C(err,err)
            assert Y.real>B('.03'),(j,Y)
            b=((Y.log()-s)/L).exp()
            assert (1+l0*b).real>0 and (1-l0*l0*b).real>0
            v=phi(b)/R
            assert abs(v)<B('.92'),(j,v)
            F=rho.exp()*(P(c,v)+C(err,err))
            D=rho.exp()*P(d,v)*Dphi(b,R*v)*b/(L*R)
            H=D/Y
            Dr=F-H*P(d,u)*Dphi(t,R*u)*t*2/(L*R)
            assert abs(H)<100 and abs(D)<250 and abs(Dr)<250 and abs(F)<250,(j,H,D,Dr,F)
    for j in range(512):
        z=B('.99')*C(B(2*j+1,1)/1024).exp_pi_i()
        assert P(d,z).real+eps*10000 < B('-.1'),(j,P(d,z))
    tmax=(((x[0]+eps+B('1.10').log()-x[1]+eps)/L).exp()+B('.00005'))
    for j in range(16):
      for i in range(512):
        b=tmax*B(2*i+1,1)/1024*C(B(2*j+1,1)/(32*L)).exp_pi_i()
        v=phi(b)/R
        assert abs(v)<B('.99') and abs(P(c,v))+eps<B('1.10'),(i,j,v,P(c,v))
    print('circles, sector and derivative PASS',flush=True)
    ctx.prec=512
def sabs(a):return sum(abs(t).upper() for t in a)
def matnorm(A):return max(sabs(v).upper() for v in A.transpose().tolist())
def check_derivative():
    A,b=mat(x)
    T=A.inv().mid()
    I=M([[int(i==j) for i in range(n0+2)] for j in range(n0+2)])
    assert matnorm(T*A-I)<B('1e-60') and matnorm(T)<128,matnorm(T)
    assert sabs(b)<B('1e-55')
    ctx.cap=m
    c,F,Dr,Ds,e,H,u,v=data(x)
    assert sabs(F.coeffs()[n0+1:])<B('1e-28'),sabs(F.coeffs()[n0+1:])
    for d in (Dr,Ds):assert sabs(d.coeffs()[n0+1:])<B('1e-15')
    a,b=H,e
    worst=B(0)
    for k in range(1,K+1):
        a=a*u;b=b*v
        vals=(a+b).coeffs()
        err=sabs(vals[n0+1:])
        if k>n0:
            err+=128*(sabs(vals[:n0+1])+abs((phi(B(1))/R)**k))
        assert err<B('.08'),(k,err)
        worst=max(worst,err.upper())
    print('finite columns through',K,'bound',worst.str(9),flush=True)
    r=B('1.12')
    assert 250*r**(-m)/(1-1/r)<B('1e-30')
    assert (100*v1**K+50)*r**(-m)/(1-1/r)<B('1e-24')
    assert phi(B(1))/R<B('.91') and (x[0]+eps).exp()<50
    assert 128*(335*(100*v0**K+50*B('.92')**K)+B('.91')**K)<B('.08')
    assert 128*85000/B('4e-7')**2<B('8e19')
    assert B('8e19')*eps+B('.081')<B('.09')
    assert B('2e-28')+B('.09')*eps<eps
    print('analytic tails and contraction PASS',L,flush=True)
if __name__=='__main__':
    check_arcs();check_derivative()
