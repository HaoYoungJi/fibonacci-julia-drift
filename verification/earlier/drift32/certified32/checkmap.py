"""Check an infinite dimensional fixed point by a finite inverse and Cauchy estimates.
Run with python-flint 0.6.0 and Python assertions enabled.
"""
from map32 import *
import os
if not __debug__:raise RuntimeError('Enable assertions')
n=140; x=center(n)
assert len(x)==n+2
eps=B('1e-38')
assert B('3.57902215471186371696')<x[0]-eps and x[0]+eps<B('3.57902215471186371698')
assert B('.78200776309240335955')<x[1]-eps and x[1]+eps<B('.78200776309240335957')
assert 0<l0<B('.8')
assert sum(abs(t) for t in x[2:])<2
assert abs(phi(B(1)))<B('.46') and abs(phi(-(-(x[0]+B(0,eps))/16).exp()))<B('.46')
def check_arcs():
    ctx.prec=max(126,int(os.environ.get('DRIFT32_BITS','96')))
    assert ctx.prec<=384
    c=[B(1)]+x[2:]; d=diff(c)
    # On |w|=.56 check the polynomial center. On .505 check a complex
    # 1e-6 ball of variables. Functions u,v in code use scaled coordinates.
    for rad,N in [('0.56',4096),('0.505',4096)]:
        small=rad=='0.505'
        err=B(0,'1e-6') if small else B(0)
        rho=C(x[0]+err,err); s=C(x[1]+err,err)
        for j in range(N):
            w=B(rad)*C(B(2*j+1,1)/N).exp_pi_i()
            t=-(-rho/16).exp()*inv(w)
            assert (1+l0*t).real>0 and (1-l0*l0*t).real>0
            u=phi(t)/R
            assert abs(u)<B('.95' if small else '1.08'),(j,u)
            Y=P(c,u)+C(err,err)
            assert Y.real>B('.05'),(j,Y)
            b=((Y.log()-s)/32).exp()
            assert (1+l0*b).real>0 and (1-l0*l0*b).real>0
            v=phi(b)/R
            assert abs(v)<B('.81'),(j,v)
            D=rho.exp()*P(d,v)*Dphi(b,R*v)*b/(32*R)
            H=D/Y
            F=rho.exp()*(P(c,v)+C(err,err))
            Dr=F-H*P(d,u)*Dphi(t,R*u)*t/(16*R)
            assert abs(H)<20 and abs(D)<20 and abs(Dr)<100 and abs(F)<100
        print('circle',rad,'passed',flush=True)
    # In the sector 0<=arg b<=pi/32, |b|<=1.11, prove |U(b)|<1.15.
    # The real part of the normalized derivative is negative on |w|<=.46.
    assert c[1]+sum(i*abs(c[i])*B('.92')**(i-1) for i in range(2,n+1)) < B('-.1')
    for j in range(8):
      for i in range(256):
        b=B('1.11')*B(2*i+1,1)/512*C(B(2*j+1,1)/512).exp_pi_i()
        v=phi(b)/R
        assert abs(v)<B('.92') and abs(P(c,v))<B('1.14'),(i,v,P(c,v))
    assert (x[0]+eps).exp()*B('1.15')<42 and ((B(42).log()-x[1]+eps)/32).exp()<B('1.11')
    print('sector passed',flush=True)
    ctx.prec=384
def sumabs(a):return sum(abs(t).upper() for t in a)
def matnorm(A):return max(sumabs(v).upper() for v in A.transpose().tolist())
def check_derivative():
    A,b=mat(x)
    T=A.inv().mid()
    I=M([[int(i==j) for i in range(n+2)] for j in range(n+2)])
    assert matnorm(I-T*A)<B('1e-45') and matnorm(T)<32
    assert sumabs(b)<B('1e-60')
    # bound coefficients above 140 and below m directly
    m=1100; K=320
    ctx.cap=m
    c,F,Dr,Ds,e,H,u,v=data(x)
    assert sumabs(F.coeffs()[n+1:])<B('1e-43')
    assert sumabs(Dr.coeffs()[n+1:])+sumabs(Ds.coeffs()[n+1:])<B('1e-38')
    a,b=H,e
    maxerr=B(0)
    for k in range(1,K+1):
        a=a*u;b=b*v
        vals=(a+b).coeffs()
        err=sumabs(vals[n+1:])
        if k>n:err+=32*(sumabs(vals[:n+1])+abs((phi(B(1))/R)**k))
        assert err<B('.001'),(k,err)
        maxerr=max(maxerr,err.upper())
    print('finite inverse and columns through',K,'passed, error below',maxerr.str(7),flush=True)
    # Cauchy bounds beyond m and beyond column K
    assert 100*B('1.12')**(-m)/(1-1/B('1.12'))<B('1e-49')
    assert (20*B('1.08')**K+37)*B('1.12')**(-m)/(1-1/B('1.12'))<B('1e-39')
    assert phi(B(1))/R<B('.8')
    assert 32*(101*(20*B('.95')**K+37*B('.81')**K)+B('.8')**K)<B('.01')
    print('analytic tails passed',flush=True)
def export():
    # After identification with Buff, |U|<=42 on the slit plane.
    # Thus each coefficient k>=101 is bounded by 42/.98^k, which is
    # smaller than 3*k/.98^(k-1). No sharp coefficient theorem is needed.
    eps=B('1e-38')
    lam=(-(x[0]+B(0,eps))/16).exp()
    assert abs(lam-l0)<B('1e-10')
    assert abs(x[2]/R)<3
    # |w|=.98: inv is inside the canonical slit plane by monotonicity on real diameter
    assert inv(B('.98'))<1/(lam*lam) and inv(B('-.98'))>-1/lam
    D=[B(1)]+[x[i+1]/R**i for i in range(1,n+1)]
    # convert the analytic estimates to an error in a fixed double polynomial and derivative
    for r in ['.65','.68','.70']:
        r=B(r); a=r/B('.98');k=101
        errv=3*B('.98')*a**k*(k/(1-a)+a/(1-a)**2)
        errd=3*a**(k-1)*(k*k/(1-a)+(2*k+1)*a/(1-a)**2+2*a*a/(1-a)**3)
        errv+=eps*(r/R)**(k-1)
        errd+=eps*(k-1)*(r/R)**(k-1)/r
        for i,d in enumerate(D[:k]):
            delta=abs(d-B(float(d)))
            errv+=delta*r**i
            if i:errd+=delta*i*r**(i-1)
        print('disk',float(r),'polynomial errors',float(errv),float(errd))
        if r<B('.651'):assert errv<B('1e-14') and errd<B('1e-12')
    if os.environ.get("DRIFT32_SEARCH")=="1":
        (here/'enclosure.txt').write_text(''.join(repr(float(d))+'\n' for d in [x[0],x[1],l0]+D[:101]))
    print('parameters',x[0].str(27),x[1].str(27))
    assert 42<3*101*B('.98')
    assert ((-x[0]+eps)/16+B('.1')).exp()<B('.884')
    assert B(10)*B('.98').log()<B('-.202')
    print('MAP PASS')
if __name__=='__main__':
    check_arcs();check_derivative();export()
