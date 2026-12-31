"""Interval proof of the geometric tests.

Center plus interval derivative on real paths. All subdivision points are
rationals. See the appendix on boundary estimates.
"""
from base import *
from fractions import Fraction as Q
ctx.prec=175
def exact(q):return R(q.numerator)/q.denominator
def verify(f,lo,hi,maxdepth=27):
    def rec(a,b,d):
        m=(a+b)/2
        u=exact(a).union(exact(b))
        try:
            if f(u,exact(m),exact((b-a)/2)):return 1
        except (AssertionError,ValueError,ZeroDivisionError,ArithmeticError):
            pass
        if d>=maxdepth:raise ValueError((f.__name__,a,b))
        return rec(a,m,d+1)+rec(m,b,d+1)
    return rec(Q(lo),Q(hi),0)
def logp(t,side):
    # side is the sign of the imaginary part of p; at one-sided limits
    # the sign is known from the half-plane mapping property.
    y,d=pair(t)
    if y.real<0:return (-y).log()+C(0,side*pi),d/y
    if not (y.real>0 or abs(y.imag)>0):raise ValueError('log near cut')
    return y.log(),d/y
def phi(u,side):
    t=1/(u+B)
    w,d=logp(t,side)
    return 1/w-B,d*(t/w)**2

def jets():
    ctx.cap=23
    t=S([0,1])
    # compute the two iterates by composing the rationalized chi
    # expansion twice, not by composing the Laurent series of phi
    def fp(z):
        q=z/T/(1+(1-z/T).sqrt())**2
        return (1-sum(cc*q**i for i,cc in enumerate(cs[1:],1))).log()
    def normalized(z):
        # t / z(t) - B*t
        assert z[0].contains(0)
        return 1/S([z[i] for i in range(1,19)])-B*t
    w=fp(t/(1+B*t))
    u=normalized(w)
    v=normalized(fp(w))
    assert u[0].contains(-1) and u[1].contains(0)
    assert v[0].contains(1) and v[1].contains(0)
    assert u[2].overlaps(L/2) and v[2].overlaps(-L)
    c=u[3]/u[2]
    assert 0<c<R('.264')
    # Use a circle of radius 1/1.30 instead of 0.8.
    R0=R('1.30');Z=one/4
    e=R('.084')/(R0-R('.77'))
    E=(e+R('.084')/(R0-e-R('.77')))/R0
    assert E<R('.375')
    maxd=k*R0**2*E*(2+E)+4+c/R0*(1/(1-E)+1)
    assert maxd<24
    def remainder(v,j,h,N=16,M=E):
        return sum(abs(v[n])*Z**(n-h) for n in range(j,N))+M*R0**N*Z**(N-h)/(1-R0*Z)
    assert remainder(u,4,3)+R('1e-10')<u[3] and remainder(v,4,3)+R('1e-10')<R('.45')*L
    assert remainder(v,2,1)<R('.20') and remainder(u,2,1)<R('.20')
    assert sum(abs(v[j])*Z**(j-5) for j in [7,9,11,13,15])+E*R0**16*Z**11/(1-R0*Z)+R('1e-10')<v[5]
    def delta(y,m):
        z=k*(y*y-1)
        out=S([z[j+2] for j in range(13)])+m
        assert out[0].contains(0)
        return out
    a=delta(u,2);b=delta(v,4);f=b-c*(t/v-t)
    assert b[1].contains(0) and f[1].contains(0) and f[3].contains(0)
    assert remainder(a,1,0,13,maxd)<R('.3')
    assert R('.97')<1-2*R('.45')**2*Z**2
    assert b[2]<R('-.37') and remainder(b,3,2,13,maxd)<R('.1')
    assert f[2]<0 and f[4]<0
    assert 2*(3/k)**2*Z**4<R('.01')
    assert (-f[2])*3/k-f[4]*R('.99')>R('.20')
    assert remainder(f,5,4,13,maxd)<R('.05')
    print('Laurent calculation c, C_2, C_4',*(i.str(9) for i in [c,f[2],f[4]]))
    return c

def path_tests(c):
    def once(u,du,neg):
        v,d=phi(u,1);w,g=phi(v,-1)
        dv=du*d;dw=dv*g
        a=(k*(v**2-u**2)).real
        da=(2*k*(v*dv-u*du)).real
        b=k*(w**2-u**2)
        db=2*k*(w*dw-u*du)
        if neg:
            return [(a+R('2.6'),da),(-1-a,-da),
                    ((b+4-c*(1/w-1/u)).real,(db+c*(dw/w**2-du/u**2)).real)]
        return [(-v.real,-dv.real),(w.real,dw.real),(R('.45')-w.real,-dw.real),
                (a+R('2.5'),da),(b.real+4,db.real)]
    def go(fn,lo,hi,neg=False):
        def test(t,m,h):
            vals=once(*fn(t),neg)
            if all(x>R('1e-12') for x,_ in vals):return True
            mid=once(*fn(m),neg)
            return all(x>abs(y)*h+R("1e-12") for (x,_),(_,y) in zip(mid,vals))
        return verify(test,lo,hi)
    def parabola(x):
        y=(x*x+3/k).sqrt()
        return C(x,y), C(1,x/y)
    def axis(x):return C(x),C(1)
    def left(y):return C(0,y),C(0,1)
    def right(y):return C(R('.45'),y),C(0,1)
    def little(y):return C(R('-.04'),y),C(0,1)
    def top(x):return C(x,R('.04')),C(1)
    def cut(t,m,h):
        u=1/C(t,pi)-B
        w,d=logp(C(t,pi),-1);v=1/w-B
        return (u.real<0 and (k*u*u).real>R('-.85') and 0<v.real<R('.45')
                and (k*v*v).real>R('-2.3'))
    print('first cut',verify(cut,-32,'1.35'))
    for f,a,b in [(axis,'-.04','.45'),(left,0,4),(right,0,4),(little,0,'.04'),(top,'-.04',0),(parabola,-3,3)]:
        print(f.__name__,go(f,a,b,f is parabola),flush=True)
def constants():
    assert R('.06')<(tau-s)/rho<R('.10')
    assert 11<k<12 and R('.263')<B<R('.264') and 1/s-B<R('.77')
    assert L/2<R('.084') and R('.45')+B<1/s and 1/(B-R('.04'))<s+4*rho
    assert p(-R(32)).real>19 and (-p(rho).real).log()<R('1.35')
    h=R(19).log()
    assert 1/h-B<R('.45') and pi/19/h**2<R('.04')
    assert rho/(rho**2+(pi/19)**2)-B>R('-.04')
    assert k*pi**2/32**4<R('.01') and 1/(2*pi)<B
    assert 2*k*R('.04')**2<R('.039') and R('.039')*4/(pi*R('1.9'))<R('.027')
    assert (2*(B*B+3/k)).sqrt()*2-2*B>1/R('1.30')
    assert (2*(B*B+3/k)).sqrt()*2+2*B>1
    def poslog(x):
        y=p(x).real
        assert y>0
        return y.log()
    a=(-rho).exp()
    assert (tau-rho).exp()>R('.053') and tau-rho<R('-2.925') and tau>R('1.31')
    assert a*p(tau).real>R('-.00576')
    assert R('3.1415')<pi and (tau-s)*(1+1/R('16.86'))**2/(1-(tau-s)/R('16.86'))<R('.41')
    for j in range(-1,5):
        second=poslog(tau-(j+3)*rho)-rho
        v=1/poslog(second)-B
        assert v>0
        assert k*v*v>R(['4.37','5.65','5.87','7.19','8.42','9.62'][j+1])+R('.030')
        if j<1: assert p(second).real<R('3.294' if j<0 else '2.97')
        if j>=0:
            u=1/(poslog(tau-(j+1)*rho)-rho)-B
            assert k*u*u>R(['4.38','5.87','7.19','8.42','9.62'][j])+R('.003')
    assert a*p(tau).real>R('-.0053')
    assert p(-R(32)).real>R('19.00001')
    assert p(tau).real>R('-.40')
    assert R('.04')>R('3.15')/R(19)/R('2.94')**2
    assert p(-R('31.99')).real>19
    assert rho/(rho**2+(R('3.15')/19)**2)-B>R('-.04')
    for j in [-1,0]:
        x=tau-(j+1-R('1e-6'))*rho
        left=a*p(x).real
        right=p(poslog(x-2*rho)-rho).real
        assert left>R('-.0053' if j<0 else '.053')
        assert right<R('3.294' if j<0 else '2.97')
        if j<0:assert left>-a*R('.41')
        print('enlarged disks',j,left.str(10),right.str(10))
    print('real thresholds, directions and cut constants checked')
if __name__=='__main__':
    check()
    constants()
    path_tests(jets())
