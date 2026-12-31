"""Limit function and disk coordinates for the interval estimates."""
from flint import arb as R, acb as C, arb_mat as RM, acb_mat as CM, arb_series as S, ctx
import audit_data as data
if not __debug__: raise RuntimeError('Do not disable assertions')
ctx.prec=240
one=R(1);pi=R.pi();A=R('71.2');T=A/4
rho=R('4.237131360686684')+R(0,R('5e-11'))
s=R('.97294630344')+R(0,R('1e-9'))
tau=R('1.31127877859')+R(0,R('1e-9'))
cs=[R(x)+R(0,R(e)) for x,e in zip(data.cs,data.er)]
m=2/A+cs[2]/A**2
m2=(5+4*cs[2]/A+cs[3]/A)/A**2
L=one/6+2*(m2-m*m)
B=one/4+m/2
k=2/L
e05=one/5; e34=R(17)/5
def disc(r):return C(R(0,r),R(0,r))
def pair(z):
    # Rationalized chi, exact sums for the two majorants.
    w=(1-z/T).sqrt()
    u=1/(T*(1+w)**2)
    x=z*u;dx=u/w
    v=-cs[18]
    d=-18*cs[18]
    for j in range(17,0,-1):
        v=x*v-cs[j]; d=x*d-j*cs[j]
    r=abs(x).upper();assert r<R('.7')
    b=1-r
    e=A*r**19*(19/b+r/b**2)
    f=A*r**18*(361/b+39*r/b**2+2*r*r/b**3)
    assert abs(z)<200 and z.real<12
    return 1+x*v+disc(e+R("1e-28")),d*dx+disc(f*abs(dx)+R("1e-28"))
def p(z):return pair(z)[0]
def D(z):
    w=(z/2).exp()
    v=(3*(w-e05)/(e34-w)).sqrt()
    return (v-1)/(v+1)
def diskpair(z):
    w=(z/2).exp()
    v=(3*(w-e05)/(e34-w)).sqrt()
    # D' by logarithmic differentiation of v
    return (v-1)/(v+1),v*w*(1/(w-e05)+1/(e34-w))/(2*(v+1)**2)
def check():
    es=R('1e-9');sc=R('.97294630344');tc=R('1.31127877859')
    assert p(sc-es).real>0 and p(sc+es).real<0
    assert p(tc-es-rho).real>(tc-es).exp() and p(tc+es-rho).real<(tc+es).exp()
    assert abs(m-R('.02761440620'))<R('1e-10')
    assert 1/s-1<R('.032') and R('.057')*(s+4*rho)>1
    assert (R('4.8')*diskpair(R(0))[1]).contains(1)
    print('value check m, B, L, k',*(u.str(12) for u in (m,B,L,k)))
if __name__=='__main__':check()
