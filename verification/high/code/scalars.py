"""Arb bounds on excursions. Run after the map and row checks."""
import os
if not __debug__: raise RuntimeError("Enable assertions")
if os.environ['DEG']=='64':
    from rows import data, Q, rho, B, ctx, M, L, theta
    assert M==40 and len(data)==39903
    t=B(3);T=B(750)
else:
    from groupcheck import data, Q, rho, B, ctx, M, L, theta
    assert L==128 and M==108 and len(data)==296607
    t=B('4.45');T=B(3900)
assert 96<=ctx.prec<=384
lam=(-2*rho/L).exp()
beta=lam*theta.exp()
area=2*B.pi()*rho
c=(1-(-2*theta).exp())/(1-Q)
assert 0<beta<1 and lam<B('.95')
print('Arb precision',ctx.prec,'degree',L)
def show(label,x):
    print(label,x.str(14))
def posup(x):
    return max(B(0), x.upper())
mass_ub=B(0)
mass_lb=t*area
waste=B(0)
hmin=B('.99')
for (i,j,level,p),W in data.items():
    den=M<<level
    xlo=B(i)/den
    xhi=B(i+1)/den
    assert 3*(i+1)<=4*den and i>=-8*den
    size=B(2)/den**2
    H=W/10**10
    assert H>hmin*(2*xhi/L).exp()
    mass_lb-=posup(t-H)*size
    mass_ub+=H*size
    if p==0:
        waste+=posup(H-T*(2*xlo/L).exp())*size
zlo=area*(-B(16)/L).exp()
zhi=area*(B(8)/(3*L)).exp()
for key,val in [('lambda',lam),('beta',beta),('C',c),('log area',area),
                ('Z lower',zlo),('Z upper',zhi),('H lower',mass_lb),
                ('H upper',mass_ub),('excess upper',waste)]:
    show(key,val)
ylo=mass_lb/c
assert ylo>waste
jlo=(ylo-waste)/T
Bmin=(1-lam)*jlo/zhi
Acoef=beta**3*c*mass_ub/(hmin*zlo)
ratio=beta**3*c/(hmin*(1-lam))*T/(1-waste/ylo)
for key,val in [('Y lower',ylo),('J lower',jlo),('B lower',Bmin),
                ('A exponential prefactor upper',Acoef),
                ('ratio exponential prefactor upper',ratio),('drift upper',Q.log()/theta)]:
    show(key,val)
print('SCALAR PASS')
if L==64:
    assert mass_lb>36 and mass_ub<63 and waste<B('1.05') and c<B('19.04')
    assert Bmin>B('0.000005') and Acoef<52 and ratio<230000 and Q.log()/theta<B('-.10025')
    n,cap=250,230000
else:
    assert mass_lb>43 and mass_ub<66 and waste<B('.47') and c<B('48.78')
    assert Bmin>B('0.00000025') and Acoef<131 and ratio<6000000 and Q.log()/theta<B('-.04002')
    n,cap=630,6000000
assert cap*(-theta*n).exp()<B('.87')
print('ROUNDED BOUNDS PASS')
