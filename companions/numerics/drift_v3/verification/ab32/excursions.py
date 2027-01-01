"""Scalar part of the degree 32 excursion certificate. Run after base/replay.py.
All bounds use Arb. The printed midpoints are not used in any comparison."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'base'))
from verifycells import data, Q, rho, B, ctx, M
if not __debug__: raise RuntimeError("Enable assertions")
assert 96 <= ctx.prec <= 384 and M == 24
assert len(data) == 9826 and abs(Q-B('0.977')) < B('1e-25')
theta=B(1)/10
lam=(-rho/16).exp()
beta=lam*theta.exp()
area=2*B.pi()*rho
c=(1-(-2*theta).exp())/(1-Q)
assert 0<beta<1 and lam<B('.8')
print('Arb precision',ctx.prec)
def show(label,x):
    print(label,x.str(14))
def posup(x):
    return max(B(0), x.upper())
mass_ub=B(0)
mass_lb=B('2.18')*area
waste=B(0)
for (i,j,level,p),W in data.items():
    t=M<<level
    xlo=B(i)/t
    xhi=B(i+1)/t
    assert xlo>B(-7) and xhi<=B(4)/3+B('1e-22')
    # Check the sharp rational endpoints by integer inequalities too.
    assert 3*(i+1)<=4*t and i>=-7*t
    size=B(2)/t**2 # Include reflection. Charging the full top row is conservative.
    H=W/10**10
    assert H>B('.98')*(xhi/16).exp()
    mass_lb-=posup(B('2.18')-H)*size
    mass_ub+=H*size
    if p==0:
        waste+=posup(H-120*(xlo/16).exp())*size
zlo=area*(-B(7)/16).exp()
zhi=area*(B(1)/12).exp()
assert mass_lb>B('29.93') and mass_ub<B('58.23') and waste<B('2.472')
assert zlo>B('14.5') and zhi<B('24.5')
assert c<B('7.882')
for key,val in [('lambda',lam),('beta',beta),('C',c),('log area',area),
                ('Z lower',zlo),('Z upper',zhi),('H lower',mass_lb),
                ('H upper',mass_ub),('excess upper',waste)]:
    show(key,val)
# E is the event of a strictly negative future, up to a null set.
# Y=int_E H, Y >= int H / c, J=int_E exp(x/16) >= (Y-waste)/120.
ylo=mass_lb/c
assert ylo>waste
jlo=(ylo-waste)/120
Bmin=(1-lam)*jlo/zhi
Acoef=beta**3*c*mass_ub/(B('.98')*zlo)
ratio=beta**3*c/(B('.98')*(1-lam))*120/(1-waste/ylo)
for key,val in [('Y lower',ylo),('J lower',jlo),('B lower',Bmin),
                ('A exponential prefactor upper',Acoef),
                ('ratio exponential prefactor upper',ratio)]:
    show(key,val)
assert Bmin>B('0.00009')
assert Acoef<23
assert ratio<9600
assert Q.log()/theta<B('-.2326')
for n, cap in [(92,'0.971'), (100,'0.436'), (120,'0.059'), (150,'0.003')]:
    bound=9600*(-n*theta).exp()
    assert bound<B(cap)
    show('rounded ratio bound N='+str(n),bound)
print('SCALAR PASS')
