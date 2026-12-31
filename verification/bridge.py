"""Check scalar implications at the points where the arguments are combined.
Requires python-flint. Analytical inequalities and input enclosures are
hypotheses of these comparisons, not outputs of this short script.
"""
from pathlib import Path
import hashlib,sys
if not __debug__:
    raise RuntimeError("Enable assertions")
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder/'certificate'))
from base import R,pi,p,rho,s,tau,k,B,L
assert (folder/'limit/audit_data.py').read_bytes()==(folder/'certificate/audit_data.py').read_bytes()
for line in (folder/'high/CHECKSUMS').read_text().splitlines():
    digest,name=line.split('  ',1)
    assert digest==hashlib.sha256((folder/'high'/name).read_bytes()).hexdigest()
print('Shared coefficient inputs and degree 64/128 verification files agree.')
d=1+(s-tau)/rho
assert R('.88')<d and d<1 and d-R('.85')>R('.03')
assert R('.039')/pi*((1+d)/(5+d)).log()>R('-.027')
assert 2*k*R('.04')**2<R('.039')
assert R('.263')<B and B<R('.264') and k>11 and k<12 and L>R(1)/6
assert p(-R('31.99')).real>19
print('Boundary margins, d =',d.str(13),'p(-31.99) =',p(-R('31.99')).real.str(13))
assert R('8.221')-R('.061')-R('.006612')-R('.000099')>R('8.15328899')
assert R('8.15')-2*pi>R('1.8668')
print('Limit constant lower bound', (R('8.15')-2*pi).str(18))
K=R(10)**1000
# L/C normalization in the finite-degree argument, with C = c_ell*x_0^2.
assert 6*R(10)**(40-1000000)<R(10)**(-100)
assert (1-R(10)**(-100))*(R('8.15')-120/K-R('.01'))>R('8.13')
assert 2*pi+R('.01')-R('8.13')<R('-1.83')
print('Finite-degree drift upper bound in units M_ell/c_ell', (2*pi+R('.01')-R('8.13')).str(18))
for n,t,q,C,drift,tests in [(32,10,'.977',9600,'-.2326',[(92,'.971'),(100,'.436'),(120,'.059'),(150,'.003')]),
                            (64,20,'.995',230000,'-.10025',[(250,'.87')]),
                            (128,40,'.999',6000000,'-.04002',[(630,'.87')])]:
    assert t*R(q).log()<R(drift)
    for depth,upper in tests:
        assert C*(-R(depth)/t).exp()<R(upper)
    print('Degree',n,'rounded bounds and depths verified')
print('PASS. Scalar checks only.')
from fractions import Fraction as Q
# Algebraic exponent checks, complementary to the estimates in the text.
x=Q(1,20)
assert 6*x<Q(1,3) and 20*x==1
for g in [Q(1,128),Q(1,40),Q(1,36),Q(1,24),Q(1,21),Q(499,10000)]:
    assert 0<g<x and 6*g<Q(1,3) and 20*g<1
    J=3*g
    K=2*g
    assert 2*J==3*K and J/2>K/2 and 2*K>K/2
    assert 1-10*K>0
print("Revised exponents checked with strict inequalities.")
# Binomial recurrence, rational telescoping and the inversion factor.
b=Q(1);total=Q(0)
for j in range(256):
    total+=b*b*(Q(1,(4*j+2)**2)-Q(1,(4*j+4)**2))
    b*=Q(2*j+3,2*j+2)
    assert total==Q(1,4)-(b/(4*j+6))**2
assert 6-4==2
print('PASS. Exponent arithmetic and first 256 telescoping partial sums.')
