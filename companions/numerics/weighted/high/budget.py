"""Some scalar margins in Appendix K, checked by rational arithmetic.
These tests check the arithmetic after the analytic reductions.
They do not prove those reductions or the transfer to the polynomial.
"""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Enable assertions")
def p(n):
    return Q(10)**n
pi_up=Q(355,113)
K=p(1000)
kappa=p(-200)
eps=p(-1000)
# Record the integer exponent and test the worst exponents directly.
degree_exponent=1_000_000
assert degree_exponent//3 > 21000+20000+3
assert 2*40000+30+12+600000 < degree_exponent
assert 10002+7 < degree_exponent
# Every occurrence of h_0 in the elementary error budget below
# can be enlarged to this bound.
hmax=5*p(-10000)
assert degree_exponent > 10000
assert (2*p(300)+30)/(2*K)+p(123)*(p(-500)+kappa)<Q(1,1000)
assert 1000*kappa**(-3)*(eps+p(-5000)+(2*K+4)*hmax)<Q(1,1000)
assert p(123-15000)+p(321-30000)<p(-12000)
outer = 11000
inner = 5000
assert outer%2==0 and p(-12000+outer+1)<Q("0.001")
assert p(125+inner-outer//2) + p(322+inner-outer)<Q(1,100)
assert Q("1.056")+Q("0.6")+(K+1)*p(-10000)<2
assert 8*pi_up*K*(2*p(-1900))**2<Q(1,100)
assert p(40-10000)*6<p(-100)
assert (1-p(-100))*(Q("8.15")-120/K-Q("0.01"))>Q("8.13")
assert 2*pi_up+Q("0.01")-Q("8.13")<-Q("1.83")
print("Appendix K scalar margins pass for degree exponent",degree_exponent)
print("The finite integral bound and the starting degree are distinct.")

