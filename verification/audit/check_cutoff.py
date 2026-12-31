"""Elementary constants in Appendix E.3. All comparisons use rational arithmetic."""
from fractions import Fraction as F
from math import comb
if not __debug__:
    raise RuntimeError("Enable assertions")
R=F(167,100)
# (1+x)^2/(1-x)^6 is the generating series for the convolution.
for m in range(8):
    assert comb(m+5,5)+2*comb(m+4,5)+comb(m+3,5)==sum((j+1)**2*(m-j+1)**2 for j in range(m+1))==F((m+2)**5-m-2,30)
# c_(m+2)/c_m <= (3/2)^5 / (1-4^(-4)), m>=2.
assert F(3,2)**5/(1-F(1,4)**4)<8
assert F(34)/(1-F(8,400))<35
assert F(12,2002)/R**2<F(1,400)
assert 420*F(22,7)/(4*R**2)<119
assert (4*119+F(1,2))/4<120
assert F(120,300000)==F(4,10000)
assert 2*F(355,113)-F(815,100)+F(186,100)+F(4,10000)<-F(64,10000)
print("Appendix E.3 constants pass. The two hypotheses in (E.1) are not tested.")
