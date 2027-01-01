"""Scalar bounds in Sections 1 and 4 of the addendum."""
from flint import arb as B,ctx
from fractions import Fraction as Q
ctx.prec=144
if not __debug__:raise RuntimeError('Enable assertions')
r=B('5.5')
assert r-(1+4*r).log()-2*r/34>2
assert (B(34)/33)**34< B('2.77')
assert 1+B(2)/(1+2/(4*r))>B('2.82')
assert Q(16,5)-Q(11,4)==Q(9,20)
pi=B.pi()
eta=B(1)/1000
c=B(5)/36
assert pi**2/72<c and B(1)/3-2/pi**2<c
t=B(2)/3
cs=c+2*eta
a=cs/(1-t)
assert 6/(5*pi*pi*cs)<1 and 0<a<1
q=a/t**2*(eta*a)**(-B(1)/256)
assert q<B('.981')
b=B('.981')
assert b*b/(a*a*(1-a)*(1-b))+B(9)/4<500
print('Scalar bounds for angular localization and rho pass.')
