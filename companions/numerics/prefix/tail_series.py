"""Independent check of the limiting error at A=11/100."""
from flint import arb as B, ctx
from math import comb
if not __debug__: raise RuntimeError("Assertions required")
ctx.prec=180
x=B(11)/100
z=(-2*x).exp()
value=B(0)
for k in range(1,101):
    value+=B.pi()*(2*k-1)*(B(comb(2*k,k))/4**k)**2*z**(2*k+1)
err=2*z**203/(1-z*z)
assert value>B('1.84513') and value+err<B('1.84515')
assert B('8.15')-2*B.pi()-value-err>B('.021')
print('Series',value.str(15),'tail <',err.upper().str(5))
