"""Outward-rounded tests for the depth bounds in depth.tex.
Dependency: python-flint 0.6.0. No fitted input or orbit data needed."""
from flint import arb as B, ctx
ctx.prec = 192
if not __debug__: raise RuntimeError('Assertions must be enabled')
assert B('2.3').exp() < 1+4*B('2.3')
assert (B('1.01')/32).exp() < 2
assert (B('9.2')/32) < 2
assert 32*(B(65)/63).log() < B('1.01')
def floor(x):
    return int(x.floor().unique_fmpz())
def out(x):
    return x.str(10)
print('All decimal intervals are Arb enclosures.')
for l, cap in [(32,'4.1'), (64,'4.4'), (128,'4.6'), (256,'4.8'), (512,'4.9')]:
    R=B(cap)
    L=(-2*R/l).exp()
    Q=R-(1+4*R/L).log()
    assert Q > 0 and 1/R+ B(2)/l < 1
    D=l*(1-(-Q/l).exp())
    lower0=1+D/(L*(1+D/(4*R)))
    upper0=(l*((2*l+L)/(2*l-L)).log()).exp()
    assert lower0 > upper0
    fraction=(-8*R/l).exp()
    if l>=64: assert fraction > B('0.5')
    if l==512: assert fraction>B('0.926')
    S=l*(1+L/(l*(1+L/B('9.2')))).log()
    assert S>0 and S<R
    rad=(-(2*R+B('1.01'))/l).exp()
    delta=(4*(((R-S)/l).exp()-1))**2/(30*rad**2)
    k=l*B(2).log()/(4*R)
    depth=-l*delta.log()/(4*R)
    n=floor(depth)+2
    assert (-4*R*(n-2)/l).exp() > delta
    print('ell',l,'R',R.str(3),'gap',out(lower0-upper0),'S',out(S))
    print('  lower bound on a3/P',out(fraction),'balanced n >=',floor(k)+2)
    print('  upper bound on gamma/P',out(delta),'n-1 >',out(depth),'necessary n >=',n)

# Uniform cap rho < 6 for all even ell >= 32.
q0=6-(1+24*(B(12)/32).exp()).log()
D0=32*(1-(-q0/32).exp())
assert q0>0 and 1+D0/(1+D0/24) > B('1.01').exp()
assert 32*((B('1.01')/32).exp()-1)<B('9.2')
assert B(4)*2/(1+2)**2 > B('0.5')
print("Uniform rho < 6 check passed.")
