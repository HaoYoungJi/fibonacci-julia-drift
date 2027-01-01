from validate import *
rho=x[0]+B(0,eps)
s=x[1]+B(0,eps)
lam=(-2*rho/L).exp()
a=(-rho).exp(); x0=a*(-s).exp(); alpha=lam.sqrt()
def U(t):
    z=phi(t)/R
    assert abs(z)<1,(z,t)
    return P([B(1)]+x[2:],z)+B(0,eps)
# u(y)=a y^L on (0,1); this is decreasing in y after subtraction.
lo,hi=B(0),B(1)
for j in range(60):
    y=(lo+hi)/2
    gap=(-s).exp()*U(y)-y**L
    if gap>0:lo=y
    else:
        assert gap<0
        hi=y
r=lo.union(hi); b=r**L
A=(a*b/x0).log();Z=(b/x0).log();E=U(-r).log()
assert A<0<E<Z
