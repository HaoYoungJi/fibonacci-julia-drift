"""Uniform bounds relative to projected area. The row tests must also pass."""
from grouped import B,L,M,rho,Q,theta,data,ctx
if not __debug__:raise RuntimeError('Assertions required')
lam=(-2*rho/L).exp()
assert lam*theta.exp()<1
vmin=min((w*(-B(2*(i+1))/(L*(M<<l))).exp()).lower() for (i,j,l,p),w in data.items())
vmax=max((w*(-B(2*i)/(L*(M<<l))).exp()).upper() for (i,j,l,p),w in data.items())
assert vmin>0
ratio=vmax/vmin
assert ratio<15000
C=(1-(-2*theta).exp())/(1-Q)
assert C*ratio<16000000
assert (1-lam)/(C*ratio)>B('1e-8')
assert C*ratio/(1-lam)<B('1e8')
assert (-theta).exp()>0
assert rho<B('3.84') and rho>B('3.60')
assert (Q.log()/theta)<-B('.00003125')*L
print('degree',L,'C times ratio',(C*ratio).str(10),'min B',((1-lam)/(C*ratio)).str(10),'upper ratio',(C*ratio/(1-lam)).str(10))
