from main import *
assert L>=18
ctx.prec=256
ctx.cap=n0+1
z1=phi(B(1))/R
m=P([B(1)]+x[2:],z1+S([0,1]))
d0=B('.138' if L<=38 else '.102' if L<=56 else '.092')
assert z1+d0<B('.99')
gain=abs(m[1])-sum(abs(m[j])*j*d0**(j-1) for j in range(2,n0+1))
lim=B('1.4')*Z.exp()
assert gain>1 and abs(m[0])+eps+a*lim<gain*d0,(gain,d0,lim,a)
u=R*(z1+C(B(0,d0),B(0,d0)))
h=inv(u)
assert h.real>B('.15') and abs(h)<4
ctx.cap=57
m[0]=B(0)
z=S([0,1])
g=s+L*inv(R*(z1+m.reversion()(a*z))).log()
# z1: centre for the shifted polynomial. The shift has a residual at most 1e-21.
assert abs(P([B(1)]+x[2:],z1))<B('1e-21')
assert abs(Dphi(B(1),R*z1))>0
# For the inverse psi we can differentiate at every point of this box.
den=l0*(1-u)**2+l0*l0*(1+u)**2
assert abs(4*R*l0*(1+l0)*(1-u*u)/(den*den))<50
error=B(0,200*B('1.4')**(-57)/(1-1/B('1.4'))+B('1e-14'))
G=g.coeffs()
assert len(G)==57
print('push',L,error,flush=True)
