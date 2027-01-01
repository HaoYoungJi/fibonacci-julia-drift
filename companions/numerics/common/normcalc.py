from row import *
# Reserve in the finite-branch image estimates.
r=B(rr0); k=k0+1; a=r/B('.98')
er=eps0*max(B(1),r/R)**k0+65*a**k/(1-a)
ee=max(er+sum(abs(co[i])*r**i for i in range(P.degree()+1,k)) for r,P,D in polys)
print('value errors',ee)
assert ee<B('1.99e-10')
assert sum(abs(co[i])*r**i for i in range(k0+1)) < B(100)
t=((B('1.65')-s-(J-1)*rho)/L).exp()
w=h*(1+h)*t/(4*(1-h*t))
dphi=(1+w*w)*h*(1+h)/(4*(1-h*t)*(1-h*h*t))
dc=sum(i*abs(co[i])*w**(i-1) for i in range(1,k0+1))+B('1e-11')
assert dphi*dc*t/(1-dc*w)<B('.0399999')
assert max(data.values())<25000*min(data.values())
xmin=min(B(i)/(M<<l) for i,j,l,p in data)
xmax=max(B(i+1)/(M<<l) for i,j,l,p in data)
lam=(-2*rho/L).exp()
assert lam*theta.exp()<1
ratio=max(data.values())/min(data.values())*(2*(xmax-xmin)*scale/L).exp()
budget=(1-(-2*theta).exp())/(1-Q)*ratio/(1-lam)
print('bounds',ratio,budget)
assert budget<3*10**9
print('MARGIN PASS',G,L)
