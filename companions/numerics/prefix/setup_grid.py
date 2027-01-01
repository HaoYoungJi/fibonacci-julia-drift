from geometry import *
q=B({6:'.69',8:'.75',10:'.81',12:'.83',14:'.87',16:'.89',18:'.865',20:'.875',22:'.89',24:'.89',26:'.895',28:'.9',30:'.90',32:'.90'}.get(L,'.91'))
beta=b*q; r0=r*q.root(L)
assert beta>a
A=(a*beta/x0).log(); Z=(beta/x0).log()
assert U(r0)>A.exp() and U(-r0)<Z.exp()
t=r0/alpha
d=U(t); e=U(((-s).exp()*U(lam*t)).root(L))/a
assert t>1 and -Z.exp()<d<0<e<Z.exp()
k=B('.87') if L<=16 else B('.85') if L<=24 else B('.84') if L<=32 else B('.81') if L<=54 else B('.795')
om=k.atan()*2/rho
assert ((1+k)/(1-k)).log()/2<om*B.pi()
def T(t):return (om*(U(r0*t).log()-(A+Z)/2)).tan()/k
pc=((T(B(-1))).atanh()+(T(B(1))).atanh())/2
z0=pc.tanh()
def W(t):return (T(t)-z0)/(1-z0*T(t))
rmax=B('.81') if L<=16 else B('.89') if L<=32 else B('.91')
sig=B('1.024') if L<=16 else B('1.01') if L<=32 else B('1.005')
if __name__=='__main__':print('geom',L,beta.str(9),W(B(1)).str(9),W(sig).str(9))
assert -rmax<W(B(1))<0<W(B(-1))<rmax
assert U(r0*sig)>A.exp() and U(-r0*sig)<Z.exp()
assert r0*sig<1 and r0/alpha<1/lam
assert U(-r0*sig)>0 and U(r0*sig)>0
