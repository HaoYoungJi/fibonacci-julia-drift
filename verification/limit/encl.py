from flint import arb as R, ctx
ctx.prec=110
def box(l,h):
 l=R(l) if isinstance(l,R) else R(str(l));h=R(h) if isinstance(h,R) else R(str(h));return l.union(h)
def sym(x):return R(0,abs(x).upper())
def mag(x):return abs(x).upper()
def check(q,verbose=False):
 # x=1-q in [0,1], g=exp(Q), a=g(g(x)); n=Q''/Q'
 n=box('.054','.057');s=box('0','.001');ss=box('-.001','.001')
 def geom(t):
  # t is argument minus one
  b=(n*t).exp()
  return (-(t+t*t*n/2+t**3*n*n/6+sym(mag(t)**4*R('.000010')))).exp(),b
 u,h=geom(-q)
 t=u-1
 a,k=geom(t)
 d=-h*u;e=-k*a
 B=n-h; C=n-k
 D=d*e
 b=B+d*C
 z=1-a
 # Schwarzian of Q and g
 S=s-n*n/2
 M=S-k*k/2
 SA=S-h*h/2+d*d*M
 Bp=SA+b*b/2
 # scaled change h0=1 and slope=beta
 beta=R('.05')
 def delta(t,h):
  # delta log|Q'|, delta Q, delta N, delta Sg
  dn=1+sym(beta*mag(t))
  l=t+sym(beta*t*t/2)
  dq=-t*t/2-n*t**3/3+sym(mag(t)**4*R('.00046')+beta*mag(t)**3*R('.19'))
  return dq,l,dn-h*l,sym(beta)-n*dn-h*h*l
 U,L,C1,E=delta(-q,h)
 V,N,H,F=delta(t,k)
 da=a*(V-k*u*U)
 dl=L+U+V+N+C*u*U
 db=C1+d*((L+U)*C+H+(s-n*k)*u*U)
 ds=E+d*d*(2*(L+U)*M+F+(ss-n*s-n*k*k)*u*U)
 return (a,D,b,Bp,SA,da,dl,db,ds)
