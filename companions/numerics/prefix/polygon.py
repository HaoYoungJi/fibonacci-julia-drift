from setup_grid import *
ctx.prec=144
assert L>=34
# Cauchy on |w|=.91 using the global anti-Pick extension.
assert inv(B('.91'))<1/lam**2 and inv(B('-.91'))>-1/lam
assert rho.exp()*B('1.10')<60
rad=B('.62')
assert eps*(rad/R)**n0+60*(rad/B('.91'))**(n0+1)/(1-rad/B('.91'))<B('1e-8')
centerpol=[B(1)]+x[2:]
assert sum(abs(y)*i*(rad/R)**(i-1)/R for i,y in enumerate(centerpol) if i)<8
def polygon(t):
    # Pre-computed support bounds for equally spaced outward normals.
    N=2048
    points=[]
    for i in range(N):
        z=t*C(B(2*i+1,1)/(2*N)).exp_pi_i()
        w=phi(z); assert abs(w)<rad
        u=P(centerpol,w.mid()/R)
        points.append([u.real,-u.imag,8*abs(w-w.mid())+B('1e-8')])
    N1=20
    dirs=[(j*B.pi()/N1) for j in range(1,N1)]
    m=M([[y.cos(),y.sin(),1] for y in dirs]); z=m*M(points).transpose()
    return [(m[i,0],m[i,1],max(t.upper() for t in row)) for i,row in enumerate(z.tolist())]
if __name__=='__main__':
 for t in (r0,r0/alpha):
    vals=polygon(t); print([w.str(5) for v,y,w in vals][::3])
