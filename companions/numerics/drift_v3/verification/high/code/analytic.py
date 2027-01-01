"""A posteriori validation in a disk for Buff's inverse equation.
python-flint 0.6.0. All the checks below use Arb balls.
"""
from pathlib import Path
from flint import arb as B, acb as C, arb_mat as M, arb_series as S, ctx
import os
L=int(os.environ['DEG'])
assert L in (64,128)
ctx.prec=512
n0=200 if L==64 else 300
root=Path(__file__).resolve().parent
here=root.parent/str(L)
R=B('0.56' if L==64 else '0.655')
r0=B('3.836142836471477580' if L==64 else '4.011024420196160456').mid()
l0=(-r0*2/L).exp().mid()
def inv(w):return 4*w/(l0*(1-w)**2+l0*l0*(1+w)**2)
def phi(t):
    a=(1+l0*t).sqrt()
    b=(1-l0*l0*t).sqrt()
    return (a-b)/(a+b)
def Dphi(t,w):
    return (1-w*w)*(l0/(1+l0*t)+l0*l0/(1-l0*l0*t))/4
def P(c,w):
    y=c[-1]
    for x in c[-2::-1]:y=y*w+x
    return y
def diff(c):return [x*i for i,x in enumerate(c)][1:]
def data(x):
    # variable w=R z, coefficients of U in z, c0 fixed to 1
    rho,s,*c=x
    e=rho.exp()
    c=[B(1)]+c;d=diff(c)
    z=S([0,1])
    t=-(-rho*2/L).exp()*inv(R*z)
    u=phi(t)/R
    Y=S(c)(u)
    b=((Y.log()-s)/L).exp()
    v=phi(b)/R
    D=e*P(d,v)*Dphi(b,R*v)*b/(L*R)
    H=D/Y
    F=e*P(c,v)
    Dr=F-H*S(d)(u)*Dphi(t,R*u)*t/(L*R/2)
    Ds=-D
    return c,F,Dr,Ds,e,H,u,v
def mat(x):
    n=len(x)-2;ctx.cap=n+1
    c,F,Dr,Ds,e,H,u,v=data(x)
    z1=phi(B(1))/R
    err=[F[i]-c[i] for i in range(n+1)]+[P(c,z1)]
    j=[[Dr[i] for i in range(n+1)]+[0],[Ds[i] for i in range(n+1)]+[0]]
    a,b=H,e
    for k in range(1,n+1):
        a=a*u;b=b*v
        y=a+b
        j.append([y[i]-int(i==k) for i in range(n+1)]+[z1**k])
    return M(j).transpose(),M([[t] for t in err])
def norm(a):return max(abs(t).upper() for t in a)
def fit(n):
    src=(root/f'p{L}_b.txt').read_text().split()
    x=[B(t).mid() for t in src[:2]]+[(B(t)*R**i).mid() for i,t in enumerate(src[3:],1)]
    x=x[:n+2]+[B(0)]*(n+2-len(x))
    for i in range(5):
        A,b=mat(x)
        print(i,'resid',float(norm(b)),'rad',float(max(t.rad() for t in b)),flush=True)
        if norm(b)<B('1e-52'):break
        y=A.mid().solve(b.mid())
        x=[(u-v).mid() for u,v in zip(x,y)]
    (here/f'center{n}.txt').write_text(''.join(t.str(120,radius=False)+'\n' for t in x))
def center(n):
    return [B(t).mid() for t in (here/f'center{n}.txt').read_text().split()]
if __name__=='__main__':
    import sys
    fit(n0)
