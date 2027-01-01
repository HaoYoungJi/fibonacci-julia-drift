"""A posteriori validation in a disk for Buff's inverse equation.
python-flint 0.6.0. All the checks below use Arb balls.
"""
from pathlib import Path
from flint import arb as B, acb as C, arb_mat as M, arb_series as S, ctx
ctx.prec=384
here=Path(__file__).resolve().parent
R=B('0.5')
import sys, os
L=int(os.environ['FIB_L'])
assert L%2==0 and 32<=L<=80 and __debug__
out=here/str(L)
def setcoord(r0):
    global l0
    l0=(-r0/(L//2)).exp().mid()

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
    t=-(-rho/(L//2)).exp()*inv(R*z)
    u=phi(t)/R
    Y=S(c)(u)
    b=((Y.log()-s)/L).exp()
    v=phi(b)/R
    D=e*P(d,v)*Dphi(b,R*v)*b/(L*R)
    H=D/Y
    F=e*P(c,v)
    Dr=F-H*S(d)(u)*Dphi(t,R*u)*t/((L//2)*R)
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

def center():
    return [B(t).mid() for t in (out/'center.txt').read_text().split()]
def fit(n):
    out.mkdir(exist_ok=True)
    src=(here.parent/'drift32/certified32/center140.txt').read_text().split()
    x=[B(t).mid() for t in src]
    x=x[:n+2]+[B(0)]*(n+2-len(x))
    setcoord(x[0]+B('0.013')*(L-32))
    for i in range(19):
        A,b=mat(x)
        print(L,i,'resid',float(norm(b)),'rho',float(x[0]),'s',float(x[1]),flush=True)
        if i>4 and norm(b)<B('1e-65'):break
        y=A.mid().solve(b.mid())
        x=[(u-v).mid() for u,v in zip(x,y)]
        if i<8:setcoord(x[0])
    assert abs((-x[0]/(L//2)).exp()-l0)<B('1e-10')
    (out/'coord.txt').write_text(l0.str(93,radius=False)+'\n')
    (out/'center.txt').write_text(''.join(t.str(93,radius=False)+'\n' for t in x))
if __name__=='__main__':fit(int(sys.argv[1]))
else:l0=B((out/'coord.txt').read_text().strip()).mid()
