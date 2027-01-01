"""Enclose the unknown analytic limit by collocation.

Use conjugation to
keep samples on the upper semicircle and separates the unknown value error
from the perturbation of the argument at every composition.
"""
from flint import arb as R, acb as C, arb_mat as RM, acb_mat as CM, ctx
import audit_data as data
if not __debug__:raise RuntimeError("Assertions required")
ctx.prec=256
O=R(1);T=R('17.8'); r0=R('4.237131360686684');ac=(-r0).exp()
model=list(map(R,data.cs)); target=list(map(R,data.er))
assert len(model)==32 and len(target)==19
def chi_pair(z):
    s=(1-z/T).sqrt()
    # rationalized chi and d/dz
    return z/(T*(1+s)**2),1/(T*s*(1+s)**2)

def basic(z):
    x,dx=chi_pair(z)
    xpow=[C(1)]
    for _ in range(31): xpow.append(x*xpow[-1])
    p=1-sum(c*t for c,t in zip(model[1:],xpow[1:]))
    dp=-dx*sum((n+1)*c*t for n,(c,t) in enumerate(zip(model[1:],xpow)))
    return p,dp

def sample(z):
    h=z-4*r0
    u,du=basic(h)
    assert u.real>0
    v=u.log()-r0
    w,dw=basic(v)
    assert w.real>0
    y=w.log()
    P,dp=basic(y)
    Q,dq=basic(z)
    return [(z,Q,dq),(h,u,du),(v,w,dw),(y,P,dp)]

def linear_part(z,n):
    x,dx=chi_pair(z)
    assert abs(x)<R('.65')
    vals=[C(0)];ders=[C(0)];xp=x
    for k in range(2,n+1):
        ders.append(-k*dx*xp)
        xp*=x;vals.append(-xp)
    # exact geometric formulas for the tails of sum k X^k and its derivative
    X=abs(x).upper();E=O-X
    tail=4*T*X**(n+1)*((n+1)/E+X/E**2)
    dtail=4*T*abs(dx)*X**n*((n+1)**2/E+(2*n+3)*X/E**2+2*X**2/E**3)
    return vals,ders,tail,dtail

def mag(M):
    return RM([[abs(x).upper() for x in row] for row in M.tolist()])

def direct(z,P,D,isH):
    # Bound K=(1-z*xi)^(-1), K^2 about a central value v
    # using K-v = A*t+O(C*t^2), |K-v|^2 <= B*t^2.
    if isH:
        w=(z+4*r0)/(4*r0);den=1-w*R('.3')
        low=1-w.real.max(0)/2
        assert low>0
        v=R('.7')/den
        A=(1-w)/den**2
        C2=abs(A*w)/low
        B=(abs((1-w)/den)/low)**2
        e1=R('.016');e2=R('.030')
    else:
        den=1-R('.0277')*z
        low=1-R('.057')*z.real.max(0)
        assert low>0
        v=1/den; A=z/den**2; C2=abs(A*z)/low
        B=(abs(z/den)/low)**2
        e1=R('.0026');e2=R('.00065')
    p=abs(1-z*v-P)+abs(z)*(abs(A)*e1+C2*e2)
    d=abs(-v*v-D)+2*abs(v*A)*e1+(2*abs(v)*C2+B)*e2
    return p,d

def check(rad='.255',N=27,n=68,m=19,steps=10):
    print('prec',ctx.prec,'grid radius',rad,'upper points',N,'coefficients',n,'preconditioner rank',m)
    data0=[];rows=[];res=[];rem=[];eqtail=[];direct_bds=[]
    jac=[];add=[]
    for j in range(N):
        t=R(rad)*C(0,R.pi()*(2*j+1)/(2*N)).exp()
        z=4*T*t/(1+t)**2
        assert z.imag>0 and abs(z)<33 and z.real<12
        S=sample(z);data0.append(S)
        (z,Q,dq),(h,u,du),(v,w,dw),(y,P,dp)=S
        direct_bds.append([direct(*s,i==1) for i,s in enumerate(S)])
        jac_here=[];upper_here=[]
        for i,item in enumerate(S):
            val,der,e,f=linear_part(item[0],n)
            if i==1:val[0]=-4*du
            jac.extend([val,der]);add.extend([e,f])
            jac_here.append(val);upper_here.append(e)
        # chain rule through the value perturbations, plus change of rho
        R0=-ac*Q
        res.append(P+R0)
        row=[]
        for l in range(n):
            dz,dh,dv,dy=[J[l] for J in jac_here]
            dr=int(l==0)
            dV=dh/u-dr
            dW=dv+dw*dV
            dY=dW/w
            row.append(dy+dp*dY-ac*dz-R0*dr)
        rows.append(row)
        ez,eh,ev,ey=upper_here
        eqtail.append(ey+abs(dp/w)*(ev+abs(dw/u)*eh)+ac*ez)

    A=CM(rows)
    A=RM(A.real.tolist()+A.imag.tolist())
    Rv=RM([[q.real] for q in res]+[[q.imag] for q in res])
    cols=RM([row[:m] for row in A.tolist()])
    inverse=(cols.transpose()*cols).solve(cols.transpose()).mid()
    assert all(x.is_finite() for x in inverse.entries())
    # coordinate functionals are included with evaluations in one matrix
    unit=[[int(i==j) for j in range(n)] for i in range(n)]
    J=CM(unit+jac)
    corr=J*CM(RM(inverse.tolist()+[[0]*(2*N) for _ in range(n-m)]))
    H0=RM([[R('.023')]]+[[4*T*k+(abs(model[k]) if k<len(model) else 0)] for k in range(2,n+1)])
    base=mag(J-corr*CM(A))*H0+mag(corr*CM(Rv))+RM([[q] for q in [0]*n+add])
    amp=mag(corr)
    def cap2(z,r):
        m0=1-R('.057')*(z.real+r).max(0)
        assert m0>0
        return R('.0303')/m0**3
    def logarithm(total,high,U):
        assert total<U.real
        x=total/abs(U)
        assert x<R('.45')
        # tail sum of log(1+t) from degree 2
        excess=x*x/2+x**3/(3*(1-x))
        return x+excess,high/abs(U)+excess
    def improve(B):
        rr=[];hbound=R('.023')
        if B is not None:hbound=hbound.min(B[0,0])
        for i,S in enumerate(data0):
            pbd=[];dbd=[]
            for j,(Z,P,D) in enumerate(S):
                b,d=direct_bds[i][j]
                if j==1:b+=4*hbound*abs(D)
                if B is not None:
                    b=b.min(B[n+8*i+2*j,0])
                    d=d.min(B[n+8*i+2*j+1,0])
                pbd.append(b);dbd.append(d)
            (z,Q,dq),(h,U,du),(v,W,dw),(y,P,dp)=S
            radius=4*hbound
            high=radius*(dbd[1]+radius*cap2(h,radius))
            total=pbd[1]+high
            for j in (2,3):
                X,pc,dc=S[j]
                move,nonlinear=logarithm(total,high,S[j-1][1])
                if j==2:move+=hbound
                new=move*(dbd[j]+move*cap2(X,move))
                high=nonlinear*abs(dc)+new
                total=pbd[j]+move*abs(dc)+new
            ex=hbound.exp()
            high+=ac*(abs(Q)*(ex-1-hbound)+pbd[0]*(ex-1))
            rr.append((high+eqtail[i]+R("1e-28")).upper())
        b=base+amp*RM([[q] for q in rr+rr])
        return RM([[v.upper()] for v in b.entries()])
    b=None
    for i in range(steps):
        b=improve(b)
        print('round',i+1,'rho, c2, c3',*(b[j,0].str(6) for j in range(3)))
    print('final bounds on rho and c2 ... c18')
    for j,lim in enumerate([R('5e-11')]+target[2:]):
        print('rho' if j==0 else 'c'+str(j+1),b[j,0].str(12), 'ratio to target radius', (b[j,0]/lim).str(7))
    assert b[0,0]<R('5e-11') and all(b[j,0]<target[j+1] for j in range(1,18))
    print('PASS. All coefficient enclosures hold.')
if __name__=='__main__':
    import sys
    args=sys.argv[1:]
    if args:check(args[0],*map(int,args[1:]))
    else:check()
