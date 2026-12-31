"""Independent verification via mixed derivatives of G(G(x)).

No imports of initial, encl, or proof. Only input data from the older certificate.
Decimal strings give ball enclosures. There are no random points.
"""
from flint import arb as R,arb_series,ctx
from audit_data import cs,er
if not __debug__: raise RuntimeError("Run with assertions enabled")
ctx.prec=185
ctx.cap=6

def ball(l,h):
    return R(l).union(R(h))
def pm(x):
    return R(0,abs(x).upper())

def inverse_check():
    # Different chi formula, derive p and take the logarithmic derivative
    # of 1/p'(z) with the operator (1/p'(z)) d/dz.
    r=R('.04')
    assert R('2.15')/R('17.8')/(1+(1-R('2.15')/R('17.8')).sqrt())**2<r
    assert R('71.2')*r**19*(19-18*r)/(1-r)**2*24*256<R('1e-15')
    out=[]
    def point(z):
        zz=arb_series([z,1])
        chi=zz/R('17.8')/(1+(1-zz/R('17.8')).sqrt())**2
        p=1-sum((R(cs[j])+pm(R(er[j])))*chi**j for j in range(1,19))
        p=arb_series([p[j]+pm(R('1e-15')) for j in range(5)])
        u=1/p.derivative()
        assert u[0]<0
        n=u.derivative()
        np=n.derivative()*u
        npp=np.derivative()*u
        assert R('.054')<n[0]<R('.057') and 0<np[0]<R('.001') and abs(npp[0])<R('.001')
        return p[0],n[0],np[0],npp[0]
    assert point(R('-1.85'))[0]>R('2.7') and point(R(1))[0]<0
    for i in range(-3700,2000):
        v=point(ball(i,i+1)/2000)[1:]
        out=[a.union(b) for a,b in zip(out,v)] if out else list(v)
    print("Independent shape enclosures",*[v.str(10) for v in out],flush=True)
    for v in out:print(v.lower().str(12),v.upper().str(12))

# Evaluate G at a moving input 1+t. Arguments with a dot depend
# on the interpolation parameter. G',G'',G''' are x derivatives.
def jet(t,dt):
    n=ball('.054','.057')
    s=ball(0,'.001')
    ss=pm(R('.001'))
    beta=R('.05')
    h=(t*n).exp()
    G=(-(t+t*t*n/2+t**3*n*n/6+pm(t**4*R('.000010')))).exp()
    L=t+pm(beta*t*t/2)
    dQ=-t*t/2-n*t**3/3+pm(t**4*R('.00046'))+pm(t**3*beta*R('.19'))
    dn=1+pm(beta*t)+s*dt
    ds=pm(beta)+ss*dt
    dG=G*(dQ-h*dt)
    dh=h*(L+n*dt)
    d=-G*h
    dd=-dG*h-G*dh
    N=n-h
    dN=dn-dh
    Np=s-n*h
    dNp=ds-dn*h-n*dh
    l=dd/d
    Sch=Np-N*N/2
    dSch=dNp-N*dN
    return G,d,N,Sch,dG,l,dN,dSch

def compare(q):
    # Compute moved derivatives directly rather than differentiating
    # the composition's nonlinearity in expanded form.
    X,d,N,F,dX,l,dN,dF=jet(-q,R(0))
    A,e,B,G,dA,h,dB,dG=jet(X-1,dX)
    D=d*e
    b=N+d*B
    S=F+d*d*G
    return A,D,b,S,dA,l+h,dN+d*(l*B+dB),dF+d*d*(2*l*G+dG)

def large(q):
    A,D,b,S,dA,dl,db,dS=compare(q)
    w=1-A
    u=q*D/w
    assert 0<u<1 and 0<D<1
    assert R('.14')*q**3<A-1+q<R('.22')*q**3
    assert 1-u>R('.24')*q*q and 0<q*b<R('4.6')*(1-u)
    assert -7*(1-u**2)<q*q*S<0 and 12*q**3+14*u*u*q*b<31*(1-u**3)
    assert q*abs(db)+R('4.6')*u*abs(dl)+11*u*abs(dA)/w<5*(1-u)
    assert q*q*abs(dS)+14*u**2*abs(dl)+31*u**2*abs(dA)/w<8*(1-u**2)
    if not q<R('.96'):assert abs(dA)<R('.026')
def walk(i,j,den):
    try:
        large(ball(i,j)/den)
        return 1
    except AssertionError:
        if den>=10**8:raise
        return sum(walk(i*3+k,i*3+k+1,den*3) for k in range(3))

def small():
    for i in range(120):
        A,D,b,S,dA,dl,db,dS=compare(ball(i,i+1)/960)
        assert -R('1.17')<S+b*b/2<-R('.95') and abs(dS)<R('.24')
    for i in range(140,150):
        A=compare(1-ball(i,i+1)/10000)[0]
        assert R('.18')<A<R('.19')
    r=R(1)/8
    assert R('.475')*(1-R('.475')*r*r/2)>R('.47')
    assert R('.47')-R('.195')>R('.27499')
    # Reduce this bound to .27499 in the checks below for rounding.
    t=R('.27499')
    assert R('1.17')<R('4.6')*t and R('1.19')<7*t*(2-t*r*r)
    assert 12*r+14*R('1.17')<31*t*(3-3*t*r*r)
    den=1-R('.195')*r*r
    assert R('.25')+R('4.6')*R('.125')+11*R('.042')/den<R('1.30')<5*t
    assert R('.24')+14*R('.125')+31*R('.042')/den<R('3.31')<8*t*(2-t*r*r)

def scalars():
    assert (R('.057')*R('1.7')).exp()<R('1.103')
    assert R('1.103')*R('.057')**3/24<R('1e-5')
    assert R('1.103')*R('.057')**2/8<R('.00046') and R('1.103')/6<R('.19')
    assert (1-R('.054')/2+R('.057')**2/6+R('.000010')).exp()<R('2.7')
    assert R('.001')+R('.001')*R('.057')+R('.057')*R('1.103')**2<R('.072')
    assert R('.001')+R('.057')**2/2+R('1.103')**2/2<R('.613')
    assert R('.072')*(1+R('2.7')**3)+2*R('2.7')**2*R('.95')*R('.613')<12
    assert 1/R('.78')**2-1<R('.65') and 3*R('.23')>R('.66')
    assert 1-1/(-R('.015').log())>R('.76')
    I=R('.176')*5/R('.81')+R('.026')*(R('.176')*R('4.6')/R('.81')).exp()/R('.164')
    assert I<R('1.53')<3*R('.76')
    q=R('.959')
    a=R('.015')
    assert a*(R('4.6')/q+R('.041')*11/q**2)<R('.08')
    assert a*a*(14/q**2+R('.041')*31/q**3)<R('.0038')
    assert a*5/q<R('.079') and a*a*8/q**2<R('.002')
    value=20*(R('.0038')*3+R('.002')+R('.057')*R('.319'))
    print("log I variation",I,"contraction majorant",value)
    assert value<R('.64')
if __name__=="__main__":
    scalars()
    inverse_check()
    small()
    print("Ternary subdivision count",sum(walk(i,i+1,40) for i in range(5,40)))
    print("PASS. Independent real comparison, conditional on coefficient input.")
