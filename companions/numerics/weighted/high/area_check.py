"""Second certificate for G and the density test. Fejer interpolatory rule.
Coordinates are a_j=f_j/(j+1)^2, so |a_j|<=1. No 0.6 rescaling.
"""
from base import *
def groups():
    for pts in (data.edges0,data.edges1,data.edgesS):
        bot=[C(R(x),R(y)) for x,y in pts]
        top=R('3.1415')
        assert all(0<z.imag<top for z in bot)
        assert all(a.real<b.real for a,b in zip(bot,bot[1:]))
        yield bot+[C(bot[-1].real,top),C(bot[0].real,top),bot[0]]

def fejer(n):
    nodes=[]
    for j in range(n):
        a=R(2*j+1)/(2*n)
        x=(pi*a).cos()
        w=2*(1-sum(2*(2*k*a*pi).cos()/(4*k*k-1) for k in range(1,n//2+1)))/n
        assert w>0 and abs(x)<1
        nodes.append((x,w))
    # Positivity/exactness follow analytically; enclosures also checked.
    for j in range(n):
        val=sum(w*x**j for x,w in nodes)
        assert abs(val-(0 if j%2 else R(2)/(j+1)))<R('1e-22')
    return nodes

# Enclose e^(z/2), map the disk exactly by the fractional linear map
# v^2 = -3 + 9.6/(3.4-w), then bound |(v-1)/(v+1)| directly.
def safe(z,r,limit):
    w=(z/2).exp()
    e=abs(w)*((r/2).exp()-1)
    a=e34-w
    den=abs(a)**2-e**2
    if not den>0:return False
    center=R('9.6')*a.conjugate()/den-3
    rad=R('9.6')*e/den
    if not (center.real>rad or abs(center.imag)>rad):return False
    hi=abs(center)+rad
    re=(abs(center.imag)-rad)/(2*hi.sqrt())
    b=(abs(center)-rad+center.real-rad)/2
    if b>0:re=re.max(b.sqrt())
    return 2*re>(1+hi)*(1-limit*limit)/(1+limit*limit)
def panels(expansion,limit):
    def recurse(a,b,n):
        z=(a+b)/2
        r=expansion*abs(a-b)/2
        good=True
        for j in range(11):
            if not safe(z,r,limit):
                good=False;break
            if j==10:break
            assert abs(z)+r<200 and z.real+r<12
            d=abs(z-s)
            den=1-R('.057')*(z.real+r).max(0)
            if not (d>r and den>0):good=False;break
            if not (d-r>R("1e-9") and den>R(".3")):good=False;break
            r=-(1-r/d).log()+R('.032')*r/den**2+R("1e-25")
            w=p(z);assert abs(w.imag)>0
            z=w.log()
        if good:yield (a,b)
        else:
            assert n<24
            c=(a+b)/2
            yield from recurse(a,c,n+1)
            yield from recurse(c,b,n+1)
    for pts in groups():
        for a,b in zip(pts,pts[1:]):yield from recurse(a,b,0)

def curve(n,pieces):
    nodes=fejer(n)
    for a,b in pieces:
        for x,weight in nodes:
            slope=(b-a)/2
            z=a+(1+x)*slope
            for level in range(11):
                t,dt=diskpair(z)
                assert abs(t)<R('.75') and abs(z.imag)<pi
                yield t,weight*L*R('4.8')**2*dt*slope
                if level<10:
                    val,der=pair(z);assert abs(val.imag)>0
                    z,slope=val.log(),slope*der/val

def stationary():
    # Different iteration order. sign=+1 uses m; sign=-1 uses m+ell/2.
    ext=0;tests=0;shifts=0
    assert len(data.xs)==len(data.coeff) and all(len(row)==len(data.ys) for row in data.coeff)
    for row,x in zip(data.coeff,data.xs):
        for weight,y in zip(row,data.ys):
            assert weight>=0
            if weight==0:continue
            tests+=1
            z=C(R(x),R(y)); w=R(weight)*R('4.8')**2/1000
            t,d=diskpair(z)
            yield t,-w*abs(d)**2
            ext+=1
            for m0 in range(-5,6):
                for j in range(-2,16):
                    for sign in (1,-1):
                        if (j,m0,sign)==(-1,0,1):continue
                        h=z+C(0,2*m0*pi)-rho*(j+2-sign)
                        u,du=pair(h)
                        assert abs(u.imag)>0
                        b=u.log()-rho
                        jac=du/u
                        if sign<0:
                            v,dv=pair(b)
                            assert abs(v.imag)>0
                            b=v.log();jac*=dv/v
                        # Fixed list, independent of the midpoint or parameters
                        shift=(j,m0,sign)==(-2,0,1) and (x,y) in {
                            ('-2.5','.5'),('-2.5','1'),('-2.5','1.6'),('-2.5','2'),('-2.5','2.6'),
                            ('-1.8','1.6'),('-1.8','2'),('-1.15','1'),('-1.15','1.6')}
                        if j<0:
                            assert (b.real<R('-3.144')) if shift else (b.real>R('-3.096'))
                        if shift:
                            b=b+rho;shifts+=1
                        for step in range(1 if j>=0 else 8):
                            if step:
                                u,du=pair(b);assert abs(u.imag)>0
                                b=u.log();jac*=du/u
                            assert 0<abs(b.imag)<pi
                            t,dt=diskpair(b)
                            ext+=1
                            yield t,w*abs(dt*jac)**2
    print('PF tests, total, shifts',tests,ext,shifts)
    assert (tests,ext,shifts)==(36,25092,9)
def assemble(stream,G=True,Dmax=60):
    # G_ij=(i+1)(j+1)^2 Im int conjugate(t^(i+1)) t^j dt
    # F_ij=(i+1)^2(j+1)^2 Re sum w conjugate(t^i) t^j
    a=[];b=[];mat=RM(Dmax+1,Dmax+1);err=R(0);count=0;radius=R(0)
    def collect():
        out=CM(a).transpose()*CM(b)
        return out.imag if G else out.real
    for t,w in stream:
        count+=1
        r=abs(t).upper()
        assert r<R('.75')
        radius=radius.max(r)
        g=1-r
        first=(Dmax+2)
        # Exact Taylor majorants, not a common ratio bound
        sf=(1+r)/g**3;sa=r/g**2
        ef=r**(Dmax+1)*(first**2/g+(2*first+1)*r/g**2+2*r*r/g**3)
        ea=r**(Dmax+2)*(first/g+r/g**2)
        err+=abs(w)*(sf*ea+sa*ef if G else 2*sf*ef)
        powers=[C(1)]
        for j in range(Dmax):powers.append(powers[-1]*t)
        powers=tuple(powers)
        a.append([(w*t.conjugate() if G else w)*u.conjugate() for u in powers])
        b.append(powers)
        if len(a)>=512:
            mat+=collect(); a=[];b=[]
    if a:mat+=collect()
    mat=RM([[(i+1)**(1 if G else 2)*(j+1)**2*v for j,v in enumerate(row)] for i,row in enumerate(mat.tolist())])
    mat=(mat+mat.transpose())/2
    print('G' if G else 'F','nodes',count,'max |t|',radius.str(9),'entry 00',mat[0,0].str(12),'truncation',err.str(8),flush=True)
    return mat,err

def area(n=58,Dmax=60):
    ctx.prec=144
    expand=R('2.8');limit=R('.97');inner=R('2.3')
    pieces=list(panels(expand,limit))
    C0=L*R('4.8')**2*(limit/(expand-inner))*limit*(1+limit)/(1-limit)**5
    quadr=4*C0*len(pieces)*11/inner**n/(1-1/inner)
    assert quadr<R('.00001')
    print('Fejer panels',len(pieces),'order',n,'analytic quadrature error',quadr.str(8),flush=True)
    G,eg=assemble(curve(n,pieces),True,Dmax)
    F,ef=assemble(stationary(),False,Dmax)
    return G,F,quadr+eg+R('.95')*ef
if __name__=='__main__':
    check()
    area()
