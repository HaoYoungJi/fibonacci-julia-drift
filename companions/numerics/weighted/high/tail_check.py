"""Second enclosure of the signed area. Pair i with 2i-1 and 2i.
No zeta, digamma or independent infinite sums when j=0.
"""
from base import *
def directions(N=184,Q=1024):
    assert Q>11
    A=R('.38');B2=R('.62')
    assert (B2-A)*27>2*A*B2
    # The x-coefficients include the denominator (j+1) separately.
    unpaired=[R('5.87'),R('7.19'),R('8.42')]+[R('5.62')+i for i in range(4,21)]
    xneg=[R(2*i+5) for i in range(11,Q)]
    xpos=unpaired+[x+d for x in xneg for d in (-A,B2)]
    start=R(2*Q+5)
    # j=0 only. 0 < 2/x-1/(x-.38)-1/(x+.62) < .25/x^2.
    rem=R('.25')*(1/start**2+1/(2*start))
    const=sum(2/x-1/(x-A)-1/(x+B2) for x in xneg)-sum(1/x for x in unpaired)
    const+=R(0).union(rem)
    # For j>=1 use direct sums followed by integral bounds.
    def summands(xs,tails):
        u=[1/x for x in xs]
        vals=list(u)
        res=[None]
        for j in range(1,N):
            vals=[x*y for x,y in zip(vals,u)]
            # sum_{n=0}^infty (v+2n)^(-1-j)
            rest=sum((1/(2*j*v**j)+R(0).union(1/v**(j+1))) for v in tails)
            res.append(sum(vals)+rest)
        return res
    neg=summands(xneg,[start])
    pos=summands(xpos,[start-A,start+B2])
    # Evaluate all angular integrals by the closed beta/gamma formula.
    ga=[None]+[(R(n)/2).gamma() for n in range(1,2*N+4)]
    rows=[]
    for j in range(N):
        row=[]
        for h in range(j+1):
            a=pi*ga[2*j+4]/(2**(j+1)*ga[j+3+h]*ga[j+3-h])
            coef=(const if j==0 else 2*((-1)**h)*neg[j]-pos[j])
            row.append(k**j*a*coef/(j+1))
        rows.append(row)
    print('paired j=0 moment',rows[0][0].str(12),'Q',Q,'tail width at most',(2*rem).str(6))
    return RM([[0 if (i+j)%2 else rows[(i+j)//2][abs(i-j)//2]
                for j in range(N)] for i in range(N)])

def main_terms(N=184,Q=1024,Dmax=60):
    ctx.prec=480;ctx.cap=N+4
    x=S([0,1])
    # coefficients of derivative of primitive 4.8*(j+1)*D(q)^({j+1})
    y=D(x/(1+B*x))
    assert y[0].contains(0)
    # The constant vanishes identically, which also avoids accumulating
    # coefficient radii below the valuation of each power.
    y=S([0]+[y[i] for i in range(1,N+1)])
    power=y;rows=[]
    for j in range(Dmax+1):
        v=power.derivative()*R('4.8')*(j+1)
        assert v.length()>=N and v[j].contains((j+1)**2/R('4.8')**j)
        rows.append([v[m] for m in range(N)])
        power*=y
    P=RM(rows);T=P*directions(N,Q)*P.transpose()
    T=(T+T.transpose())/2
    print('T00',T[0,0].str(12),'T11',T[1,1].str(12))
    return T
def bounds(N=184,Dmax=60):
    # Alternative circles. Use 1024 subarcs spanning the upper half.
    inner=R('1.43');outer=R('1.67')
    assert (k/R('5.87')).sqrt()<inner
    assert outer/(1-B*outer)<3<pi
    assert outer/(1+B*outer)<R('1.17')
    assert (-R(3)).exp()>R('.04') and R('1.17').exp()<R('11.56')
    for r,dm,Jm in [(inner,R('.50'),4),(outer,R('.80'),12)]:
        for j in range(1024):
            a=R(j).union(R(j+1))*pi/1024
            q=r*C(0,a).exp()
            y,dy=diskpair(q/(1+B*q))
            assert abs(y)<dm and abs(R('4.8')*dy/(1+B*q)**2)<Jm
    first=Dmax+2
    r=one/2
    ef=4*r**(Dmax+1)*(first**2/(1-r)+(2*first+1)*r/(1-r)**2+2*r**2/(1-r)**3)
    eq=2700*(inner/outer)**N/(1-inner/outer)
    assert ef+eq<1 and min(Dmax+1,N)>=4
    # b_n >= n+4.87, integral bound after the first term
    u=R('5.87')
    mass=2*u**2*(2*(one/27**3+one/(4*27**2)) +1/u**3+1/(2*u**2))
    assert mass<3
    err=97*mass*(ef+eq)
    print('higher order tail error',err.str(9))
    return err
if __name__=='__main__':
    main_terms()
    bounds()
