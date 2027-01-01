"""Rigorous lower region in polar rectangles in the disk."""
from push import *
ctx.prec=110
Btop=Z.exp()
Bbot=A.exp()
f,g0=U(r0),U(-r0)
D0=(f+g0)/2;R0=(g0-f)/2
D1=(d+e)/2;R1=(e-d)/2
nb=3 if L<=32 else 5 if L<=56 else 8
rr=B('.967' if L<=32 else '.976')
if L>=34:
    from polygon import polygon
    pol1=polygon(r0/alpha)
    pol0=polygon(r0)
    ctx.prec=110
def outside(X,i):
    if i==1:
        if abs(X-D1)>R1:return 1
    elif abs(X-D0)>R0:return 1
    if L<=32:return 0
    a,b=X.real,abs(X.imag)
    POL=pol1 if i else pol0
    # A floating index only selects half-planes for exact tests. Unselected mass is dropped.
    from math import atan2
    xidx=round(6.3662*atan2(float(b.mid()),float(a.mid())-1.1))-1
    for j in (xidx,xidx+2,xidx-2,xidx+4,xidx-4):
        if 0<=j<len(POL):
            c0,s0,h0=POL[j]
            if c0*a+s0*b>h0:return 1
    return 0
err=error+B(0,sum(abs(G[i])*Btop**i for i in range(10,len(G))))
err=C(err,err)
def labels(y):
    # Outside the outer disk at any intermediate time: discard later contributions.
    X=(((k*(y+z0)/(1+z0*y)).atan()/om)+(A+Z)/2).exp()
    n=outside(X,1)
    for i in range(nb):
        if i and not abs(X)<Btop:break
        z=P(G[:10],X)+err
        if not abs(z.imag)<B.pi():break
        X=z.exp()
        if not (z.real>A and z.real<Z):continue
        n+=outside(X,1)+outside(X,0)
    return n
def radrow(nr,na):
    coords=[C(B(2*j+1,1)/(2*na)).exp_pi_i() for j in range(na)]
    allrow=[]
    for i in range(nr):
        row=[]; last=0;start=0
        r=rr*B(2*i+1,1)/(2*nr)
        for j,y in enumerate(coords):
            count=labels(r*y)
            if count!=last:
                if last:row.append((start,j,last))
                start=j;last=count
        if last:row.append((start,na,last))
        allrow.append(row)
    return allrow
