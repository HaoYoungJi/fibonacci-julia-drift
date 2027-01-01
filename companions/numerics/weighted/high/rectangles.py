"""Certify the polygon inclusions by intersecting rectangles with each polygon.
Only the portion above the lower affine boundary matters.
"""
from boundaries import exact,Q
from base import *
ctx.prec=185
def edge(A,D,name):
    x0,y0=map(Q,A);x1,y1=map(Q,D)
    top=Q('3.1415')
    assert Q('-2.925')<=x0<x1<=Q('1.31') and 0<y0<top and 0<y1<top
    line=lambda x:y0+(x-x0)*(y1-y0)/(x1-x0)
    def test(x,y):
        # compare distances to real centers, avoiding r^2 cancellation
        w=C(x,y).exp()
        if name=='S':return w.real<R('-.41')
        if name=='0':
            lo,hi,t1,t2=map(R,['.053','2.97','4.38','5.65'])
        else:
            lo,hi,t1,t2=map(R,['-.00576','3.294','-1','4.37'])
        u=1/C(x,y)-B;T=k*(u.real**2-u.imag**2)
        out1=abs(2*w-(lo+1))>1-lo or T<t1
        out2=abs(2*w-(hi+1))>hi-1 or T<t2 or u.real<0
        return out1 and out2
    def rec(a,b,u,v,n):
        u=max(u,min(line(a),line(b)))
        if u>v:return 0
        if test(exact(a).union(exact(b)),exact(u).union(exact(v))):return 1
        assert n<58
        if b-a>v-u:
            m=(a+b)/2
            return rec(a,m,u,v,n+1)+rec(m,b,u,v,n+1)
        m=(u+v)/2
        return rec(a,b,u,m,n+1)+rec(a,b,m,v,n+1)
    return rec(x0,x1,min(y0,y1),top,0)
def testpolys():
    for name,pts in zip('01S',(data.edges0,data.edges1,data.edgesS)):
        print('polygon',name,'retained rectangles',sum(edge(a,b,name) for a,b in zip(pts,pts[1:])))
if __name__=='__main__':testpolys()
