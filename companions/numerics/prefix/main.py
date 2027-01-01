"""The finite quadratic form. Requires Python with python-flint 0.6.0."""
from setup_grid import *
J=108 if L<=16 else 350 if L<=32 else 790
K=16 if L<=16 else 99 if L<=32 else 142 if L<=56 else 164
ctx.cap=J+1
t=r0*S([0,1])
c=[B(1)]+[v+B(0,eps) for v in x[2:]]+[B(0,eps)]*max(0,J-n0)
p=P(c,phi(t)/R)
v=(om*(p.log()-(A+Z)/2)).tan()/k
w=(v-z0)/(1-z0*v)
def positive():
    ctx.prec=384; ctx.cap=J+1
    h=[B(0)]+[j*(1-lam**j)**(-1) for j in range(1,J+1)]
    cols=[];y=B(1)
    for i in range(1,K+1):
        y=w**i
        cols.append([y[j]*(h[j]/i).sqrt() for j in range(1,J+1)])
    V=M(cols)
    return V*V.transpose()
def check(Q):
    for i in range(K):
        if not Q[i,i]>0:
            print('failed pivot',i,Q[i,i].str(6),flush=True);return False
        for j in range(i+1,K):
            a=Q[i,j]/Q[i,i]
            for m in range(j,K):
                Q[j,m]-=a*Q[i,m]
    return True
if __name__=='__main__':
    mat=positive()
    print('geom',L,lam.str(6),beta.str(9),W(B(1)).str(8),'Q11',mat[0,0].str(9),mat[K-1,K-1].str(9),flush=True)
    if L<=16:
        tail=(sig**(-2*(J+1))+rmax**(2*(K+1)))/(1-lam)
        z=B({6:'.42',8:'.58',10:'.70',12:'.80',14:'.90',16:'.98'}[L])
        D=M([[(z-tail)*int(i==j)-mat[i,j] for i in range(K)] for j in range(K)])
        assert check(D)
        print('PASS',L,z.str(5),tail.str(7))
