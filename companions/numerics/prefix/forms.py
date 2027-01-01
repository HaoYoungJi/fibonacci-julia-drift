from patches import *
import time
def integrate(rows,na):
    nr=len(rows)
    # Union of level intervals, grouped with the same angular end points.
    edges={}
    for idx,row in enumerate(rows):
        for i,j,cnt in row:
            for h,v0 in ((i,-cnt),(j,cnt)):
                edges.setdefault(h,[]).append((idx,v0))
    ang=M([[B(j)/na if k==0 else (B(j*k)/na).sin_pi()/(B.pi()*k) for j in edges] for k in range(K)])
    coef=M(len(edges),nr)
    for j,lst in enumerate(edges.values()):
        for i,w0 in lst:coef[j,i]+=w0
    rad=M([[((rr*B(i+1)/nr)**p-(rr*B(i)/nr)**p)*2/p for p in range(2,2*K+1)] for i in range(nr)])
    T0=ang*coef*rad
    return M([[(B((j+1)*(i+1))).sqrt()*T0[abs(i-j),i+j] for i in range(K)] for j in range(K)])
def solve(n,alpha=B('.99')):
    st=time.time()
    rows=radrow(n,2*n)
    print('grid',n,'seconds',round(time.time()-st,3),flush=True)
    Y=integrate(rows,2*n)
    mat=positive()
    eta=B('.015')
    epsP=B('.002')
    tailH=(1+1/epsP)*rmax**(2*(K+1))/(1-lam)+(1/eta-1)*(2*nb+1)*rr**(2*(K+1))
    tail=sig**(-2*(J+1))/(1-lam)
    print('tail, high, m11, H11',*[i.str(6) for i in [tail,tailH,mat[0,0],Y[0,0]]],flush=True)
    D=M([[(alpha-tail)*int(i==j)-(1+epsP)*mat[i,j]+(1-eta)*Y[i,j] for i in range(K)] for j in range(K)])
    print('secs',time.time()-st,flush=True)
    assert tail+tailH<alpha
    assert check(D)
    print('PASS',L,n,flush=True)
if __name__=='__main__': solve(int(os.environ['GRID']))
