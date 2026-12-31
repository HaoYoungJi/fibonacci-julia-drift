"""Use exact integer arithmetic to check the central quadratic form."""
from area_check import area
from tail_check import main_terms,bounds
from base import *
from pathlib import Path
def integerify(H,bits=88):
    scale=10*(1<<bits)*1000
    center=[];cost=R(0);n=H.nrows()
    for i in range(n):
        row=[]
        for j in range(n):
            v=H[i,j]
            assert v.is_finite() and v.mid()==H[j,i].mid()
            x=v.mid().fmpq()
            m=(int(x.p)*scale)//int(x.q)
            cost+=abs(v-R(m)/scale).upper()
            row.append(m)
        center.append(row)
    return center,cost,scale

def sylvester(A):
    # Bareiss elimination. The kth pivot is the determinant of the
    # top left (k+1)-by-(k+1) submatrix of the original integer matrix.
    n=len(A)
    assert all(A[i][j]==A[j][i] for i in range(n) for j in range(i))
    prev=1;dets=[]
    for k in range(n):
        d=A[k][k]
        assert d>0,(k,d)
        for i in range(k+1,n):
            for j in range(k+1,i+1):
                v=d*A[i][j]-A[i][k]*A[j][k]
                q,r=divmod(v,prev)
                assert not r
                A[i][j]=q
        dets.append(d);prev=d
    print('positive leading minors',len(dets),'first, last bit lengths',dets[0].bit_length(),dets[-1].bit_length())
    return dets
def proof(Dmax=60):
    check()
    G,F,ea=area(58,Dmax)
    T=main_terms(184,4096,Dmax)
    et=bounds(184,Dmax)
    ctx.prec=360
    H=G+R('.95')*F+T
    H=(H+H.transpose())/2
    for name,part in [('G',G),('F',F),('T',T),('H',H)]:
        print(name,'sum of radii',sum(x.rad() for x in part.entries()).str(10))
    A,cost,scale=integerify(H)
    print('centralization error',cost.str(10),flush=True)
    for j in range(Dmax+1):
        A[j][j]+=scale//1000
    # Subtract the target multiple of the first coordinate projection.
    A[0][0]-=8221*(scale//1000)
    # Preserve a plain-text integer matrix for independent checking.
    fn=Path(__file__).with_name('sylvester_matrix.txt')
    fn.write_text(str(scale)+'\n'+'\n'.join(' '.join(str(v) for v in row) for row in A)+'\n')
    dets=sylvester(A)
    low=R('8.221')-R('.001')*(Dmax+1)-ea-et-cost
    print('analytic errors',ea.str(10),et.str(10))
    print('lower bound',low.str(11))
    assert low>R('8.15')
    print('PASS. Quadratic form estimate certifies > 8.15 for the stated finite functional.')
if __name__=='__main__': proof()
