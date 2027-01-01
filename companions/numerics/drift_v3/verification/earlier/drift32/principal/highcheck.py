"""Independent evaluation of H^k at saved points by arbitrary precision iteration."""
from pathlib import Path
import mpmath as mp
mp.mp.dps=90
L=32
t=mp.mpf(Path("t29").read_text())
R=mp.mpf(float('0.9082174303010669'))
tau=mp.tan(mp.pi/L)
S=[1,2]
while len(S)<25:S.append(S[-1]+S[-2])
d=[mp.mpf(0)]
for i in range(S[-1]):d.append(1-t*d[-1]**L)
def forward(z,n):
    for i in range(1,S[n]+1):
        z=1-t*z**L
        if i<S[n] and not abs(z.imag)<tau*(z.real if d[i]>0 else -z.real):
            return None
    return z
def member(z,n):
    for i in range(n,1,-1):
        if z is None or abs(z)>=R:return False
        z=forward(z,i)
    return z is not None and abs(z)<R
def verify(name,limit):
    k=0;total=0;complete=0
    for row in Path(name).read_text().splitlines()[:limit]:
        x,y,*labels=row.split()
        z=mp.mpc(float(x),float(y))
        labels=list(map(int,labels))
        for n in labels:
            if not member(z,n) or (n<24 and member(z,n+1)):
                break
            total+=1
            if n>=2:z=forward(z,n)
            k+=1
            if k==len(labels):complete+=1;break
        k=0
    print(name, 'complete',complete,'of',limit,'matched labels',total,flush=True)
if __name__=='__main__':
    verify('sample9.txt',30)
    verify('sample12.txt',12)
