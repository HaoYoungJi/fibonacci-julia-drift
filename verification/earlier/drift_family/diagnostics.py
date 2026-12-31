from fibmap import *
import numpy as np
from numpy.polynomial.polynomial import polyval as pol
x=center(); c=[1]+x[2:]; rho,s=map(float,x[:2]);lam=float(l0)
print(L,'lambda',round(lam,5),'rho,s',round(rho,5),round(s,5),'phi(1)',round(float(phi(B(1))),4),'monot',round(float(c[1]+sum(i*abs(c[i])*B('.92')**(i-1) for i in range(2,len(c)))),3),'norm',round(float(sum(abs(t) for t in c)),4),'last',float(c[-1]))
D=[B(1)]+[x[i+1]/R**i for i in range(1,101)]
print('D2',[(r,round(float(sum(i*(i-1)*abs(D[i])*B(r)**(i-2) for i in range(2,len(D)))),2)) for r in ['.3','.45','.65','.67','.69']])
def ph(t):
 a=(1+lam*t)**.5;b=(1-lam**2*t)**.5
 return (a-b)/(a+b)
c=np.array(c,dtype=float);smax=np.exp((np.log(50)-s)/L)
for rad in [.56,.505]:
 w=rad*np.exp(np.arange(2000)*2j*np.pi/2000)
 t=-lam*4*w/(lam*(1-w)**2+lam*lam*(1+w)**2)
 u=ph(t)*2
 Y=pol(u,c)
 b=np.exp((np.log(Y)-s)/L)
 v=ph(b)*2
 print('arcs',rad,np.abs(u).max(),Y.real.min(),np.abs(v).max(), 'sector',abs(ph(smax*np.exp(1j*np.pi/L))))
print('matrix norm',float(max(sum(abs(t) for t in a) for a in mat(x)[0].inv().transpose().tolist())))
(out/'enclosure.txt').write_text(''.join(repr(float(d))+'\n' for d in [x[0],x[1],l0]+D[:101]))
