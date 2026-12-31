from encl import *
if not __debug__:raise RuntimeError("enable assertions")
def test(q):
 a,D,b,Bp,SA,da,dl,db,ds=check(q);w=1-a
 u=D*q/w
 assert 0<u<1 and D<1
 assert 0<b*q<R('4.6')*(1-u) and -7*(1-u*u)<SA*q*q<0
 assert (12*q**3+2*u*u*b*7*q)<31*(1-u**3)
 assert R('.24')*q*q<1-u
 assert R('.14')*q**3<a-1+q<R('.22')*q**3
 assert (mag(db)+D*mag(dl)*R('4.6')/w+D*11/w**2*mag(da))*q<5*(1-u)
 assert (mag(ds)+2*u*u*mag(dl)*7/q**2+u*u*31*mag(da)/(q*q*w))*q*q<8*(1-u*u)
 if not q<R('.96'):assert abs(da)<R('.026')
def run(i,j,l):
 q=box(R(i)/(1<<l),R(j)/(1<<l))
 try:test(q);return 1
 except AssertionError:
  if l>=20:print('at',q);raise
  return run(i*2,i+j,l+1)+run(i+j,j*2,l+1)
print('blocks',sum(run(i,i+1,3) for i in range(1,8)))
for i in range(32):
 q=box(R(i)/256,R(i+1)/256)
 a,D,b,bp,SA,da,dl,db,ds=check(q)
 assert -R('1.17')<bp<-R('.95') and abs(ds)<R('.24')
print('small ok')
for i in range(14,16):
 q=1-box(R(i)/1000,R(i+1)/1000)
 a,D,b,bp,SA,da,dl,db,ds=check(q)
 assert R('.18')<a<R('.19')
print('normalization ok')
