from encl import *
from audit_data import cs,er
from flint import arb_series as S
if not __debug__:raise RuntimeError('enable assertions')
r=R('.05')
assert R('71.2')*r**19*(19-18*r)/(1-r)**2*24*256<R('1e-15')
assert R('2.3')/R('17.8')/(1+(1-R('2.3')/R('17.8')).sqrt())**2<r
ctx.cap=5
def inspect(x):
 z=S([x,1])
 w=(1-z/R('17.8')).sqrt()
 t=(1-w)/(1+w)
 v=0
 for j in range(18,0,-1):
  v=(v-R(cs[j])+sym(R(er[j])))*t
 p=1+v
 # tail |chi| <=.05 on |z|<=2.3
 assert abs(x)<R('1.9')
 # Cauchy from radius .25
 a,b,c,d=[p[j]*f+sym(R('1e-15')) for j,f in [(1,1),(2,2),(3,6),(4,24)]]
 n=-b/a**2
 m=2*b**2/a**4-c/a**3
 h=(7*b*c/a**5-8*b**3/a**6-d/a**4)
 assert R('.054')<n<R('.057') and 0<m<R('.001') and abs(h)<R('.001'),(x,n,m,h)
 return p[0]+sym(R('1e-15'))
if __name__=='__main__':
 assert inspect(R('-1.85'))>R('2.7') and inspect(R(1))<0
 for i in range(-1900,1000):
  if i>=-1850:inspect(box(R(i)/1000,R(i+1)/1000))
 print('initial derivative bounds OK')
