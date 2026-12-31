from param import *
mp.mp.dps=80
t=mp.mpf(open('t29').read())
S=fibonacci(24)
q=mp.findroot(lambda y: 1-t*y**32-y,(.75,.96))
y=mp.mpf(0)
d=[y]
for i in range(S[-1]):
 y=1-t*y**32
 d.append(y)
a=q
for n in range(2,25):
 l,r=-a,a
 for i in range(S[n]-1,0,-1):
    assert r<1 and l<d[i+1]<r
    L=mp.root((1-r)/t,32)
    R=mp.root((1-l)/t,32)
    l,r=(L,R) if d[i]>0 else (-R,-L)
 assert l<1<r
 b=max(mp.root((1-l)/t,32),mp.root((r-1)/t,32))
 print(n,mp.nstr(a,13),mp.nstr(b,13),mp.nstr(mp.root((1-l)/t,32)/a,9),mp.nstr(b/mp.root((1-l)/t,32),10),mp.nstr(abs(d[S[n]])/a,10))
 a=mp.root((1-l)/t,32)
