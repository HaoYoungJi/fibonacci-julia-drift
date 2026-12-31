import numpy as np
for l,N in [(64,200),(128,300)]:
 r,s,*c=np.loadtxt(f'{l}/center{N}.txt')
 c=np.r_[1,c]/((.56 if l==64 else .655)**np.arange(N+1))
 h=np.exp(-2*r/l)
 np.savetxt(f'{l}/enclosure.txt',np.r_[r,s,h,c])
 k=np.arange(1,len(c))
 for w in [.04,.10,.2,.3,.42,.5,.6,.68,.74,.8,.81,.82]:
    dc=abs(c[1:])*k*w**(k-1)
    print(l,w,'%.4f %.4f'%(sum(dc),sum(dc*(k-1)/w)),np.argmax(np.cumsum(dc[::-1])>1e-9),N-np.argmax(np.cumsum(dc[::-1])>1e-9))
 for j in [l//2,3*l//4,l,5*l//4]:
    t=np.exp((1.65-s-(j-1)*r)/l)
    w=h*(1+h)*t/(4*(1-h*t))
    dc=sum(abs(c[1:])*k*w**(k-1))
    D=dc*h*(1+h)*(1+w*w)/(4*(1-h*t)*(1-h*h*t)*(1-dc*w))
    u=3.2/l
    cost=D**2*t*t*np.exp(u*(j-2))/(l*(1-np.exp(u-2*r/l)))
    print(l,j,'t,w,D,rad,cost', *(round(x,7) for x in [t,w,D,D*t,cost]))
