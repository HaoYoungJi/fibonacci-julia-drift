"""Floating point Taylor collocation for the inverse equation. No interval bounds."""
import numpy as np
from numpy.polynomial.polynomial import polyval as pol
import sys, time
from pathlib import Path
D=Path(__file__).resolve().parent
def phi(t,h):
    a,b=np.sqrt(1+h*t),np.sqrt(1-h*h*t)
    return (a-b)/(a+b)
def inv(w,h):return 4*w/(h*(1-w)**2+h*h*(1+w)**2)
def dp(t,w,h):return .25*(1-w*w)*(h/(1+h*t)+h*h/(1-h*h*t))
def solve(L,n,inp):
    x=np.zeros(n+2); x[:min(len(x),len(inp))]=inp[:len(x)]
    x[2]=1.
    k=np.arange(n)
    # n counts c0, ..., c_{n-1}, first two entries rho,s.
    r=1-6.4/n; N=6*n
    z=r*np.exp(2j*np.pi*np.arange(N)/N)
    def evalx(x,hh):
        rho,s=x[:2];c=x[2:];d=c[1:]*k[1:]
        h=np.exp(-2*rho/L); e=np.exp(rho)
        t=-h*inv(z,hh); u=phi(t,hh)
        y=pol(u,c)
        b=np.exp((np.log(y)-s)/L);v=phi(b,hh)
        J=e*pol(v,d)*dp(b,v,hh)*b/L
        H=J/y
        F=e*pol(v,c)
        Dr=F-H*pol(u,d)*dp(t,u,hh)*t*2/L
        R=np.empty((n+2,N),complex)
        R[0]=F-pol(z,c); R[1]=Dr;R[2]=-J
        uk=H;vk=e
        for i in range(1,n):
            uk=uk*u;vk=vk*v
            R[i+2]=uk+vk
        A=np.empty((n+2,n+1))
        A[:,:n]=np.fft.fft(R,axis=1)[:,:n].real/N/(r**k)
        A[3:,:n][:,1:]-=np.eye(n-1)
        one=phi(1.,hh)
        A[0,n]=pol(one,c); A[1:3,n]=0.;A[3:,n]=one**k[1:]
        return A[0],A[1:].T
    for i in range(19):
        if i<9: hh=np.exp(-2*x[0]/L)
        b,A=evalx(x,hh)
        dx=np.linalg.solve(A,b)
        if not np.isfinite(dx).all() or max(abs(dx))>50:raise ValueError((L,n,i,x[:6],dx[:5]))
        x[:2]-=dx[:2];x[3:]-=dx[2:]
        if i>=2 and np.max(abs(dx))<4e-11 and abs(hh-np.exp(-2*x[0]/L))<2e-13: break
    print('fit',L,n,i, 'rho,s',*x[:2], 'err %.1g  c_last %.2g  c1 %.4g'%(max(abs(b)),x[-1],x[3]),flush=True)
    return x
def test(L,x):
    rho,s=x[:2];h=np.exp(-2*rho/L);c=x[2:]
    ws=phi(np.exp((rho-s+1.6)/L+2j*np.pi*np.arange(500)/500),h)
    z=inv(ws,h);w1=phi(-h*z,h)
    b=np.exp((np.log(pol(w1,c))-s)/L)
    err=np.abs(np.exp(rho)*pol(phi(b,h),c)-pol(ws,c))
    print(' chart',max(abs(ws)),max(abs(w1)),' maxerr',max(err),'zero',pol(phi(1.,h),c),flush=True)
if __name__=='__main__':
    seed=D/'seed32.txt'
    x=np.loadtxt(seed if seed.exists() else D/'../../drift32/p64.txt')
    for l in [32,40,48,56,64,80,96,112,128,160,192,224,256,320,384,448,512]:
        n=int((l/32)**.54*92)
        x=solve(l,n,x)
        if l in [32,64,128,256,512]:
            test(l,x);np.savetxt(D/f'p{l}_a.txt',x)
            y=solve(l,int(n*1.55),x); test(l,y);np.savetxt(D/f'p{l}_b.txt',y)
