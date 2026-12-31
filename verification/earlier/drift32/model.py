"""Finite-degree inverse model for the Fibonacci cycle, ell=32.

python3 model.py refit   writes separate files fit48.txt, fit64.txt.
python3 model.py         checks the two saved approximants at test points.
"""
from pathlib import Path
import sys
import numpy as np
from numpy.polynomial.polynomial import polyval
from scipy.optimize import root

L = 32
BASE = Path(__file__).resolve().parent
rho, s, *coeff = np.loadtxt(BASE / 'p48.txt')
h = np.exp(-2*rho/L)
cd = np.arange(1,len(coeff))*coeff[1:]


def coord(t,h):
    p = np.sqrt(1+h*t)
    q = np.sqrt(1-h*h*t)
    return (p-q)/(p+q)


def inverse(z,h):
    return 4*z/(h*(1-z)**2+h*h*(1+z)**2)


def residual(par,r):
    rho,s = par[:2]
    c = np.r_[1.,par[2:]]
    a = np.exp(-rho)
    h = np.exp(-2*rho/L)
    n = len(c)
    N = max(128,n*4)
    z = r*np.exp(2j*np.pi*np.arange(N)/N)
    t = inverse(z,h)
    y = polyval(coord(-h*t,h),c)
    x = coord(np.exp((np.log(y)-s)/L),h)
    f = polyval(x,c)/a-polyval(z,c)
    zero = polyval(coord(1,h),c)
    return np.r_[np.fft.fft(f).real[:n]/N/r**np.arange(n),zero/a]


def solve():
    r = 4.
    p = np.r_[r,.8,-1/coord(1,np.exp(-2*r/L))]
    for i in (2,4,7,12,18,26,36,48,64):
        p = np.r_[p,np.zeros(i+2-len(p))]
        rad = max(.64,1-5/i)
        sol = root(residual,p,args=(rad,),tol=1.e-11)
        p = sol.x
        print(i,sol.success,p[:2],np.max(abs(sol.fun)))
        if not sol.success and np.max(abs(sol.fun)) > 1.e-7:
            raise RuntimeError(sol.message)
        if i in (48,64):
            np.savetxt(f'fit{i}.txt',np.r_[p[:2],1.,p[2:]])


def branch(z,j):
    """Log inverse branch at log(Y/x0) + 2*pi*i*k, planar Jacobian."""
    t = np.exp((z-s-(j-1)*rho)/L)
    w = coord(t,h)
    g = polyval(w,coeff)
    d = polyval(w,cd)*(1-w*w)*(1/(1-h*h*t)-1/(1+h*t))/(4*L)
    return np.log(g),np.abs(d/g)**2,abs(w)


def checks(n):
    rho,s,*c = np.loadtxt(BASE / f'p{n}.txt')
    a = np.exp(-rho)
    x0 = a*np.exp(-s)
    h = np.exp(-2*rho/L)
    def u(t):
        return x0*polyval(coord(t,h),c)
    t = np.linspace(0,1.14,101)[:,None]*np.exp(2j*np.pi*np.arange(512)/512)
    err = u((u(-h*t)/a)**(1/L))/a-u(t)
    print('order',n,'alpha',np.sqrt(h),'a',a,'x0',x0)
    print('u(1)',u(1.),'u(-lambda)-a',u(-h)-a,
          'max absolute residual at test points',np.max(abs(err)))
    print('max |disk coordinate|',abs(coord(t,h)).max())
    return u(t)


if __name__ == '__main__':
    if 'refit' in sys.argv:
        solve()
    else:
        print('max |u48-u64| at test points',abs(checks(48)-checks(64)).max())
