from fit import *
for l in [32,64,128,256,512]:
    rho,s,*c=np.loadtxt(f'p{l}_b.txt');a=np.exp(-rho);m=a*np.exp(s)
    h=np.exp(-2*rho/l)
    print(l,'m',m,'phi(1)',phi(1.,h),'D0',l*m/pol(phi(1.,h),np.arange(1,len(c))*c[1:])/dp(1.,phi(1.,h),h))
    rng=np.random.default_rng(1841)
    w=phi(np.exp((rho-s+1.4)/l+2j*np.pi*np.arange(l*32)/(l*32)),h)
    v=pol(w,c)
    print('v low high', abs(v).min(), abs(v).max(),'v real',v.real.min(),v.real.max(), 'imax',v.imag.max())
    for j in [0,1,2,4,6,10]:
        z=np.exp((rho-s+1.4)/l+2j*np.pi*(np.arange(l*8)+.01)/(l*8) -rho*j/l)
        w=phi(z,h);v=pol(w,c)
        print(' L',j, ' %.4g %.4g %.4g %.4g %.4g %.4g'%(abs(w).max(), abs(v).min(),abs(v).max(),v.real.min(),v.real.max(),v.imag.max()))
