from fit import *
for l in [32,64,128,256,512]:
    rho,s,*c=np.loadtxt(f'p{l}_b.txt');a=np.exp(-rho);m=a*np.exp(s)
    h=np.exp(-2*rho/l)
    print(l,'m',m,'h',h)
    for rr in [4.5,6]:
        z=np.exp((rho-s+np.log(rr))/l+2j*np.pi*(np.arange(l*128)+.001)/(l*128))
        w=phi(z,h);v=pol(w,c)
        print('T0^(-1) (',rr,') wmax',abs(w).max(),' |v| range',abs(v).min(),abs(v).max(),'v range',v.real.min(),v.real.max(),abs(v.imag).max())
    for rr in [0.02,0.035,0.05]:
        u=rr*np.exp(np.linspace(0,2j*np.pi,1000))
        ww=np.full(u.shape,phi(1.,h),dtype=complex)
        for i in range(6):ww-=(pol(ww,c)-u)/pol(ww,np.arange(1,len(c))*c[1:])
        out=m*inv(ww,h)**l
        print('T0(',rr,')',abs(out).min(),abs(out).max(),np.abs(out-m).max())
