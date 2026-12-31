from fit import *
for l in [32,64,128,256,512]:
    rho,s,*c=np.loadtxt(f'p{l}_b.txt');a=np.exp(-rho);m=a*np.exp(s);h=np.exp(-2*rho/l)
    x=np.arange(l*160)+.002
    v=pol(phi(np.exp((np.log(4.5/m)+2j*np.pi*x/160)/l),h),c)
    print('l',l,'a,m',a,m)
    for i in range(12):
        u=np.log(v/m)/l
        v=pol(phi(np.exp(u),h),c)
        print(i,round(abs(v).min(),6),round(abs(v).max(),6),round(v.real.min(),6),round(v.real.max(),6),round(abs(v.imag).max(),6),end=' // ')
        if i%3==2:print()
