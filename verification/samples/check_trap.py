from fit import *
for l in [32,64,128,256,512]:
    rho,s,*c=np.loadtxt(f'p{l}_b.txt');a=np.exp(-rho);m=a*np.exp(s)
    gc=np.loadtxt(f'fast{l}_b.txt')[1:]
    def T(v):return m*np.exp(pol(v/.44,gc))
    for r in (.68,.34):
        v=a*r*np.exp(np.arange(12000)*2j*np.pi/12000)
        umax=0
        for j in range(1,300):
            v=T(v)
            umax=max(umax,max(abs(v)))
            if max(abs(v-a))<.22*a:break
        print(l,r,j,umax,max(abs(v-a))/a)
    for r in (.35,.23):
        v=a+r*a*np.exp(np.arange(12000)*2j*np.pi/12000)
        print('near',l,r,max(abs(T(T(v))-a))/(r*a))
