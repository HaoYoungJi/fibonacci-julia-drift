from fit import *
def pre(l,suffix):
    rho,s,*c=np.loadtxt(D/f'p{l}_{suffix}.txt')
    a=np.exp(-rho);m=a*np.exp(s);h=np.exp(-2*rho/l)
    # Near v=0 use the power series of log T0 / m, in v/.4
    u=.44*np.exp(np.arange(256)*2j*np.pi/256)
    ww=np.full(u.shape,phi(1.,h),dtype=complex)
    for i in range(10):ww-=(pol(ww,c)-u)/pol(ww,np.arange(1,len(c))*c[1:])
    g=l*np.log(inv(ww,h))
    print(l,'eps',np.abs(pol(ww,c)-u).max(), np.abs(ww).max(), 'g',g.real.min(),g.real.max())
    assert abs(pol(ww,c)-u).max()<1e-11
    gc=(np.fft.fft(g).real/256)[:55]
    # polynomial on chart around zero and inverse initialization table
    from scipy.spatial import cKDTree
    rad=abs(phi(-np.exp(np.log(6/m)/l),h))
    w=np.arange(-rad,rad+.002,.003)[None,:]-1j*np.arange(0,rad+.002,.003)[:,None]
    w=w[abs(w)<rad+.002];v=pol(w,c)
    grid=np.arange(-25,421)[:,None]*.01+1j*np.arange(0,150)*.01
    tree=cKDTree(np.c_[v.real,v.imag])
    dist,idx=tree.query(np.c_[grid.real.ravel(),grid.imag.ravel()])
    print('radius',rad,'table',len(w),len(idx), 'maxdist',dist.max())
    np.savetxt(D/f'fast{l}_{suffix}.txt',np.r_[rad,gc])
    w[idx].astype(np.complex128).tofile(D/f'start{l}_{suffix}.bin')
if __name__=='__main__':
    for suff in ['a','b']:
        for l in [32,64,128,256,512]:pre(l,suff)
