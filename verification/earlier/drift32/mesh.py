import numpy as np
from model import s, rho, branch, L
from scipy.spatial import cKDTree
# Explore attractor by iterative inverse branches, grouping points by mesh size
def gid(z,p,mesh):
    d=np.minimum(1,np.minimum(np.where(p,1,abs(z-s)),abs(z-s+rho)))
    lev=np.maximum(np.ceil(-np.log2(d)),0).astype(int)
    grid=mesh*(2.**lev)
    x=np.floor(z.real*grid).astype(int)
    y=np.floor(abs(z.imag)*grid).astype(int)
    return p*10**12+lev*10**9+x*10000+y
def grid(mesh=6,J=10):
    p=np.array([True]);z=np.array([0.+0j]); old=0
    for i in range(28):
        rows=[z]; ps=[p]
        ix=np.arange(old,len(z))
        if not len(ix):break
        select=ix
        for j in [0,1,2,3,4,5,7,10,14,20,28,40,60]:
            if j>=J and i>1:break
            vs=z[select]
            k=np.arange(L)
            w=branch(vs[:,None]+2j*np.pi*k[None,:],j)[0]
            if j==1:w[p[select],0]=0.0
            rows.append(w.ravel());ps.append(np.full(w.size,j>=2))
            if j==1:ps[-1][::L]=p[select]
        old=len(z)
        z=np.concatenate(rows);p=np.concatenate(ps)
        z=z.real+1j*abs(z.imag)
        ids=np.sort(np.unique(gid(z,p,mesh),return_index=True)[1])
        z=z[ids];p=p[ids]
    print('mesh',mesh,'n',len(z),'step',i, 'direct',p.sum(),'min dist',abs(z[~p]-s).min(),abs(z-s+rho).min(), 'range', z.real.min(),z.real.max(),flush=True)
    return z,p
