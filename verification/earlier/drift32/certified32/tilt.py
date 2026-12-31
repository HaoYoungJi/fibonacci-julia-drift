"""Exploratory collocation only. Run in drift32."""
import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from pf import *
def tilted(theta,mesh,k,J,block=60):
    z,p=grid(mesh);ng=len(z)
    t=Local(z,p,k);w=Local(z,~p,k)
    K=np.arange(L)[None,:]
    mats=[]
    for start in range(0,len(z),block):
        zz=z[start:start+block];pp=p[start:start+block]
        M=np.zeros((len(zz),ng))
        for j in (0,1):
            W,D,_=branch(zz[:,None]+2j*np.pi*K,j)
            if j==1: D[pp,0]=0.
            w.accumulate(M,W,D*np.exp(theta*(j-2)))
        js=np.arange(2,J+1)
        W,D,_=branch(zz[:,None]+2j*np.pi*np.tile(K,len(js)),np.repeat(js,L)[None,:])
        t.accumulate(M,W,D*np.exp(theta*np.repeat(js-2,L)[None,:]))
        mats.append(csr_matrix(M))
    A=vstack(mats)
    y=np.ones(len(z))
    for it in range(150):
        v=A@y
        e=v[0]; v/=e
        if np.max(abs(v/y-1))<1.e-11:break
        y=v
    print('lead',theta,it,e,y.min(),y.max(),flush=True)
    np.savez('certified32/guess'+str(theta)+'.npz',z=z,p=p,y=y,theta=theta)
if __name__=='__main__':tilted(float(sys.argv[1]),*map(int,sys.argv[2:]))
