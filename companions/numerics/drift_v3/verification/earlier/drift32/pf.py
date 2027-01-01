import numpy as np
from scipy.spatial import cKDTree
from mesh import grid
from model import branch, L
import sys
from scipy.sparse import csr_matrix, vstack

# Interpolate real densities using least squares in a local polynomial space.
class Local:
    def __init__(self,z,sel,k):
        self.ids = np.where(sel)[0]
        poly=[(m-r,r) for m in range(k+1) for r in range(m+1)]
        q=min(len(self.ids),2*len(poly)+4)
        self.z=z[sel]
        self.tree=cKDTree(np.c_[self.z.real,self.z.imag])
        w=np.r_[self.z,self.z.conjugate(),self.z.conjugate()+2j*np.pi]
        tree=cKDTree(np.c_[w.real,w.imag])
        dist,nb=tree.query(self.tree.data,k=q)
        self.scale=dist[:,-1]
        v=(w[nb]-self.z[:,None])/self.scale[:,None]
        # Weighted least squares, prefer near points.
        self.pol=poly
        wt=(.1+abs(v)**2)**(-1.5)
        Y=np.stack([v.real**m*v.imag**n for m,n in poly],axis=2)
        # SVD pseudoinverse with a relative cutoff. Use einsum for the
        # batched product so BLAS status flags cannot leak into NumPy.
        U,S,Vh = np.linalg.svd(Y*wt[:,:,None], full_matrices=False)
        Sinv = np.divide(1.,S,out=np.zeros_like(S),where=S>S[:,:1]*1.e-9)
        self.B = np.einsum("bji,bj,bkj->bik",Vh,Sinv,U)*wt[:,None,:]
        assert np.isfinite(self.B).all()
        self.nb=self.ids[nb%len(self.z)]
    def accumulate(self,mat,W,D):
        # Group by closest center, then multiply by precomputed local reconstruction.
        idx=self.tree.query(np.c_[W.real.ravel(),np.abs(W.imag).ravel()])[1].reshape(W.shape)
        v=((W.real+1j*abs(W.imag))-self.z[idx])/self.scale[idx]
        ii,jj=np.nonzero(D)
        ij=idx[ii,jj]
        vals=D[ii,jj]; u=v[ii,jj]
        # effective coefficients at each center per row
        count=len(self.z)
        cc=ii*count+ij
        ids, inv=np.unique(cc,return_inverse=True)
        C=np.array([np.bincount(inv,vals*u.real**m*u.imag**n) for m,n in self.pol])
        x,y=np.divmod(ids,count)
        R=np.einsum('ki,ikj->ij',C,self.B[y])
        np.add.at(mat,(x[:,None],self.nb[y]),R)
def pf(mesh,k,J,block=40):
    z,p=grid(mesh);ng=len(z)
    t=Local(z,p,k);w=Local(z,~p,k)
    K=np.arange(L)[None,:]
    mats=[[],[],[],[],[],[],[]]
    for start in range(0,len(z),block):
        zz=z[start:start+block];pp=p[start:start+block]
        M=[np.zeros((len(zz),ng)) for _ in mats]
        for j in (0,1):
            W,D,_=branch(zz[:,None]+2j*np.pi*K,j)
            if j==1: D[pp,0]=0.
            w.accumulate(M[j],W,D)
        for idx,(l,r) in enumerate([(2,3),(3,10),(10,20),(20,40),(40,J+1)],2):
            if l>J:continue
            js=np.arange(l,min(r,J+1))
            W,D,_=branch(zz[:,None]+2j*np.pi*np.tile(K,len(js)),np.repeat(js,L)[None,:])
            if l>=3:D*=np.repeat(js-2,L)[None,:]
            t.accumulate(M[idx],W,D)
            if l>=3:
                D/=np.repeat(js-2,L)[None,:]
                t.accumulate(M[2],W,D)
        for m,mat in zip(M,mats):
            m[abs(m)<1.e-18]=0
            mat.append(csr_matrix(m))
    M=[vstack(m) for m in mats]
    A=M[0]+M[1]+M[2]
    print('nnz',A.nnz, flush=True)
    def lead(mat):
        y=np.ones(len(z))
        for it in range(150):
            v=mat@y
            e=v[0]; v/=e
            if np.max(abs(v-y))<1e-11*max(1,np.max(abs(v))):break
            y=v
        print('lead',it,e,y.min(),y.max(),flush=True)
        return v
    y=lead(A);Lft=lead(A.T.tocsr())
    # Evaluate the eigenvalue derivative. The left vector need not
    # have nonnegative entries in this local interpolation basis.
    probs=np.array([np.sum(Lft*(m@y))/np.sum(Lft*(A@y)) for m in M])
    assert np.all(np.isfinite(probs)) and np.all(y>0)
    assert np.max(abs(A@y-y))/np.max(y)<.001
    print('masses 0,1,2+; positive by range',probs,'drift',probs[3:].sum()-2*probs[0]-probs[1],flush=True)
if __name__=='__main__':pf(*map(int,sys.argv[1:]))
