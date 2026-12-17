"""Maps detector bin centers (x,y), in 4x4 bins, into projection coordinates."""
from pathlib import Path
import h5py,numpy as np
from scipy import sparse
from scipy.ndimage import gaussian_filter
base=Path(__file__).resolve().parent
def local(path):
    path=(base/path).resolve()
    if not path.is_relative_to(base.parent): raise ValueError(path)
    return path
def measured():
    with h5py.File(local('../tf57/scan08.h5'),'r') as f:
        motors=np.stack([f['phi'][:],f['mu_center'][:]])
        sec=np.median(f['sec'][:])
    return sparse.load_npz(local('../tf57/scan08.npz')),motors,sec
def mask_detector(s):
    a=s.tocoo()
    y,x=divmod(a.col,256)
    good=(x>1)&(x<254)&(y>1)&(y<254)
    return sparse.csr_matrix((a.data[good],(a.row[good],a.col[good])),shape=s.shape)
def transfer(src,dst):
    """Bilinear angular resampling. Each supported output row sums to one.
    phi is constant along each rocking sweep, mu uses its measured centers.
    """
    p,m=src
    if np.max(np.ptp(p,axis=1))>.005:raise ValueError('Irregular phi rows')
    if np.min(np.diff(m,axis=1))<=0 or np.min(np.diff(np.median(p,axis=1)))<=0:raise ValueError('Reorder motors first')
    x,y=dst.reshape(2,-1)
    q=np.arange(len(x))
    i=np.interp(x,np.median(p,axis=1),np.arange(len(p)),left=np.nan,right=np.nan)
    g=np.isfinite(i)
    ii=np.minimum(np.nan_to_num(i).astype(int),len(p)-2)
    cols=[]; weights=[]
    for k,weight in ((ii,1-(i-ii)),(ii+1,i-ii)):
        js=np.array([np.interp(y[a],m[b],np.arange(m.shape[1]),left=np.nan,right=np.nan) for a,b in enumerate(k)])
        g &= np.isfinite(js) | (weight==0)
        js=np.nan_to_num(js)
        jj=np.minimum(np.nan_to_num(js).astype(int),m.shape[1]-2)
        for j,w in ((jj,1-(js-jj)),(jj+1,js-jj)):
            cols.append(k*m.shape[1]+j)
            weights.append(weight*w)
    W=sparse.csr_matrix((np.stack(weights)[:,g].ravel().astype('f'),(np.tile(q[g],4),np.stack(cols)[:,g].ravel())),shape=(len(q),m.size))
    W.eliminate_zeros()
    assert np.allclose(W.sum(1).A1,g.astype(float))
    return W,g
def mapxy(x,y,d,par):
    cx,cy,sx,sy,dx,dy,tilt,skew=par
    return cx+sx*(x-127.5)+tilt*(y-127.5)+dx*d,cy+sy*(y-127.5)+skew*(x-127.5)+dy*d
def stencil(x,y,shape=(256,256)):
    """Distribute each layer bin's weight to adjacent output centers. No wrap."""
    i=np.floor(x).astype(int); j=np.floor(y).astype(int)
    for a,fx in ((i,1-(x-i)),(i+1,x-i)):
        for b,fy in ((j,1-(y-j)),(j+1,y-j)):
            valid=(a>=0)&(a<shape[1])&(b>=0)&(b<shape[0])
            yield valid,(b[valid]*shape[1]+a[valid]),(fx*fy)[valid]
def deposit(s,d,par):
    a=s.tocoo(); y,x=divmod(a.col,256)
    out=sparse.csr_matrix(s.shape,dtype='f')
    for g,c,w in stencil(*mapxy(x,y,d,par)):
        out+=sparse.csr_matrix((a.data[g]*w.astype('f'),(a.row[g],c)),shape=s.shape)
    return out
def cosine(a,b):
    a,b=np.asarray(a,dtype='d').ravel(),np.asarray(b,dtype='d').ravel()
    return float((a@b)/max(1e-20,np.linalg.norm(a)*np.linalg.norm(b)))
def zsum(a):
    return a.sum(0).A1.reshape(256,256)
def layer(i):
    return mask_detector(sparse.load_npz(local(f'layers/L{i:02d}.npz')))
if __name__=='__main__':
    s,p,sec=measured()
    w,g=transfer(p,p)
    print('identical grid',g.sum(),np.max(abs((w@s-s).data),initial=0))
    assert np.allclose((w@s-s).data,0,atol=.002)
    a=mask_detector(s)
    b=deposit(a,2,[127.5,127.5,1,1,0,0,0,0])
    assert (a-b).nnz==0
    c=deposit(a,-1,[127.25,127.1,0.4,0.4,.2,-.2,0,0])
    assert np.allclose(a.sum(1).A1,c.sum(1).A1,rtol=2e-5)
    print('Identity and subpixel conservation checked.')


