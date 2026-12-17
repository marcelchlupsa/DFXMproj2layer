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
def transfer(src,dst,tol=.001):
    """Bilinear angular resampling. Each supported output row sums to one.
    phi is constant along each rocking sweep, mu uses its measured centers.
    """
    p,m=src
    if np.max(np.ptp(p,axis=1))>.005:raise ValueError('Irregular phi rows')
    if np.min(np.diff(m,axis=1))<=0 or np.min(np.diff(np.median(p,axis=1)))<=0:raise ValueError('Reorder motors first')
    x,y=dst.reshape(2,-1)
    q=np.arange(len(x))
    pp=np.median(p,axis=1)
    i=np.interp(x,pp,np.arange(len(p)))
    i[(x<pp[0]-tol)|(x>pp[-1]+tol)]=np.nan
    g=np.isfinite(i)
    ii=np.minimum(np.nan_to_num(i).astype(int),len(p)-2)
    cols=[]; weights=[]
    for k,weight in ((ii,1-(i-ii)),(ii+1,i-ii)):
        js=np.array([np.interp(y[a],m[b],np.arange(m.shape[1])) if m[b,0]-tol<=y[a]<=m[b,-1]+tol else np.nan for a,b in enumerate(k)])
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
import csv
recs=list(csv.DictReader(local('inventory.csv').open()))
pr=recs[0]
rows=recs[1:49]
assert len(rows)==48 and {int(r['frames']) for r in rows}=={1320}
assert all([float(r['ffsel'])==-60 and float(r['optic'])==2 and float(r['pitch_um'])==6.5 and int(r['binning'])==2 for r in recs])
def geom(r):
    mag=(abs(float(r['mainx']))-float(r['obx']))/float(r['obx'])
    px=float(r['pitch_um'])*float(r['binning'])/(mag*float(r['optic']))
    beta=np.deg2rad(float(r['obpitch']))
    return mag,px,beta
mag,px,beta=geom(rows[0])
_,ppx,pbeta=geom(pr)
pitch=4*px
row_pitch=pitch/np.sin(beta)
# A unit in image coordinates represents 4 saved detector pixels.
sx=px/ppx
sy=sx*np.sin(pbeta)/np.sin(beta)
slope=np.cos(pbeta)/(ppx*4)
z=np.array([float(r['samz']) for r in rows])*1000
d=z-1000*float(pr['samz'])
assert np.all(np.diff(z)>0)
times=np.array([float(r['exposure_s']) for r in rows])
with np.load(local('motors.npz')) as f:
    grids=np.stack([f[r['folder']] for r in rows])
    proj=f[pr['folder']]
def split(valid):
    i,j=np.indices((41,40))
    hold=((i//5+2*(j//5))%4==0).ravel()
    return valid&~hold,valid&hold
def matrix_set(tol=.001):
    ops=[transfer(grid,proj,tol) for grid in grids]
    common=np.logical_and.reduce([v for _,v in ops])
    return [a for a,_ in ops],common
def observed():
    s,p,sec=measured()
    assert np.array_equal(p,proj)
    return mask_detector(s)/np.float32(sec)
def weights(ds):
    # Each sampled slice represents the distance between neighboring midplanes.
    return np.gradient(ds)
def stack(ids,op,par):
    total=sparse.csr_matrix((1640,65536),dtype='f')
    w=weights(z[ids])
    for i,dz in zip(ids,w):
        part=deposit(layer(i),d[i],par)
        total+=(op[i]@part)*np.float32(dz/times[i])
    return total
def coverage(ids,par):
    yy,xx=np.indices((252,252));yy=yy.ravel()+2;xx=xx.ravel()+2
    out=np.zeros(256*256)
    J=abs(par[2]*par[3]-par[6]*par[7])
    w=weights(z[ids])
    for i,dz in zip(ids,w):
        for _,col,wt in stencil(*mapxy(xx,yy,d[i],par)):
            out+=np.bincount(col,weights=wt,minlength=65536)*dz*J
    return out.reshape(256,256)/w.sum()
def summary():
    W,ok=matrix_set()
    obs=observed()
    train,test=split(ok)
    print('mag',mag,'px',px,'pitch',pitch,'row_pitch',row_pitch,'sy',sy,'slope',slope,'z',z.min(),z.max(),np.median(np.diff(z)))
    print('channels',ok.sum(),train.sum(),test.sum(),'fraction',obs[ok].sum()/obs.sum())
    print('strict channels',matrix_set(0)[1].sum())
    print('common angle range',[(a.ravel()[ok].min(),a.ravel()[ok].max()) for a in proj])
    assert np.allclose((W[20]@np.ones(1320))[ok],1)
    for i in range(48):
        assert np.max(abs((W[i]@grids[i].reshape(2,-1).T)[ok]-proj.reshape(2,-1).T[ok]))<=.00101
    assert (transfer(proj,proj)[0]@obs-obs).nnz==0
if __name__=='__main__':summary()
