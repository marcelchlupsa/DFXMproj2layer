"""DARLING 3-axis reconstruction from sparse, sorted 4x4 detector blocks."""
from pathlib import Path
import numpy as np, h5py, darling, argparse
from scipy import sparse, ndimage as ndi
root=Path(__file__).resolve().parent/'tf57'
ap=argparse.ArgumentParser()
ap.add_argument('--monitor',choices=['fpico3','none','fpico4'],default='none')
ap.add_argument('--offset',type=float,default=0,help='angle added to ccmth (degrees)')
ap.add_argument('--reference',type=float,help='raw unstrained ccmth (degrees)')
ap.add_argument('--output',default='maps.h5')
args=ap.parse_args()
coords=[]; flux=[]; blocks=[]
for i in range(1,12):
    with h5py.File(root/f'scan{i:02}.h5','r') as h:
        mu=h['mu_center'][:]
        coords.append([h['phi'][:],mu,np.full_like(mu,h.attrs['ccmth'])])
        if args.monitor!='none':
            v=h[args.monitor][:].astype(float)
            if args.monitor=='fpico4': v[v<5e6]*=10
            flux.append(v)
    blocks.append(sparse.load_npz(root/f'scan{i:02}.npz'))
c=np.ascontiguousarray(np.stack(coords,axis=1),dtype='d')
a=sparse.vstack(blocks).tocsr()
if flux:
    v=np.ravel(flux)
    assert v.min()>0
    a=a.multiply((np.median(v)/v).astype('f')[:,None]).tocsr()
profile=np.array(a.sum(1)).reshape(11,41,40)
s=a.T.tocsr()
spec=np.stack([np.array(a[i*1640:(i+1)*1640].sum(0)).ravel() for i in range(11)],axis=1)
total=spec.sum(1)
peak=s.max(axis=1).toarray().ravel()
hits=np.diff(s.indptr)
valid=(hits>=8)&(total>=300)&(peak>=40)&((spec>0).sum(1)>=3)
labels,n=ndi.label(valid.reshape(256,256),np.ones((3,3)))
valid &= (np.bincount(labels.ravel())[labels.ravel()]>=12)
ix=np.flatnonzero(valid)
print('valid',len(ix),'DARLING',darling.__version__)
means=np.full((65536,3),np.nan)
cov=np.full((65536,3,3),np.nan)
# Pack selected detector pixels into rectangular tiles with two non-singleton detector axes.
for j in range(0,len(ix),1024):
    sel=ix[j:j+1024]
    tile=np.resize(sel,1024)
    data=s[tile].toarray().reshape(32,32,11,41,40)
    m,v=darling.properties.moments(data,c)
    means[sel]=m.reshape(-1,3)[:len(sel)]
    cov[sel]=v.reshape(-1,3,3)[:len(sel)]
check=(s[ix]@c.reshape(3,-1).T)/np.asarray(s[ix].sum(axis=1))
err=abs(check-means[ix]).max()
print('independent centroid check (deg)',err)
assert err<1e-4
theta=c[2,:,0,0]
edge=(spec[:,0]+spec[:,-1])/np.maximum(total,1)
angular=(s@np.broadcast_to(np.pad(np.zeros((39,38)),1,constant_values=1),(11,41,40)).ravel())/np.maximum(total,1)
interior=valid&(edge<.10)&(angular<.10)&(spec.argmax(1)>0)&(spec.argmax(1)<10)
ref=args.reference if args.reference is not None else np.median(means[interior,2])
wave=lambda angle: np.sin(np.deg2rad(angle+args.offset))
strain=1e6*(wave(means[:,2])/wave(ref)-1)
print('interior',interior.sum(),'reference',ref,'microstrain',np.percentile(strain[interior],[2,50,98]))
print('percentile 2/50/98',np.percentile(means[valid],[2,50,98],axis=0))
print('spectrum',spec[valid].sum(0))
with h5py.File(root/args.output,'x') as h:
    h.attrs.update(monitor=args.monitor,offset_deg=args.offset,reference_ccmth_deg=ref,
        reference_type='user' if args.reference is not None else 'median interior centroid',
        axis_order='detector y, x; motor axes phi, mu_center, ccmth in degrees',binning=4,
        threshold_counts=12,source='scan01 to scan11 .1 pco_ff',darling=darling.__version__,
        max_validation_error_deg=err)
    for k,z in dict(mean_deg=means,covariance_deg2=cov,integrated=total,maximum=peak,
        hits=hits,valid=valid,interior=interior,relative_microstrain=strain,
        angular_edge_fraction=angular,energy_edge_fraction=edge,ccmth_profile=spec).items():
        h.create_dataset(k,data=z.reshape(256,256,*z.shape[1:]),compression='gzip')
    h['motor_grid_deg']=c
    h['motor_intensity']=profile
    h['ccmth_deg']=theta
