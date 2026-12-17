"""C1. Reuse the frozen A3 geometry and gains for ten horizontal bands."""
from pathlib import Path
import sys,json,csv
base=Path(__file__).resolve().parent
def file(name):
    target=(base/name).resolve()
    if not target.is_relative_to(base.parent):raise ValueError(target)
    return target
sys.path.insert(0,str(file('../tf57_match')))
from projection import (np,h5py,sparse,observed,layer,deposit,weights,times,cosine,matrix_set,split,proj,z,d,rows,grids,stencil,mapxy)
from evaluate_stack import measure
centers=np.array([41,56,71,85,100,115,130,145,161,176])
N=len(centers)
y=centers[:,None]+np.arange(-2,3)
x=np.arange(2,254)
pixels=(256*y[:,:,None]+x).reshape(N,-1)
flat=pixels.ravel()
width=len(x)
M=pixels.shape[1]
assert len(np.unique(flat))==N*M
index=np.full(65536,-1)
index[flat]=np.arange(len(flat))
def full(name):
    return file('../tf57_match/full/'+name)
meta=json.loads(full('metrics.json').read_text())
param=meta['model_params']['registered']
row_gain=np.genfromtxt(full('row_profile.csv'),delimiter=',',names=True)['registered_gain']
gain=row_gain[flat//256]
def save(h,k,v):
    h.create_dataset(k,data=v,compression='gzip',shuffle=True)
def pack(h,k,v):
    v=v.tocsr()
    v.eliminate_zeros()
    g=h.create_group(k)
    g.attrs['shape']=v.shape
    for name in ('data','indices','indptr'):save(g,name,getattr(v,name))
def unpack(g):
    return sparse.csr_matrix((g['data'][:],g['indices'][:],g['indptr'][:]),shape=g.attrs['shape'])
def table(name,data):
    with file(name).open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)
def band_name(i):
    return 'S%02d'%(i+1)
def quantiles(a):
    return np.searchsorted(np.cumsum(a)/a.sum(),[.05,.50,.95])
def angular_sum(a):
    return np.asarray(a.sum(0)).ravel()
def rate(a):
    return np.asarray(a.sum(1)).ravel()
def all_stats(a,b):
    vx,vy=rate(a),rate(b)
    cross=rate(a.multiply(b))
    den=np.sqrt(rate(a.multiply(a))*rate(b.multiply(b)))
    loc=np.divide(cross,den,out=np.zeros_like(cross),where=den>0)
    return dict(measured=float(vx.sum()),predicted=float(vy.sum()),ratio=float(vy.sum()/vx.sum()),
        spatial_cosine=cosine(vx,vy),angular_cosine=cosine(angular_sum(a),angular_sum(b)),
        local_angular_cosine=float(vx@loc/vx.sum()),relative_abs_error=float(np.abs(vx-vy).sum()/vx.sum()))
def main():
    W,common=matrix_set()
    train,test=split(common)
    obs=observed()[:,flat].T.tocsr().astype('d')
    with h5py.File(full('comparison.h5'),'r') as h:
        assert np.array_equal(h['test'][:].ravel(),test) and np.array_equal(h['train'][:].ravel(),train)
        inner=h['path_x'][:,x];outer=h['path_y'][:,y.ravel()]
        offset_err=h['heldout_offsets'][:,7]
    with h5py.File(full('layer_volume.h5'),'r') as h:
        reference=h['contribution'][:].reshape(48,-1)[:,flat]
        inside=h['inside'][:].reshape(48,-1)[:,flat]
    summary=[];layers=[];scores=[]
    stored={}
    for tag in ['registered','geometry']:
        par=meta['model_params'][tag]
        pieces=[]
        for i,dz in enumerate(weights(z)):
            mat=deposit(layer(i),d[i],par)[:,flat]
            part=(W[i]@mat).T.tocsr().astype('d')
            part=part.multiply(common[None,:]).tocsr()*(meta[tag]['gain']*dz/times[i])
            part.eliminate_zeros()
            pieces.append(part)
        total=sum(pieces[1:],pieces[0].copy())
        bylayer=np.stack([rate(part) for part in pieces])
        if tag=='registered':
            assert np.allclose(bylayer,reference,atol=1e-4,rtol=2e-5)
            existing=sparse.load_npz(full('TF57_predicted.npz'))[:,flat].T.tocsr()
            assert abs(existing-total).sum()/total.sum()<2e-5
            stored['details']=sparse.vstack(pieces,format='csr')
            print('sparse contributions',stored['details'].nnz,'relative difference',abs(existing-total).sum()/total.sum())
        stored[tag]=bylayer.reshape(48,N,5,width)
        for j in range(N):
            sl=slice(j*M,(j+1)*M)
            config=dict(band=band_name(j),first_row=int(y[j,0]),last_row=int(y[j,-1]))
            xx=bylayer[:,sl].sum(axis=1)
            share=xx/xx.sum()
            gx=bylayer[:,sl]@gain[sl]
            q=quantiles(share)
            per_layer_test=np.stack([pieces[i][sl][:,test].sum() for i in range(48)])
            if tag=='registered':
                yy=bylayer[:,sl]
                obs_s=rate(obs[sl][:,common])
                all_in=inside[:,sl].all(0)
                count=(yy>0).sum(0)
                summary.append(dict(**config,nonzero_layers=int((xx>0).sum()),max_layer=xx.argmax(),max_fraction=share.max(),
                    q05=q[0],q50=q[1],q95=q[2],q05_samz_um=z[q[0]],q50_samz_um=z[q[1]],q95_samz_um=z[q[2]],
                    fraction_indices_0_15=share[:16].sum(),pct_ge1=100*share[share>=.01].sum(),
                    n_ge1=int((share>=.01).sum()),layers_ge1=' '.join(str(i) for i in np.flatnonzero(share>=.01)),
                    measured_fraction_with_full_field_of_view=obs_s[all_in].sum()/obs_s.sum(),
                    median_count_at_measured_bins=np.median(count[obs_s>0]),prediction_nonzero_bins=(count>0).sum(),
                    measured_nonzero_bins=(obs_s>0).sum(),shared_fraction_of_measurement=obs_s.sum()/obs[sl].sum()))
            for i in range(48):
                layers.append(dict(**config,model=tag,layer=i,samz_um=z[i],folder=rows[i]['folder'],
                    uniform_rate=xx[i],uniform_share=share[i],with_gain_rate=gx[i],with_gain_share=gx[i]/gx.sum(),
                    heldout_uniform_rate=per_layer_test[i],nonzero_bins=int((bylayer[i,sl]>0).sum()),
                    registered_error_bins=offset_err[i],registered_alignment_supported=int(offset_err[i]<=3)))
            for mask,basis in [(common,'shared'),(test,'heldout')]:
                a,b=obs[sl][:,mask],total[sl][:,mask]
                for mode,v in [('uniform',b),('row_gain',b.multiply(gain[sl,None]).tocsr())]:
                    scores.append(dict(**config,model=tag,angles=basis,weight=mode,**all_stats(a,v)))
    with h5py.File(file('slices.h5'),'x') as h:
        h.attrs.update(order='layer, slice, row within slice, column within slice',units='retained counts/s with frozen A3 gain',
            projection='TF57 8.1, axes zero-based 4x4 analysis bins, phi major and mu fast',
            sparse_rows='measured CSR uses flattened pixel_id positions. layer_angular CSR row = layer * 12600 + position.',
            registered='fixed A2 registration. geometry uses nominal tilt and its fitted translation. Neither is refitted.',
            uncertain_layers='0 through 15. Shared angular support only for predictions, measured includes unsupported angles.')
        for k,v in dict(center_row=centers,rows=y,columns=x,pixel_id=pixels.reshape(N,5,width),phi_mu=proj,
            registered=stored['registered'],geometry=stored['geometry'],samz_um=z,inside=inside.reshape(48,N,5,width),
            train=train,test=test,row_gain=row_gain[y],path_x=inner,path_y=outer.reshape(48,N,5),offset_error_bins=offset_err).items():
            save(h,k,v)
        pack(h,'measured',obs)
        pack(h,'layer_angular',stored['details'])
    table('bands.csv',summary)
    table('layers.csv',layers)
    table('scores.csv',scores)
    for a in summary:
        print(a['band'],a['nonzero_layers'],a['q05'],a['q50'],a['q95'],a['max_layer'],round(a['fraction_indices_0_15'],4),a['median_count_at_measured_bins'])
if __name__=='__main__':main()

