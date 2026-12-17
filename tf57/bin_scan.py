"""Read only the 11 fscan2d groups. Preserve 4x4 block averages in units of 1/8 count."""
from pathlib import Path
import h5py, numpy as np, hdf5plugin, time
root=Path(r'data/CuAlMn_nov2025_remount\CuAlMn_nov2025_remount_energy_mosa_quenched_tf57_proj_redo')
out=Path(__file__).resolve().parent
start=time.time()
with h5py.File(root/(root.name+'.h5'),'r') as f:
    for i in range(1,12):
        dest=out/f'scan{i:02}.h5'
        g=f[f'{i}.1']
        m=g['measurement']
        a=m['pco_ff']
        assert a.shape==(1640,1024,1024)
        assert all((root/s.file_name).is_file() for s in a.virtual_sources())
        phi=m['phi'][:].reshape(41,40)
        mu=m['mu_center'][:].reshape(41,40)
        order=np.argsort(mu,axis=1)
        ix=order+40*np.arange(41)[:,None]
        assert np.all(np.diff(phi.mean(1))>0)
        assert np.allclose(mu.ravel()[ix],10.45+np.arange(40)*.1,atol=.01)
        if dest.exists():
            with h5py.File(dest,'r') as old: assert old.attrs['complete']
            continue
        with h5py.File(dest,'x') as h:
            h.attrs['ccmth']=g['instrument/positioners/ccmth'][()]
            h.attrs['source']=a.name
            for key in ('phi','mu_center','fpico3','fpico4','sec'):
                h[key]=m[key][:][ix]
            h['raw_frame']=ix
            b=h.create_dataset('avg_times_8',(41,40,256,256),'u2')
            for j in range(41):
                x=a[j*40:j*40+40]
                assert x.min(axis=(1,2)).size==40 and np.all(x.max(axis=(1,2))>0)
                s=x.reshape(40,256,4,256,4).sum(2,dtype='u4').sum(3,dtype='u4')
                assert s.max()<131071
                b[j]=((s+1)//2)[order[j]]
            h.attrs['complete']=True
        print(i,round(time.time()-start,1),'s')
