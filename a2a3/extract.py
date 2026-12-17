"""Extract a sparse set of (phi,mu,y,x) intensities, in 4 x 4 detector bins."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from inventory import source,collect,angles
import numpy as np,h5py,hdf5plugin,time,io
from concurrent.futures import ThreadPoolExecutor
from scipy import sparse
t0=time.monotonic()
folder=here/'layers'
folder.mkdir(exist_ok=True)
assert folder.resolve().parent==here
def extract(i,p,k):
    dest=folder/f'L{i:02d}.npz'
    if dest.exists():return
    with h5py.File(p,'r') as f:
        m=f[k+'/measurement'];order,phi,mu=angles(m)
        a=m['pco_ff']
        assert a.is_virtual and a.shape==(1640,1024,1024)
        src=a.virtual_sources()
        assert len(src)==41
        paths=[source(p.parent/s.file_name) for s in src]
        assert len(set(paths))==41
        b=np.empty((41,40,256,256),np.float32)
        pending=[pool.submit(pth.read_bytes) for pth in paths[:2]]
        for j,slot in enumerate(src):
            blob=pending.pop(0).result()
            if j+2<len(src):pending.append(pool.submit(paths[j+2].read_bytes))
            lo,hi=slot.vspace.get_select_bounds()
            assert lo==(j*40,0,0) and hi==(j*40+39,1023,1023),(lo,hi)
            with h5py.File(io.BytesIO(blob),'r') as stream:
                ds=stream[slot.dset_name]
                assert ds.shape==(40,1024,1024) and not ds.is_virtual and ds.external is None
                raw=ds[:]
            assert (raw.max((1,2))>0).all()
            av=raw.reshape(40,256,4,256,4).sum(2,dtype='u4').sum(3,dtype='u4')/16
            b[j]=av[order[j]%40]
    x=b.reshape(1640,-1)
    x-=np.median(x[:,::13],axis=1)[:,None]
    x-=np.median(x[::7],axis=0)
    noise=np.median(np.abs(x[::20]))*1.4826
    x[x<12]=0
    s=sparse.csr_matrix(x)
    with dest.open('xb') as out:sparse.save_npz(out,s)
    print('layer',i,'time',round(time.monotonic()-t0,1),'sigma',round(float(noise),2),'sum',round(float(s.sum())),'nonzero',s.nnz,flush=True)
with ThreadPoolExecutor(2) as pool:
    items={i:(p,k) for i,p,k in collect() if i>=0}
    # Start with a coarse stack spanning the whole volume.
    for step in [10,5,1]:
        for i in range(0,61,step):extract(i,*items[i])

