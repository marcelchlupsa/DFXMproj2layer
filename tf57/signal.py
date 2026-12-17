"""Background removal and sparse storage in canonical (phi, mu, y, x) order."""
import h5py, numpy as np, time
from pathlib import Path
from scipy import sparse
root=Path(__file__).resolve().parent
for n in range(1,12):
    path=root/f'scan{n:02}.h5'
    dest=path.with_suffix('.npz')
    if dest.exists(): continue
    for attempt in range(300):
        try:
            with h5py.File(path,'r') as h:
                if h.attrs.get('complete',False):
                    x=h['avg_times_8'][:].reshape(1640,-1).astype('f')/8
                    break
        except OSError: pass
        time.sleep(3)
    else: raise TimeoutError(path)
    x-=np.median(x[:,::13],axis=1)[:,None]
    x-=np.median(x[::7],axis=0)
    print(n,'noise sigma',np.median(np.abs(x[::20]))*1.4826)
    x[x<12]=0
    s=sparse.csr_matrix(x)
    print(n,'nnz',s.nnz,'sum',s.sum(),'max',s.max())
    sparse.save_npz(dest,s)
    del x
