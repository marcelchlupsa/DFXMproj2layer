from pathlib import Path
import sys,io,time
from concurrent.futures import ThreadPoolExecutor
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'tf57_match'))
from projection import *
from metadata import source,master,angles
import hdf5plugin
def run(root):
    start=time.monotonic()
    with h5py.File(local('../tf57_slices/slices.h5')) as f:paths=f['path_y'][:,4]
    for i in [-1,*range(26,35)]:
        dest=out/f'raw{i}.h5'
        if dest.exists():
            with h5py.File(dest) as h:assert h.attrs['complete']
            continue
        r=pr if i<0 else rows[i]
        lo,hi=(392,412) if i<0 else (4*(int(paths[i,0])-2),4*(int(paths[i,-1])+4))
        p=master(root,r['folder'])
        with h5py.File(p) as f:
            m=f[r['scan']+'/measurement']
            order,phi,mu=angles(m)
            assert np.array_equal([phi,mu],proj if i<0 else grids[i])
            src=m['pco_ff'].virtual_sources()
            assert len(src)==len(order)
            files=[source(root,p.parent/s.file_name) for s in src]
        strip=np.empty((len(src),40,hi-lo,1024),'u2')
        med=np.empty((len(src),40),'f')
        with ThreadPoolExecutor(3) as pool:
            pending=[pool.submit(q.read_bytes) for q in files[:4]]
            for j,s in enumerate(src):
                blob=pending.pop(0).result()
                if j+4<len(src):pending.append(pool.submit(files[j+4].read_bytes))
                assert s.vspace.get_select_bounds()==((40*j,0,0),(40*j+39,1023,1023))
                with h5py.File(io.BytesIO(blob)) as h:
                    a=h[s.dset_name]
                    assert a.shape==(40,1024,1024) and not a.is_virtual and a.external is None
                    raw=a[:]
                assert (raw.max((1,2))>0).all()
                idx=order[j]%40
                strip[j]=raw[:,lo:hi][idx]
                b=raw.reshape(40,256,4,256,4).sum(2,dtype='u4').sum(3,dtype='u4')
                if i<0:b=((b+1)//2)*2
                med[j]=np.median(b.reshape(40,-1)[:,::13],axis=1)[idx]/16
        with h5py.File(dest,'x') as h:
            h.attrs['lo']=lo
            h['median']=med.ravel()
            h['raw']=strip.reshape(-1,hi-lo,1024)
            h.attrs['complete']=True
        print(i,lo,hi,round(time.monotonic()-start,1))
if __name__=='__main__':run(Path(sys.argv[1]).resolve(strict=True))

