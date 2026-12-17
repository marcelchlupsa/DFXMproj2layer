from pathlib import Path
import scipy.sparse
import ast,json,h5py,hdf5plugin,numpy as np,time,io
from concurrent.futures import ThreadPoolExecutor
out=Path(__file__).resolve().parent
r,errors=json.load(open(out/'index.json'))
direct=[]
for err in errors:
    p,k=ast.literal_eval(', '.join(err.split(', ',2)[:2])+')')
    with h5py.File(p) as f:
        g=f[k]
        if 'ccmth' not in g['title'].asstr()[()]:continue
        v=g['measurement/ccmth'][:]
        direct.append(dict(path=p,scan=k,cc=float(v.min()),end=float(v.max()),title=g['title'].asstr()[()],shape=list(g['measurement/pco_ff'].shape),axes=True))
groups={}
for x in r:groups.setdefault(x['path'],[]).append(x)
series=[sorted(a,key=lambda x:float(x['scan'])) for a in groups.values() if np.ptp([x['cc'] for x in a])>.0001]
series.sort(key=lambda a:abs(a[0]['cc']-5.95784))
tasks=direct+sum(series,[])
for x in tasks:x['id']=Path(x['path']).stem[23:]+'_'+x['scan']
if not (out/'selected.json').exists(): json.dump(tasks,open(out/'selected.json','x'),indent=1)
def read(path):return path.read_bytes()
start=time.time()
with ThreadPoolExecutor(2) as pool:
 for x in tasks:
    name=x['id']; dest=out/(name+'.npz')
    if dest.exists():continue
    with h5py.File(x['path'],'r') as h:
        a=h[x['scan']+'/measurement/pco_ff']
        n,y,w=a.shape
        if x['axes']:
            raw=a[:]
            v=h[x['scan']+'/measurement/ccmth'][:]
            assert (raw.max((1,2))>0).all()
            z=raw.sum(0,dtype='u4')
            per=np.stack([raw[v==t].sum(0,dtype='u4') for t in np.unique(v)])
            np.savez(dest,raw=z,per=per,angles=np.unique(v))
        elif 'proj_redo' in name:
            with h5py.File(out.parent/'tf57'/f'scan{int(float(x["scan"])):02}.h5') as cached:
                b=cached['avg_times_8'][:].reshape(n,256,256).astype('f')/8
            np.savez(dest,avg=b.sum(0),signal=np.asarray(__import__('scipy').sparse.load_npz(out.parent/'tf57'/f'scan{int(float(x["scan"])):02}.npz').sum(0)).reshape(256,256))
        else:
            z=np.zeros((y,w),'u4');b=np.empty((n,256,256),'f');i=0
            src=a.virtual_sources()
            def submit(j):return pool.submit(read,Path(x['path']).parent/src[j].file_name)
            pending=[submit(j) for j in range(min(2,len(src)))]
            for j,s in enumerate(src):
                buf=pending.pop(0).result()
                if j+2<len(src):pending.append(submit(j+2))
                with h5py.File(io.BytesIO(buf),'r') as f: raw=f[s.dset_name][:n-i]
                assert (raw.max((1,2))>0).all()
                z+=raw.sum(0,dtype='u4')
                b[i:i+len(raw)]=raw.reshape(len(raw),256,4,256,4).sum(2,dtype='u4').sum(3,dtype='u4')/16
                i+=len(raw)
            assert i==n
            b-=np.median(b[:,::4,::4],axis=(1,2))[:,None,None]
            b-=np.median(b[::7],axis=0)
            b[b<12]=0
            np.savez(dest,raw=z,signal=b.sum(0))
    print(name,round(time.time()-start,1),flush=True)


