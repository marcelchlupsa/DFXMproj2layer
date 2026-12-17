import sys
from pathlib import Path
base=Path(__file__).resolve().parent.parent/'tf57_slices'
sys.path.insert(0,str(base))
from slices import *
from projection import pr
out=base.parent/'s05'
sec=float(pr['exposure_s'])
with h5py.File(out/'raw-1.h5') as h:
 raw=h['raw'][:,8:12,500:504].astype(float);med=h['median'][:]
with (out/'peaks.csv').open() as f:rows5=[a for a in csv.DictReader(f) if a['source']=='measured']
for k,t in [(1,42),(2,23),(4,12)]:
 f=4//k
 with h5py.File(out/f'bin{k}.h5') as h:
  mask=h['train'][:]|h['test'][:]
  ny,w=h.attrs['shape']
  ix=np.arange(ny*w).reshape(ny,w)[2*f:3*f,123*f:124*f].ravel()
  measured=unpack(h['measured'])[ix].toarray().T
 b=raw.reshape(-1,f,k,f,k).mean((2,4)).reshape(-1,f*f)
 assert np.array_equal(b.mean(1),raw.mean((1,2)))
 r=np.floor(b*8+.5)/8 if k==4 else b
 a=r-med[:,None];bg=np.median(a[::7],axis=0);a-=bg
 v=np.where(a>=t,a,0)/sec
 assert np.allclose(v,measured)
 p=np.argmax(v.mean(1)*mask)
 print(k,'angle',p,proj.reshape(2,-1)[:,p], 'raw',b[p].mean(), 'round',r[p].mean(), 'med',med[p], 'bg',bg.mean(), 'corrected range',a[p].min()/sec,a[p].max()/sec,'max any',v[mask].max(), 'max mean',v[p].mean(), 'angle sum',v[mask].sum(0).mean())
 print('all',v.sum(0).mean(),'raw sum',b[mask].mean(1).sum(), 'same 12',np.where(a[mask]>=12,a[mask],0).mean(1).sum()/sec)
 rr=[row for row in rows5 if int(row['bin'])==k and 400<=int(row['detector_row'])*k<404 and 500<=int(row['detector_column'])*k<504]
 print(len(rr),sum(float(row['rate']) for row in rr)/f**2)
 if k==1: ref=v.reshape(-1,4,4);init=a.mean(1)
 print('using common curve',np.where(init[mask]>=t,init[mask],0).sum()/sec)
 assert np.isclose(sum(float(row['rate']) for row in rr)/f**2,v.sum(0).mean())
 control=ref.reshape(-1,f,k,f,k).mean((2,4))
 assert np.allclose(control.mean((1,2)),ref.mean((1,2)))
 print('fixed processing',control[mask].sum(0).mean(),'raw max',b[mask].max(),'1024 rejected',sum(a[1024]<t))

