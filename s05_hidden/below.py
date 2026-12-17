"""Inspect the signed, pre-cutoff data where a substantial source has no retained counterpart."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from evidence import *
with h5py.File(out.parent/'s05'/'raw-1.h5') as h:
    raw=h['raw'][:]
a=raw.reshape(1640,5,4,256,4).mean((2,4),dtype='f')
def sides(a):return np.concatenate([a[:,:,8:40],a[:,:,216:248]],axis=2)
a-=np.median(sides(a),axis=(1,2))[:,None,None]
a-=np.median(a[::7],axis=0)
sigma=sides(a).std(dtype='d')
data=a[:,:,2:254].reshape(1640,-1).T
assert np.allclose(np.where(data>=6*sigma,data,0)/float(pr['exposure_s']),obs)
byid={int(v):i for i,v in enumerate(S['id'])}
with (out/'prediction_only.csv').open() as f:rows0=list(csv.DictReader(f))
results=[]
for rec in rows0:
    x=(int(rec['row'])-98)*252+int(rec['column'])-2
    s=byid[int(rec['source_id'])]
    weights0=A[s].toarray()[0]*F[s,x]
    assert weights0.max()>0
    weights0/=weights0.max()
    assert not np.any(obs[x,weights0>0])
    # A fixed layer profile is compared to same-pixel non-overlapping translations on the shared grid.
    z0=data[x].astype(float)/sigma
    sub=np.flatnonzero(weights0>0)
    r,c=np.unravel_index(sub,(41,40))
    i,j=np.indices((37-np.ptp(r),39-np.ptp(c)))
    offsets=((i.ravel()+2-r.min())*40+j.ravel()+1-c.min())
    shifted=sub[None,:]+offsets[:,None]
    keep=~np.isin(shifted,sub).any(1)&(obs[x,shifted]==0).all(1)
    shifts=shifted[keep]
    assert mask[shifts].all() and len(shifts)>0
    w=weights0[sub]/np.linalg.norm(weights0[sub])
    score=z0[sub]@w
    controls=z0[shifts]@w
    results.append(dict(**rec,phi=xy[speak[s],0],mu=xy[speak[s],1],at_apex_sigma=z0[speak[s]],max_sigma=z0[sub].max(),profile_score=score,
       alternative_placements=len(controls),percentile=100*np.mean(controls<score),neighbors_above_3sigma=int(sum(z0[sub]>3))))
if __name__=='__main__':
    table('below_cutoff.csv',results)
    print('percentiles',np.percentile([a['percentile'] for a in results],[25,50,75]),sum(a['percentile']>=99 for a in results))

