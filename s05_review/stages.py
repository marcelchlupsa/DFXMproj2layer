"""Fixed-D21 pair sensitivity checks for S05. Experiments do not refit registration."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from counts import *
from projection import grids,weights,z,times
from scipy.ndimage import gaussian_filter
from slices import meta
def merge(y,anchors,shape):
    if min(y[anchors])<=0:return -1
    a,n=properties.local_max_label(np.ascontiguousarray(y.reshape(shape),dtype=float),loop_outer_dims=False)
    return int(a.flat[anchors[0]]==a.flat[anchors[1]])
def main():
    with h5py.File(path) as h:
        raw=sparse.vstack([unpack(h[f'L{l}/native']) for l in layers]).tocsr()
        step=np.ptp(grids[layers],axis=0).max((1,2))
        assert max(step)<.001
    R=raw.multiply((meta['registered']['gain']*weights(z)[L]/times[L])[:,None]).tocsr()
    native=(F.T@R).toarray()
    assert np.allclose(rate(R),S['assigned_counts']*(meta['registered']['gain']*weights(z)[L]/times[L]))
    native_top=field(R)
    print('max grid deviations',step)
    records=[]
    for i in events:
        x=pos[i];a,b=D['s'][list(choose(i))]
        pair=np.array([a,b])
        near=speak[pair];pre=native_top[pair]
        assert label[x,near[0]]==i and label[x,near[1]]==i
        rec=dict(**loc(i),main_layer=L[a],offset_layer=L[b],separation_um=abs(z[L[a]]-z[L[b]]),samz_step_count=abs(L[a]-L[b]))
        for name,y,q,shape in [
          ('pair_native',(F[pair,x].T@R[pair]).toarray()[0],pre,(33,40)),
          ('pair_interpolated',(F[pair,x].T@A[pair]).toarray()[0],near,(41,40)),
          ('all_native',native[x],pre,(33,40)),
          ('two_layers',layer_signal(x,L[a])+layer_signal(x,L[b]),near,(41,40)),
          ('all_interpolated',model[x],near,(41,40)),
          ('blur_050',gaussian_filter(model[x].reshape(41,40),.5,mode='constant').ravel(),near,(41,40)),
          ('blur_100',gaussian_filter(model[x].reshape(41,40),1.,mode='constant').ravel(),near,(41,40))]:
            rec[name]=merge(y,q,shape)
        assert rec['all_interpolated']==int(ablate(i)['merged_in_model'])
        rec['helps_both']=int(min(ablate(i)['core_delta'],ablate(i)['neighborhood_delta'])>0)
        records.append(rec)
    # Recompute every layer from the cached raw strips for global half-bin path offsets.
    sys.path.insert(0,str(root.parent/'s05_raw'))
    import run
    from compare import transform
    import compare
    orig=list(compare.param)
    affected=np.array([pos[i] for i in events])
    shifts=[(0,0),(.5,0),(-.5,0),(0,.5),(0,-.5)]
    pred=np.zeros((len(shifts),len(affected),1640))
    for l in layers:
        s,lo,shape,*_=run.prep(l,4)
        for j,(dx,dy) in enumerate(shifts):
            compare.param=[orig[0]+dx,orig[1]+dy,*orig[2:]]
            tr=transform(l,4,lo,shape[0])[:,affected]
            pred[j]+=(run.op[l]@(s.astype('d')@tr)).T.toarray()*(meta['registered']['gain']*weights(z)[l]/times[l])*mask
    compare.param=orig
    assert np.allclose(pred[0],model[affected])
    for k,i in enumerate(events):
        q=speak[D['s'][list(choose(i))]]
        for j,name in enumerate(['base','right','left','down','up']):
            records[k][name]=merge(pred[j,k],q,(41,40))
    write('stages.csv',records)
    for name in list(records[0])[8:]:
        print(name,np.unique([r[name] for r in records],return_counts=True))
    print('changed full',sum(r['all_native']!=r['base'] for r in records))
    print('spatial flips',sum(any(r[k]!=r['base'] and r[k]!=-1 for k in ['right','left','up','down']) for r in records))
    print('missing spatial',sum(any(r[k]==-1 for k in ['right','left','up','down']) for r in records))
    for j in records:
        if j['column']==125:print(j)
if __name__=='__main__':main()
