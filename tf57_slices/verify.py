"""Read-back checks for slice intensities, signal conservation and stable correspondence IDs."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from slices import *
from PIL import Image
def records(name):
    with file(name).open() as f:return list(csv.DictReader(f))
def main():
    with h5py.File(file('slices.h5'),'r') as h:
        ids=h['pixel_id'][:].ravel()
        mask=h['train'][:]|h['test'][:]
        test=h['test'][:]
        m=unpack(h['measured'])
        a=unpack(h['layer_angular'])
        cube=h['registered'][:].reshape(48,-1)
        assert np.array_equal(ids,flat)
        assert not np.any(h['train'][:]&test)
        assert test.sum()==352 and mask.sum()==1443
        assert np.allclose(rate(a).reshape(48,-1),cube)
        assert not a[:,~mask].nnz
        assert (m-observed()[:,flat].T).nnz==0
        assert np.allclose(gain,h['row_gain'][:].repeat(width).ravel())
    with h5py.File(full('layer_volume.h5'),'r') as h:
        ref=h['contribution'][:].reshape(48,-1)[:,flat]
        assert np.allclose(ref,cube,atol=1e-4,rtol=2e-5)
    n=len(flat)
    pred=sum([a[i*n:(i+1)*n] for i in range(48)])
    previous=sparse.load_npz(full('TF57_predicted.npz'))[:,flat].T
    err=float(abs(pred-previous).sum()/previous.sum())
    assert err<1e-5
    with h5py.File(file('peaks.h5'),'r') as h:
        p=h['projection_peaks'][:];pos=h['position'][:];src=h['layer_peaks'][:]
        fp=h['footprints'][:];cand=h['overlap'][:];ms=h['projection_rate'][:]
        op=unpack(h['projection_assignments']);lay=unpack(h['layer_assignments'])
        prior=int(h.attrs['prior_b4_detections'])
        assert np.array_equal(flat[pos],p['pixel'])
        assert np.allclose(rate(op),p['assigned_counts'])
        assert np.allclose(rate(lay),src['assigned_counts'])
        assert set(p['id']).isdisjoint(src['id'])
        assert len(set(src['id']))==len(src) and len(np.unique(p['id']))==len(p)
        assert np.allclose(np.bincount(pos,weights=ms,minlength=n),rate(m[:,mask]))
        assert np.array_equal(fp['position'][cand['footprint']],pos[cand['projection_peak']])
        idx=src['layer'][fp['layer_peak']].astype('i8')
        by=np.bincount(idx*n+fp['position'],weights=fp['rate'],minlength=48*n).reshape(48,-1)
        assert np.allclose(by,cube,rtol=2e-5,atol=1e-4)
        a1=p[cand['projection_peak']]
        a2=src[fp['layer_peak'][cand['footprint']]]
        assert np.allclose(np.linalg.norm(a1['center_deg']-a2['center_deg'],axis=1),cand['distance_deg'])
        assert np.array_equal(cand['near'],cand['distance_deg']<=.15)
        assert np.array_equal(cand['strong_support'],(a1['support']>=3)&(a2['support']>=3)&~a1['edge']&~a2['edge'])
        assert np.all(cand['shared_cells']>0)
        footprint_sum=np.bincount(cand['footprint'],weights=cand['overlap_rate'],minlength=len(fp))
        assert np.all(footprint_sum<=fp['rate']+1e-6)
    with h5py.File(file('support.h5'),'r') as h:
        assert np.array_equal(h['peak_id'][:],p['id'])
        overlap=h['overlap'][:];screen=h['screened'][:]
        assert np.all(screen<=overlap+1.e-7)
        # Independently recover the entire unscreened overlap using measured support.
        residual=[]
        for i in range(48):
            predicted_on_support=a[i*n:(i+1)*n].multiply(m.sign())
            expected=rate(predicted_on_support)
            actual=np.bincount(pos,weights=overlap[:,i],minlength=n)
            assert np.allclose(actual,expected,rtol=2e-5,atol=1e-4)
            residual.append(float(np.abs(expected-actual).sum()))
        overlap_error=sum(residual)/overlap.sum()
        summary=h['eligible'][:]
    for r in records('bands.csv'):
        j=int(r['band'][1:])-1
        sl=slice(j*M,(j+1)*M)
        rates=cube[:,sl].sum(1)
        assert int(r['nonzero_layers'])==np.count_nonzero(rates)
        assert int(r['q50'])==quantiles(rates)[1]
    assert len(records('layers.csv'))==960 and len(records('peak_layers.csv'))==len(p)
    assert len(records('subset_scores.csv'))==60
    for j in range(N):
        sl=slice(j*M,(j+1)*M)
        original=all_stats(m[sl][:,test],pred[sl][:,test])
        with_gain=all_stats(m[sl][:,test],pred[sl][:,test].multiply(gain[sl,None]).tocsr())
        assert np.isclose(original['local_angular_cosine'],with_gain['local_angular_cosine'])
    dims={}
    for name in [band_name(j) for j in range(N)]+['overview','rays','peak_layers','subsets']:
        with Image.open(file(name+'.png')) as im:
            assert im.format=='PNG' and im.width>=2000
            dims[name]=im.size
            im.verify()
    report=dict(bands=N,positions=n,layer_count=48,reference_error=err,overlap_error=float(overlap_error),
        projection_peaks=len(p),native_layer_peaks=len(src),b4_reproduced=prior,eligible=int(summary.sum()),
        all_overlap_pairs=len(cand),screened_pairs=int(np.sum(cand['near']&cand['strong_support'])),pngs=dims)
    print(report)
    with file('checks.json').open('x') as f:json.dump(report,f,indent=2)
if __name__=='__main__':main()

