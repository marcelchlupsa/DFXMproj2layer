"""Independent reader and round-trip tests for B3. No fitting imports."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import csv,json
from panel import path,h5py,np,sparse
def pixel(group,pid):
    if not bool(group['analyzed'][pid]):
        raise LookupError('Not analyzed')
    lo,hi=group['pixel_offsets'][pid:pid+2]
    return group['peaks'][int(lo):int(hi)]

def verify():
    result={}
    with h5py.File(path('catalog.h5'),'r') as h:
        a=h['acquisition']
        pids=a['pixel_id'][:]
        raw=a['unthresholded'][:]
        bg=a['background'][:]
        obs=a['signal'][:]
        discarded=h['diagnostics/discarded'][:]
        assert not len(h['associations'])
        assert np.array_equal(pids,a['row'][:]*256+a['column'][:])
        assert np.array_equal(obs.reshape(len(pids),-1).T,sparse.load_npz(path('../tf57/scan08.npz'))[:,pids].toarray())
        assert np.array_equal(raw-bg,a['corrected'][:])
        assert np.array_equal(obs>0,a['mask'][:])
        xy=a['motors_deg'][:].reshape(2,-1).T
        with h5py.File(path('../tf57/scan08.h5'),'r') as src:
            assert np.array_equal(xy,np.stack([src['phi'][:].ravel(),src['mu_center'][:].ravel()],1))
            for i,pid in enumerate(pids):
                y,x=divmod(int(pid),256)
                assert np.array_equal(8*raw[i],src['avg_times_8'][:,:,y,x])
                if obs[i].sum()>0:
                    assert np.allclose(np.average(xy,weights=obs[i].ravel(),axis=0),a['com_deg'][i])
                else:assert np.isnan(a['com_deg'][i]).all()
        trials=h['diagnostics/mixture_trials'][:]
        unique=set()
        with path('comparison.csv').open() as f:comparison=list(csv.DictReader(f))
        for name in ('single','darling','mixture'):
            g=h[name]
            p=g['peaks'][:]
            offsets=g['pixel_offsets'][:]
            assert len(offsets)==65537 and offsets[0]==0 and offsets[-1]==len(p)
            assert np.array_equal(np.diff(offsets),g['detection_count'][:])
            assert np.array_equal(np.flatnonzero(g['analyzed'][:]),np.sort(pids))
            try:
                pixel(g,0)
            except LookupError:pass
            else:raise AssertionError('unsampled treated as empty')
            assert len(pixel(g,pids[-1]))==0
            assert len(set(p['id']))==len(p) and unique.isdisjoint(p['id'])
            unique.update(p['id'].tolist())
            assert np.isnan(p['peak_ccmth_deg']).all() and np.isnan(p['strain']).all()
            if name=='darling':assert np.isnan(p['amplitude']).all() and np.isnan(p['integral_counts_deg2']).all()
            else:assert np.isfinite(p['integral_counts_deg2']).all()
            assert np.linalg.eigvalsh(p['cov_deg2']).min()>-1e-10
            errors=[]
            for i,pid in enumerate(pids):
                rows=pixel(g,pid)
                item=next(q for q in comparison if q['method']==name and int(q['panel'])==i+1)
                assert len(rows)==int(item['k12'])
                assert (rows['panel_id']==i+1).all() and (rows['pixel_id']==pid).all()
                lo,hi=map(int,offsets[pid:pid+2])
                cells=g['assigned'][lo:hi]
                assert (cells>=0).all()
                assert np.allclose(cells.sum((1,2)),rows['assigned_sum'])
                assert np.allclose(cells.max((1,2)),rows['sample_max'])
                assert np.allclose(cells.sum(0),obs[i],rtol=0,atol=1e-9)
                if name=='darling':
                    assert np.max((cells>0).sum(0))<=1
                    for cell,v in zip(cells,rows):
                        assert np.allclose(np.average(xy,axis=0,weights=cell.ravel()),v['center_deg'])
                if name=='mixture' and len(rows):
                    options=trials[trials['panel_id']==i+1]
                    chosen=options[options['selected']]
                    assert len(chosen)==1 and chosen[0]['k']==len(rows)
                    assert chosen[0]['score']==options['score'].min()
                by_mass=rows[np.argsort(-rows['assigned_sum'])]
                by_height=rows[np.argsort(-rows['sample_max'])]
                assert sorted(by_mass['id'])==sorted(by_height['id'])
                model=g['model_components'][lo:hi].sum(0)
                errors.append([float(np.max(abs(raw[i]-(bg[i]+cells.sum(0)+discarded[i])))),
                     float(np.max(abs(raw[i]-(bg[i]+model+g['shape_residual'][i]+discarded[i]))))])
                if obs[i].any():
                    e=np.linalg.norm(g['heldout_predictions'][i]-obs[i])/np.linalg.norm(obs[i].astype('d'))
                    assert np.isclose(e,float(item['interleaved_nrmse']))
            assert np.max(errors)<1e-9
            result[name]=dict(peak_rows=len(p),max_assignment_closure_counts=max(u[0] for u in errors),
                             max_model_closure_counts=max(u[1] for u in errors),weak_support=int(p['weak_support'].sum()))
        g=h['synthetic_rank_swap']
        assert np.array_equal(g['pixel_offsets'][:],[0,0,1,3,5])
        winners=[]
        for pid in range(4):
            rows=pixel(g,pid)
            lo,hi=map(int,g['pixel_offsets'][pid:pid+2])
            assert np.allclose(g['assigned'][lo:hi].sum(0),g['signal'][pid])
            if pid>=2:
                ordered=rows[np.argsort(-rows['assigned_sum'])]
                winners.append(float(ordered['center_deg'][0,0]))
                assert np.array_equal(np.sort(ordered['id']),pixel(g,pid)['id'])
        assert winners[0]<3.5<winners[1]
        with path('peaks.csv').open() as f:
            flat=list(csv.DictReader(f))
        assert len(flat)==len(unique) and {int(x['id']) for x in flat}==unique
        result.update(checked_samples=int(raw.size),rank_swap_winning_phi_deg=winners,unmeasured_guard=True,
                      selected_models_converged=bool(trials[trials['selected']]['converged'].all()),tested_ids=len(unique))
    print(result)
    with path('checks.json').open('x') as f:json.dump(result,f,indent=2)
if __name__=='__main__': verify()

