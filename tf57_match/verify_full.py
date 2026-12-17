"""Local integrity and consistency checks for the 48-layer A2 / A3 run."""
import csv
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import h5py
import numpy as np
from scipy import sparse
from PIL import Image
from projection import (local, recs, rows, times, z, measured, observed, matrix_set,
                        split, zsum, proj, cosine, weights)
from evaluate_stack import measure


def check_input():
    assert len(recs)==50 and recs[0]['scan']=='8.1'
    assert (int(recs[-1]['frames']),int(recs[-1]['encoder_count']))==(342,343)
    assert len(set(r['folder'] for r in rows))==48
    assert np.min(np.diff(z))>0 and np.all(times>0)
    assert np.array_equal(measured()[1],proj)
    assert np.all(np.diff(proj[1],axis=1)>0)
    n=0
    for i,r in enumerate(rows):
        s=sparse.load_npz(local(f'layers/L{i:02d}.npz'))
        s.check_format(full_check=True)
        assert s.shape==(1320,65536) and s.nnz and np.min(s.data)>=12
        assert np.isfinite(s.data).all() and s.has_canonical_format
        assert int(r['frames'])==int(r['encoder_count'])==1320
        n+=s.nnz
    op,shared=matrix_set()
    train,test=split(shared)
    assert (int(train.sum()),int(test.sum()))==(1091,352)
    assert np.all((train|test)==shared) and not np.any(train&test)
    assert all(np.allclose(w.sum(axis=1).A1[shared],1) and np.min(w.data)>=0 for w in op)
    return dict(complete_layers=len(rows),frames=48*1320,retained_before_border=int(n),
                common_channels=int(shared.sum()),test_channels=int(test.sum()))


def check_output():
    out=local('full')
    stats=json.loads((out/'metrics.json').read_text())
    assert stats['ids']==list(range(48))
    with h5py.File(out/'comparison.h5','r') as h:
        dat={k:v[:] for k,v in h.items()}
    assert np.all(np.isfinite([v.max() for v in dat.values()]))
    assert np.array_equal(dat['phi_mu'],proj)
    assert np.allclose(dat['depth_weights'],weights(z))
    assert np.array_equal(dat['z_um'],z)
    assert np.all(dat['heldout_offsets'][:,-1]==(np.arange(48)%4==1))
    obs=observed()
    train,test=dat['train'].ravel(),dat['test'].ravel()
    support=train|test
    p=sparse.load_npz(out/'TF57_predicted.npz')
    assert p.shape==(1640,65536) and not p[~support].nnz and p.data.min()>=0
    assert np.all(np.isfinite(p.data))
    assert np.allclose(zsum(obs[support]),dat['measured'])
    assert np.allclose(zsum(p[support]),dat['registered'])
    assert np.allclose(zsum(p[test]),dat['test_registered'])
    assert np.allclose(p.sum(1).A1.reshape(41,40),dat['angular_registered'])
    for name in ('column','geometry','registered'):
        assert abs(stats[name]['train']['ratio']-1)<1e-5
        assert np.isclose(stats[name]['test']['spatial_cosine'],cosine(dat['test_measured'],dat['test_'+name]))
        assert np.isclose(stats[name]['test']['angular_cosine'],
                          cosine(dat['angular_measured'].ravel()[test],dat['angular_'+name].ravel()[test]))
    values,local_score=measure(obs,p,test)
    assert all(np.isclose(v,stats['registered']['test'][k]) for k,v in values.items())
    assert np.allclose(local_score,dat['local_registered'])
    with h5py.File(out/'layer_volume.h5','r') as h:
        assert h['contribution'].shape==(48,256,256)
        cube=h['contribution'][:]
        assert np.allclose(h['registered'][:]*weights(z)[:,None,None]*stats['registered']['gain'],cube,rtol=2e-5)
        assert np.all(h['inside'][:].sum(axis=0)==h['layers_in_view'][:])
        a=cube.sum(axis=0,dtype='d')
        error=float(abs(a-dat['registered']).sum()/a.sum())
        assert error<2e-5
    with np.load(out/'example_angular.npz') as f:
        X,Y=int(f['TF57_column']),int(f['TF57_row'])
        assert np.allclose(f['contribution'].sum((1,2)),cube[:,Y,X],rtol=2e-5,atol=1e-4)
        assert np.allclose(f['contribution'].sum(0).ravel(),p[:,Y*256+X].toarray().ravel(),rtol=2e-5,atol=1e-4)
        assert np.isclose(f['measured'].sum(),dat['measured'][Y,X])
    with (out/'spatial_offsets.csv').open() as f:
        offsets=list(csv.DictReader(f))
        assert len(offsets)==24 and all(int(r['layer'])%4==1 and r['fit_side']!=r['test_side'] for r in offsets)
    pngs={}
    for stem in ('ray','zsums','registration','residuals','coverage','example_angular','row_response'):
        path=out/(stem+'.png')
        with Image.open(path) as im:
            assert im.format=='PNG' and im.width>=1500 and im.height>=900
            pngs[path.name]=list(im.size)
            im.verify()
        with Image.open(path) as im:
            assert len(set(im.convert('L').getdata()))>128
    return dict(png_dimensions=pngs,registered_samples=int(p.nnz),volume_relative_L1_error=error,
                passed=True)


if __name__=='__main__':
    results=check_input()
    print(results)
    if '--input' not in sys.argv:
        results.update(check_output())
        print(results)
        with local('full/checks.json').open('x',encoding='utf8') as f:
            json.dump(results, f, indent=2)

