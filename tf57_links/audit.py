"""Read the B4 files back, independently check conservation and graph integrity."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from extract import local,h5py,np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from PIL import Image
import json,csv
def verify():
    with h5py.File(local('native.h5'),'r') as h:
        p=h['peaks'][:]; anchors=h['anchors'][:]
        roi=h['analyzed'][:];grid=h['motors_deg'][:].reshape(2,-1).T
        offset=h['pixel_offsets'][:]
        steps=h['assignment_offsets'][:];k=h['angular_index'][:];data=h['assigned_counts'][:]
        assert np.array_equal(h['counts'][:].ravel(),np.diff(offset))
    n=len(p)
    assert len(set(p['id']))==n and len(offset)==65537 and offset[0]==0 and offset[-1]==n
    assert np.array_equal(np.repeat(np.arange(65536),np.diff(offset)),p['pixel_id'])
    assert np.array_equal(np.diff(steps),p['support_cells'])
    assert np.array_equal(p['weak_support'],p['support_cells']<3)
    assert np.allclose(np.add.reduceat(data,steps[:-1]),p['assigned_sum'])
    assert np.allclose(np.maximum.reduceat(data,steps[:-1]),p['sample_max'])
    assert np.allclose(np.add.reduceat(data[:,None]*grid[k],steps[:-1],axis=0)/p['assigned_sum'][:,None],p['center_deg'])
    idx=np.repeat(p['pixel_id'],np.diff(steps))
    a=sparse.csc_matrix((data,(k,idx)),shape=(1640,65536))
    b=sparse.load_npz(local('../tf57/scan08.npz')).tocsc()
    subset=np.flatnonzero(roi)
    assert a.nnz==len(data) and (a[:,subset]-b[:,subset]).nnz==0
    with h5py.File(local('../tf57_peaks/catalog.h5'),'r') as h:
        panel=p[np.isin(p['pixel_id'],anchors)]
        orig=h['darling/peaks'][:]
        assert len(panel)==65
        for key in set(p.dtype.names)&set(orig.dtype.names):
            assert np.array_equal(panel[key],orig[key]),key
    with h5py.File(local('associations.h5'),'r') as h:
        edges=h['pixel_edges'][:]
        raw=h['candidates'][:]
    adjacent=[(i,i+stride) for i in subset for stride in (1,256) if i+stride in set_lookup(subset)
              and (stride==256 or i%256!=255)]
    assert np.array_equal(adjacent,edges)
    expected=np.prod(np.diff(offset)[edges],axis=1).sum()
    with h5py.File(local('screened.h5'),'r') as h:
        t=h['candidates'][:];uid=h['group_id'][:];size=h['group_size'][:]
        assert np.array_equal(h['detection_id'][:],p['id'])
        stable=h['also_at_both_costs'][:]
        assert not (stable&~t['retained']).any()
        assert np.array_equal(h['indirect_only'][:],(uid[t['a']]==uid[t['b']])&~t['retained'])
    for key in t.dtype.names:
        if key not in ('reason','retained'):assert np.array_equal(raw[key],t[key],equal_nan=True)
    assert len(t)==expected and len(np.unique(t['a'].astype('i8')*n+t['b']))==len(t)
    assert np.array_equal(p['id'][t['a']],t['parent_id']) and np.array_equal(p['id'][t['b']],t['candidate_id'])
    assert np.allclose(np.linalg.norm(p['center_deg'][t['a']]-p['center_deg'][t['b']],axis=1),t['distance_deg'])
    assert set(zip(t['pixel_a'],t['pixel_b'])).issubset(set(adjacent))
    for side,key in [('a','pixel_a'),('b','pixel_b')]:
        assert np.array_equal(p['pixel_id'][t[side]],t[key])
        for which in ['direct','context','retained']:
            pick=t[t[which]]
            assert len(set(zip(pick[side],pick['step'])))==len(pick)
    ok=t[t['retained']]
    assert (ok['context']&ok['direct']).all()
    assert (ok['context_sides']>0).all() and not np.any(ok['weak']|ok['edge']|ok['split_candidate']|ok['merge_candidate'])
    assert np.all((ok['context_cost_deg']-.35*ok['distance_deg'])/.65<=.100000001)
    assert np.all((ok['context_margin_deg']>=.03)&(ok['direct_margin_deg']>=.03))
    graph=sparse.coo_matrix((np.ones(len(ok)),(ok['a'],ok['b'])),shape=(n,n))
    count,labels=connected_components(graph,directed=False)
    assert count==len(set(uid))
    assert np.all(uid[ok['a']]==uid[ok['b']])
    assert np.array_equal(np.bincount(labels)[labels],size)
    assert len(set(zip(uid,p['pixel_id'])))==n
    rank=np.empty(n,dtype=int)
    for pid in subset:
        start,end=offset[pid:pid+2]
        ranking=np.argsort(-p['assigned_sum'][start:end],kind='stable')
        rank[start+ranking]=np.arange(1,len(ranking)+1)
    flips=(rank[ok['a']]!=rank[ok['b']])
    multi=(np.diff(offset)[ok['pixel_a']]>1)&(np.diff(offset)[ok['pixel_b']]>1)
    cross=(rank[ok['a']]==1)^(rank[ok['b']]==1)
    ctrl=json.loads(local('fresh_controls.json').read_text())
    assert ctrl['rank_swap']['v2']['correct_middle']==32 and ctrl['small_jump']['v2']['selected_middle']==0
    assert ctrl['continuous_013']['v2']['selected_middle']==0 and ctrl['jump_006']['v2']['selected_middle']==16
    with local('review.csv').open() as f:assert sum(1 for _ in csv.DictReader(f))==int((t['distance_deg']<=.25).sum())
    with local('groups.csv').open() as f:assert [int(v['id']) for v in csv.DictReader(f)]==p['id'].tolist()
    dims={}
    for name in ['neighbors','ambiguity','spatial','stress_tests']:
        with Image.open(local(name+'.png')) as im:
            dims[name]=list(im.size)
            im.verify()
    record=dict(pixels=len(subset),adjacent=len(adjacent),nonzero_cells=len(data),reconstruction_errors=0,
            anchor_entries=len(panel),n_detections=n,candidates=len(t),links=len(ok),unique_pixels_with_links=len(np.unique(p['pixel_id'][size>1])),
            verified_nontrivial_groups=len(np.unique(uid[size>1])),unlinked_peaks=int((size==1).sum()),stable_links=int(stable.sum()),
            links_with_multiple_detections_at_both_ends=int(multi.sum()),rank_changed=int((flips&multi).sum()),
            first_rank_changed=int((cross&multi).sum()),png=dims)
    print(record)
    with local('checks.json').open('x') as f:json.dump(record,f,indent=2)
def set_lookup(ids):
    if not hasattr(set_lookup,'cache'):set_lookup.cache=set(ids)
    return set_lookup.cache
if __name__=='__main__':verify()

