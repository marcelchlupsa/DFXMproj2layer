"""B4. Native DARLING segmentation of the union of the 12 panel neighborhoods."""
from pathlib import Path
import sys
import numpy as np
import h5py
from scipy import sparse
from importlib.metadata import version

base=Path(__file__).resolve().parent
def local(name):
    p=(base/name).resolve()
    if not p.is_relative_to(base.parent):
        raise ValueError(p)
    return p

def save(h,name,x):
    h.create_dataset(name,data=x,compression='gzip',shuffle=True)

def segment():
    sys.path.insert(0,str(local('../tf57_peaks')))
    from models import native,shape,motors,border,xy
    with h5py.File(local('../tf57_peaks/catalog.h5'),'r') as h:
        anchors=h['acquisition/pixel_id'][:]
        original=h['darling/peaks'][:]
        assert np.array_equal(motors,h['acquisition/motors_deg'][:])
    roi=np.zeros((256,256),bool)
    for p in anchors:
        y,x=divmod(int(p),256)
        roi[y-6:y+7,x-6:x+7]=True
    source=sparse.load_npz(local('../tf57/scan08.npz')).tocsc()
    pids=np.flatnonzero(roi)
    n=np.zeros(65536,dtype=np.int32)
    detections=[]
    values=[]
    angles=[]
    steps=[0]
    for p in pids:
        s=source[:,p].toarray().astype('d').reshape(shape)
        f=native(s)
        assert np.array_equal(f['assigned'].sum(0),s.ravel())
        n[p]=f['count']
        for j,w in enumerate(f['assigned']):
            positive=np.flatnonzero(w)
            idx=2000000000+int(p)*10000+j+1
            detections.append((idx,p,j+1,f['mu'][j],f['cov'][j],w.sum(),w.max(),xy[w.argmax()],
                          len(positive),len(positive)<3,bool(np.any(border[positive]))))
            values.extend(w[positive])
            angles.extend(positive)
            steps.append(len(values))
    dtype=[('id','u8'),('pixel_id','u4'),('local_id','u2'),('center_deg','d',2),('cov_deg2','d',(2,2)),
           ('assigned_sum','d'),('sample_max','d'),('max_at_deg','d',2),('support_cells','u2'),
           ('weak_support','?'),('touches_edge','?')]
    peaks=np.array(detections,dtype=dtype)
    assert len(np.unique(peaks['id']))==len(peaks)
    panel=peaks[np.isin(peaks['pixel_id'],anchors)]
    assert len(panel)==len(original)
    for k in peaks.dtype.names:
        if k!='local_id':
            assert np.array_equal(panel[k],original[k]),k
    assert len(values)==source[:,pids].nnz
    print('bins, nonempty, detections, weak, edge, source cells, anchors matched',len(pids),
          np.sum(n>0),len(peaks),sum(map(int,peaks['weak_support'])),np.sum(peaks['touches_edge']),len(values),len(panel))
    with h5py.File(local('native.h5'),'x') as h:
        h.attrs.update(scan='TF57 redo 8.1',source='../tf57/scan08.npz',catalog='../tf57_peaks/catalog.h5',
            version=version('darling-pypi'),method='DARLING native, no smoothing, k set per pixel to all labels, retained signal >=12',
            axes='phi and mu_center in degrees, integer angular index = 40 * phi_index + mu_index',
            pixel_id='zero based, col + 256 * row',radius=6,revision=1)
        for key,x in dict(analyzed=roi,anchors=anchors,motors_deg=motors,peaks=peaks,counts=n.reshape(256,256),
             pixel_offsets=np.r_[0,n.cumsum()],assignment_offsets=steps,angular_index=np.array(angles,'u2'),
             assigned_counts=np.array(values,'d')).items():save(h,key,x)
if __name__=='__main__':segment()

