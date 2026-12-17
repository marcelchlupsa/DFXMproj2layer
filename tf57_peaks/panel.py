"""B1. Freeze a deliberately varied panel, then reproduce the stored preprocessing."""
from pathlib import Path
import csv
import numpy as np
import h5py
from scipy import sparse
from scipy.ndimage import distance_transform_edt
base=Path(__file__).resolve().parent
def path(p):
    dest=(base/p).resolve()
    if not dest.is_relative_to(base.parent):
        raise ValueError(dest)
    return dest
selection=[
    (89,85,'A3 example'),(90,85,'adjacent'),(124,92,'strong'),(134,71,'strong'),
    (125,100,'broad support'),(119,130,'broad support'),
    (85,109,'mask boundary'),(168,88,'mask boundary'),(82,91,'angular edge'),
    (132,161,'weak'),(111,41,'weak'),(124,173,'zero at 8.1')]
def run():
    cols,rows=map(np.asarray,zip(*[s[:2] for s in selection]))
    pid=rows*256+cols
    assert len(set(pid))==12
    with h5py.File(path('../tf57/scan08.h5'),'r') as h:
        assert h.attrs['complete']
        motor=np.stack([h['phi'][:],h['mu_center'][:]])
        sec=h['sec'][:]
        ccmth=float(h.attrs['ccmth'])
        b=h['avg_times_8'][:].reshape(1640,-1)
    assert np.all(np.diff(motor[1],axis=1)>0)
    def reshape(a):return np.ascontiguousarray(a.T.reshape(-1,41,40))
    raw=reshape(b[:,pid]).astype('f')/8
    frame=np.median(b[:,::13].astype('f')/8,axis=1).reshape(41,40)
    del b
    static=np.median((raw-frame).reshape(12,-1)[:,::7],axis=1)
    background=frame+static[:,None,None]
    corrected=raw-background
    kept=np.where(corrected>=12,corrected,0.)
    m=sparse.load_npz(path('../tf57/scan08.npz'))
    assert np.array_equal(kept,reshape(m[:,pid].toarray()))
    with h5py.File(path('../tf57/TF57_DARLING.h5'),'r') as f:
        field=f['valid'][:].astype(bool)
        full=f['ccmth_profile'][:]
    assert np.all(field[rows,cols]) and not kept[-1].any()
    assert np.allclose(full[rows,cols,7],kept.sum((1,2)))
    assert (distance_transform_edt(field)[rows[6:8],cols[6:8]]==1).all()
    border=np.ones((41,40),bool)
    border[1:-1,1:-1]=False
    assert kept[8,border].sum()>0
    mass=kept.sum((1,2)).astype(float)
    xy=motor.reshape(2,-1).T
    com=np.divide(kept.reshape(12,-1)@xy,mass[:,None],out=np.full((12,2),np.nan),where=mass[:,None]>0)
    cov=np.full((12,2,2),np.nan)
    for i in np.flatnonzero(mass):
        dx=xy-com[i]
        cov[i]=(dx.T*kept[i].ravel())@dx/mass[i]
    with h5py.File(path('panel.h5'),'x') as h:
        h.attrs.update(scan='TF57 redo 8.1',ccmth_deg=ccmth,units='counts per 4 by 4 mean, motors in degrees',
            source='../tf57/scan08.h5',processed_source='../tf57/scan08.npz',
            preprocessing='tf57/signal.py, v1. Frame median every 13 bins, bin median every 7 frames, keep >=12.',
            motor_order='phi,mu_center',image_order='panel,phi,mu',pixel_order='column,row in 256 square, zero based',
            native_pitch_um=6.5,hardware_bin=2,analysis_bin=4,objective=2,pitch_per_bin_um=1.8390474762832727)
        for k,a in dict(column=cols,row=rows,pixel_id=pid,motors_deg=motor,sec=sec,unthresholded=raw,background=background,
                corrected=corrected,mask=kept>0,signal=kept,com_deg=com,cov_deg2=cov,
                full_sweep_valid=field,zsum=m.sum(0).A1.reshape(256,256),angular_border=border).items():
            h.create_dataset(k,data=a,compression='gzip')
        h['reason']=np.array([s[2].encode() for s in selection])
    with path('panel.csv').open('x',newline='') as f:
        w=csv.writer(f)
        w.writerow('id,column,row,selection,pixel_id,hits8,hits12,hits16,counts8,counts12,counts16,border_counts12,phiCOM_deg,muCOM_deg'.split(','))
        for i,s in enumerate(selection):
            signals=[corrected[i][corrected[i]>=th] for th in (8,12,16)]
            w.writerow([f'P{i+1:02}',*s,pid[i],*[len(a) for a in signals],*[a.sum() for a in signals],kept[i,border].sum(),*com[i]])
    print('B1 counts, hits',mass, (kept>0).sum((1,2)), 'noise MAD sigma',1.4826*np.median(np.abs(corrected)))
if __name__=='__main__':
    run()

