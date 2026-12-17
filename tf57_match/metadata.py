"""Read-only A2 metadata inventory. Requires explicit permission for the specified acquisition root."""
from pathlib import Path
import json,csv,h5py,numpy as np
here=Path(__file__).resolve().parent
def source(root,p):
    if not Path(p).absolute().is_relative_to(root):raise ValueError(p)
    actual=Path(p).resolve(strict=True)
    if not actual.is_relative_to(root):raise ValueError(p)
    return actual
def angles(m):
    mu=m['mu_center'][:]
    if len(mu)%40:return None,None,None
    mu=mu.reshape(-1,40)
    order=np.argsort(mu,axis=1)+40*np.arange(len(mu))[:,None]
    phi=m['phi'][:][order];mu=mu.ravel()[order]
    assert np.min(np.diff(mu,axis=1))>0 and np.min(np.diff(phi,axis=0))>0
    return order,phi,mu
def master(root,name):
    return source(root,root/name/(name+'.h5'))
def inventory(root):
    entries=json.loads((here.parent/'ccm_survey/index.json').read_text())[0]
    info=[];grids={}
    for x in entries:
        name=Path(x['path']).stem
        if not (('mosa_layer_10x_' in name and x['shape'][0] in (1320,342)) or (name.endswith('tf57_proj_redo') and x['scan']=='8.1')):continue
        p=master(root,name);k=x['scan']
        with h5py.File(p,'r') as h:
            g=h[k];m=g['measurement'];pos=g['instrument/positioners']
            order,phi,mu=angles(m)
            r=dict(folder=name,scan=k,time=g['start_time'].asstr()[()],exposure_s=np.median(m['sec'][:]),frames=m['pco_ff'].shape[0],encoder_count=len(m['mu_center']),
             phi_start=m['phi'][:].min(),phi_end=m['phi'][:].max(),mu_start=m['mu_center'][:].min(),mu_end=m['mu_center'][:].max())
            for key in 'ccmth uz uy ux samz samx samy mainx ffz ffy ffsel ffrotc lenssel obx obz oby obpitch omega chi s8vg s7vg'.split():
                r[key]=pos[key][()]
            r['optic']=g['instrument/pco_ff_optic_x2/magnification'][()]
            d=m['pco_ff'];assert d.shape==(r['frames'],1024,1024)
            r['files']=len(d.virtual_sources())
            with h5py.File(source(root,p.parent/d.virtual_sources()[0].file_name),'r') as hf:
                det=hf['entry_0000/ESRF-ID03/pco_ff']
                r['pitch_um']=det['detector_information/pixel_size/xsize'][()]
                r['binning']=det['image_operation/binning/x'][()]
                assert det['image_operation/binning/y'][()]==r['binning']
            info.append(r)
            if order is not None:grids[name]=np.stack([phi,mu])
    info.sort(key=lambda x:(x['scan']!='8.1',x['samz']))
    with (here/'inventory.csv').open('x',newline='') as out:
        w=csv.DictWriter(out,fieldnames=list(info[0]))
        w.writeheader();w.writerows(info)
    with (here/'motors.npz').open('xb') as out:np.savez(out,**grids)
    for x in info:print(x['folder'][38:],x['time'][:16],*(round(float(x[k]),6) for k in ('samz','samx','samy','ffsel','lenssel','frames')))
if __name__=='__main__':
    import sys
    inventory(Path(sys.argv[1]).resolve(strict=True))


