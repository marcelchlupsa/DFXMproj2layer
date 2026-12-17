"""Read only named datasets below an explicitly supplied acquisition directory."""
from pathlib import Path
import argparse,json,csv,h5py,numpy as np
here=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('source',type=Path)
args=parser.parse_args()
root=args.source.resolve(strict=True)
def source(p):
    path=Path(p)
    if not path.absolute().is_relative_to(root):raise ValueError(p)
    actual=path.resolve(strict=True)
    if not actual.is_relative_to(root):raise ValueError(p)
    return actual
def collect():
    entries=json.loads((here.parent/'ccm_survey/index.json').read_text())[0]
    files=[]
    for x in entries:
        stem=Path(x['path']).stem
        if 'mosa_layer_10x_' in stem and x['shape']==[1640,1024,1024]:
            idx=int(stem.split('_10x_')[1].split('_')[0])
        elif stem.endswith('tf57_proj_redo') and x['scan']=='8.1':idx=-1
        elif stem.endswith('_quenched_midlayer') and x['scan']=='6.1':idx=-2
        else:continue
        files.append((idx,source(root/Path(x['path']).parent.name/Path(x['path']).name),x['scan']))
    assert [r[0] for r in sorted(files)]==list(range(-2,61))
    return sorted(files)
def angles(m):
    mu=m['mu_center'][:].reshape(41,40)
    order=np.argsort(mu,axis=1)+40*np.arange(41)[:,None]
    phi=m['phi'][:][order];mu=mu.ravel()[order]
    assert np.max(abs(np.diff(mu,axis=1)-.1))<.01 and np.max(abs(np.diff(phi,axis=0)-.1))<.01
    return order,phi,mu
if __name__=='__main__':
    info=[];grids=[]
    for i,p,k in collect():
        with h5py.File(p,'r') as h:
            g=h[k];m=g['measurement']; pos=g['instrument/positioners']
            order,phi,mu=angles(m)
            grids.append(np.stack([phi,mu]))
            r=dict(layer=i,folder=p.stem,scan=k,time=g['start_time'].asstr()[()],exposure_s=np.median(m['sec'][:]),
              phi_start=phi.min(),phi_end=phi.max(),mu_start=mu.min(),mu_end=mu.max())
            for key in 'ccmth uz uy ux samz samx samy mainx ffz ffy ffsel ffrotc lenssel obx obz oby obpitch omega chi s8vg s7vg'.split():
                if key in pos and pos[key].shape==():r[key]=pos[key][()]
            d=m['pco_ff'];assert d.shape==(1640,1024,1024)
            r['det_size']=d.shape[-1];r['sources']=len(d.virtual_sources())
            info.append(r)
            if i in (-2,-1,0,30,60):print(i,p.stem,r['time'],r['uz'],r['ffsel'],r['lenssel'],r['phi_start'],r['mu_start'])
    with (here/'geometry.csv').open('x',newline='') as out:
        w=csv.DictWriter(out,fieldnames=list(info[0]))
        w.writeheader();w.writerows(info)
    with (here/'angles.npy').open('xb') as out:np.save(out,np.array(grids))
