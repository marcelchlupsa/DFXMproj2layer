"""Summarize potential layer correspondences. A positive angular overlap is not a depth assignment."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from slices import *

def main():
    with h5py.File(file('peaks.h5'),'r') as h:
        obs=h['projection_peaks'][:]
        pos=h['position'][:];signal=h['projection_rate'][:];group=h['prior_b4_group'][:]
        sources=h['layer_peaks'][:];terms=h['footprints'][:];link=h['overlap'][:]
    peak=link['projection_peak']
    layer_id=sources['layer'][terms['layer_peak'][link['footprint']]]
    def reduce(keep):
        m=np.zeros((len(obs),48))
        np.add.at(m,(peak[keep],layer_id[keep]),link['overlap_rate'][keep])
        return m
    overlap=reduce(link['distance_deg']>=0)
    near=reduce(link['near'])
    strong=reduce(link['near']&link['strong_support'])
    assert np.all(strong<=near+1.e-9) and np.all(near<=overlap+1.e-9)
    valid=(signal>0)&(obs['support']>=3)&~obs['edge']
    band=pos//M
    count=(strong>0).sum(1)
    meaningful=(strong>0)&(strong>=.10*strong.sum(1,keepdims=True))
    available=(signal>0)
    n=(near>0).sum(1)
    def parts(u):return ' '.join(map(str,np.flatnonzero(u)))
    def cls(i):
        if not available[i]:return 'no_shared_signal'
        if not valid[i]:return 'weak_or_edge'
        if not count[i]:return 'no_screened_overlap'
        if count[i]>1:return 'multiple_candidates'
        return 'single_candidate'
    peak_rows=[]
    for k,v in enumerate(obs):
        iy,ix=divmod(int(v['pixel']),256)
        peak_rows.append(dict(band=band_name(band[k]),column=ix,row=iy,peak_id=v['id'],local_id=v['local_id'],
             phi_deg=v['center_deg'][0],mu_deg=v['center_deg'][1],support_cells=v['support'],edge=int(v['edge']),
             prior_b4_group=group[k],measured_shared_rate=signal[k],overlap_rate=overlap[k].sum(),
             near_rate=near[k].sum(),screened_rate=strong[k].sum(),row_gain=row_gain[iy],
             all_angular_overlap_layers=parts(overlap[k]>0),near_layers=parts(near[k]>0),
             screened_layers=parts(strong[k]>0),screened_layers_ge10pct=parts(meaningful[k]),
             classification=cls(k),contains_uncertain_layer=int(np.any(strong[k,:16]>0))))
    table('peak_layers.csv',peak_rows)
    summary=[]
    for i in range(N):
        scope=band==i
        eligible=scope&valid
        masks=dict(all_overlaps=scope&available,screened=eligible)
        for th in [.10,.15,.20]:
            for key,mask in masks.items():
                ok=link['distance_deg']<=th
                if key=='screened':ok&=link['strong_support']
                a=reduce(ok)[mask]
                number=(a>0).sum(1)
                support=((a>0)&(a>=.10*a.sum(1,keepdims=True))).sum(1)
                record=dict(band=band_name(i),radius_deg=th,selection=key,full_peak_count=int(scope.sum()),
                    no_shared_signal=int((scope&~available).sum()),eligible=len(a),
                    no_candidates=int((number==0).sum()),one_layer=int((number==1).sum()),
                    several_layers=int((number>=2).sum()),several_layers_ge10pct=int((support>=2).sum()),
                    several_fraction=float((number>=2).mean()),
                    several_fraction_ge10pct=float((support>=2).mean()))
                summary.append(record)
                if th==.15 and key=='screened':print(band_name(i),len(a),record['several_layers'],record['several_layers_ge10pct'])
    table('sensitivity.csv',summary)
    with h5py.File(file('support.h5'),'x') as h:
        h.attrs.update(axes='projection_peak row in peaks.h5, layer 0 to 47',units='retained counts/s, uniform A3 gain',
            near='positive angular overlap, centers within 0.15 degree',
            screened='near plus both native detections with >=3 supporting cells, neither touching angular edge',
            sensitivity='ge10pct means at least 10 percent of the screened overlapping rate for this observed peak. No minimum used in the forward sum.')
        for key,val in dict(peak_id=obs['id'],overlap=overlap,near=near,screened=strong,
                ge10pct=meaningful,eligible=valid,row_gain=gain[pos],band_index=band).items():save(h,key,val)
    print('valid, no, one, multiple',valid.sum(),((count==0)&valid).sum(),(count==1).sum(),(count>=2).sum())
    print('above 10pct', (meaningful.sum(1)>1).sum())
    print('B4 groups with covered peaks',len(np.unique(group[group>0])))
if __name__=='__main__':main()

