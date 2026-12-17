"""Verify the sums and summarize all 48 matches. HDF5 source files stay read-only."""
from pathlib import Path
import csv,json,numpy as np,h5py
out=Path(__file__).resolve().parent
items=json.load(open(out/'selected.json'))
summary=[]
for item in items:
    name=item['id']
    series=name.rsplit('_',1)[0]
    n,y,x=item['shape']
    title=item['title'].split()
    planned=int(title[4])*int(title[8])
    with h5py.File(item['path'],'r') as f:
        g=f[item['scan']]
        pos=g['instrument/positioners']
        d=g['measurement/pco_ff']
        assert d.shape==(n,y,x)
        lens=float(pos['lenssel'][()]); ff=float(pos['ffsel'][()])
        coords=np.atleast_1d(pos['ccmth'][()])
        assert np.isclose(coords.min(),item['cc'])
        with np.load(out/(name+'.npz')) as a:
            if item['axes']:assert np.array_equal(a['per'].sum(0),a['raw'])
            if 'raw' in a:
                assert a['raw'].shape==(y,x)
                assert a['raw'].max()<=65535*n
                # Independent random-access sum on the master VDS at one detector pixel.
                # Test against a short direct sweep to avoid a full second disk pass.
                if n==11: assert int(d[:,y//2,x//2].sum())==a['raw'][y//2,x//2]
                avg=float(a['raw'].mean()/n)
            else:
                assert 'proj_redo' in series
                avg=float(a['avg'].mean()/n)
            if not item['axes']:
                assert a['signal'].shape==(256,256) and a['signal'].max()>0
        summary.append([series,item['scan'],item['title'],n,planned,n==planned,'direct' if item['axes'] else 'stepped',round(float(coords.min()),8),round(float(coords.max()),8),lens,ff,round(avg,4),item['path']])
print('matches',len(summary),'frames',sum(a[3] for a in summary),'partial',[a[:2] for a in summary if not a[5]])
with open(out/'survey.csv','x',newline='') as f:
    writer=csv.writer(f)
    writer.writerow(['dataset','scan','command','frames','planned','complete','ccmth_mode','min_deg','max_deg','lenssel','ffsel','mean_counts_per_pixel_per_frame','source'])
    writer.writerows(summary)
