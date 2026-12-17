from pathlib import Path
import os,re,h5py,numpy as np,json,collections
root=Path(r'data/CuAlMn_nov2025_remount')
out=Path(__file__).resolve().parent
rows=[]; candidates=[]; errors=[]
for path,dirs,files in os.walk(root,onerror=lambda e:errors.append(str(e))):
    for name in files:
        if name.lower().endswith(('.h5','.hdf5','.nxs')) and not re.match(r'(pco|frelon|eiger|basler|andor|pilatus|lima|marana).*_\d+\.h5$',name,re.I):
            candidates.append(Path(path)/name)
print('files',len(candidates),collections.Counter(p.name.split('_')[0] for p in candidates).most_common(8))
for p in candidates:
    try:
        with h5py.File(p,'r') as h:
            for k in h:
                if not re.fullmatch(r'\d+\.\d+',k): continue
                try:
                    g=h[k]
                    if 'title' not in g:continue
                    t=g['title'].asstr()[()]
                    if 'fscan2d' not in t.lower():continue
                    m=g['measurement']
                    if not k.endswith('.1') and 'pco_ff' not in m and not 'ccmth' in m:continue
                    pos=g.get('instrument/positioners',{})
                    v=float(pos['ccmth'][()]) if 'ccmth' in pos else None
                    det=[n for n in m if n in ('pco_ff','pco_nf','frelon','eiger','pco') ]
                    shape=list(m[det[0]].shape) if det else []
                    rows.append(dict(path=str(p),scan=k,title=t,cc=v,axes='ccmth' in t.lower() or 'ccmth' in m,det=det,shape=shape))
                except Exception as e: errors.append(str((str(p),k,e)))
    except Exception as e:errors.append(str((str(p),e)))
json.dump([rows,errors],open(out/'index.json','x'))
print('fscan2d',len(rows),'errors',len(errors),errors[:2])
for p in sorted(set(r['path'] for r in rows)):
    a=[r for r in rows if r['path']==p];v=[r['cc'] for r in a if r['cc'] is not None]
    if any(r['axes'] for r in a) or (v and np.ptp(v)>.0001) or not v or abs(v[0]-5.95784)<.0002:
        print(Path(p).stem[23:],len(a),sum(r['axes'] for r in a),np.round(v[:15],5),a[0]['title'],a[0]['shape'])
