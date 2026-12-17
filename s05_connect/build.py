from pathlib import Path
import sys
work=Path(__file__).resolve().parent
sys.path.insert(0,str(work.parent/'s05_review'))
from counts import *
from projection import layer,grids,rows,z,pitch,row_pitch
from slices import pack,save
def tab(name,records):
    with (work/name).open('x',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
def main():
    nodes=[];curves=[]
    for l in range(16,48):
        s=layer(l)
        p,a,_=domains(s,np.unique(s.indices),grids[l],l)
        nodes.append(p);curves.append(a)
    p=np.concatenate(nodes);a=sparse.vstack(curves).tocsr()
    # Check the exact D20 endpoint identities against the independent full-layer cache.
    with h5py.File(path) as h:
        raw=sparse.vstack([unpack(h[f'L{k}/native']) for k in layers]).tocsr()
    found={};anchors=[]
    for i in events:
        for side,s in enumerate(D['s'][list(choose(i))]):
            if s in found:continue
            pool=np.where((p['layer']==L[s])&(p['pixel']==sy[s]*256+sx[s]))[0]
            v=raw[s].toarray().ravel()
            sim=[cos(v,a[j].toarray().ravel()) for j in pool]
            if not len(pool):raise ValueError(s)
            j=pool[np.argmax(sim)]
            found[s]=j
            anchors.append(dict(source_id=S['id'][s],node=j,layer=L[s],column=sx[s],row=sy[s],cosine=max(sim),delta_deg=dist(S['center_deg'][s],p['center_deg'][j]),cells=p['support'][j],edge=int(p['edge'][j])))
    print(len(p),len(found),len(set(found.values())),min(r['cosine'] for r in anchors),max(r['delta_deg'] for r in anchors))
    print([r for r in anchors if r['cosine']<.95 or r['edge'] or r['cells']<3])
    tab('anchors.csv',anchors)
    with h5py.File(work/'volume.h5','x') as f:
        save(f,'peaks',p);pack(f,'angular',a)
        save(f,'samz_um',z)
        save(f,'targets',np.array([[i,*[found[s] for s in D['s'][list(choose(i))]]] for i in events]))
if __name__=='__main__':main()
