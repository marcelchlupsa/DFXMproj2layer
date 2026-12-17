"""B4. Compare angular assignment to a bidirectional spatial prediction.
All coordinates are degrees. Brightness and its rank never enter either cost.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from extract import local,save,h5py,np
from scipy.optimize import linear_sum_assignment
import json,csv

LIMIT=.22
MAX=.25
CLEAR=.03
CONTEXT=.65

def assign(cost,dist,limit=LIMIT,margin=True):
    # Each source may instead use a dummy with cost limit. The equivalent
    # symmetric penalty is limit/2 for each unmatched endpoint.
    nr,nc=dist.shape
    if not nr or not nc:return {}
    a=np.full((nr,nc+nr),limit,dtype=float)
    a[:,:nc]=np.where((dist<=MAX)&(cost<limit-1.e-10),cost,10.)
    ii,jj=linear_sum_assignment(a)
    total=a[ii,jj].sum()
    out={}
    for i,j in zip(ii,jj):
        if j>=nc:continue
        if margin:
            a[i,j]=10.
            k,l=linear_sum_assignment(a)
            gap=a[k,l].sum()-total
            a[i,j]=cost[i,j]
        else:gap=np.nan
        out[(int(i),int(j))]=float(gap)
    return out

def neighbors(p,step):
    q=p+step
    if q<0 or q>=65536 or (abs(step)==1 and p//256!=q//256):return -1
    return q

class Field:
    def __init__(self,peaks,pixels):
        self.peaks=peaks
        self.xy=peaks['center_deg']
        self.ids=peaks['id']
        self.nodes={int(p):[] for p in pixels}
        for i,p in enumerate(peaks['pixel_id']):
            self.nodes[int(p)].append(i)
        self.nodes={p:np.array(ii,dtype=int) for p,ii in self.nodes.items()}
        self.edges=[(p,q) for p in self.nodes for q in [neighbors(p,1),neighbors(p,256)] if q in self.nodes]

    def score(self,limit=LIMIT,keep_options=True):
        xy=self.xy
        data={}
        forward={}
        backward={}
        for p,q in self.edges:
            a,b=self.nodes[p],self.nodes[q]
            step=q-p
            delta=xy[b][None,:,:]-xy[a][:,None,:]
            d=np.linalg.norm(delta,axis=2)
            direct=assign(d,d,limit)
            for (i,j),gap in direct.items():
                if gap>=CLEAR:
                    forward[int(a[i]),step]=delta[i,j]
                    backward[int(b[j]),step]=delta[i,j]
            data[p,q]=a,b,delta,d,direct
        result=[]
        for (p,q),(a,b,delta,d,direct) in data.items():
            if not len(a) or not len(b):continue
            step=q-p
            pred=np.zeros_like(d)
            sides=np.zeros_like(d,dtype=int)
            for i,m in enumerate(a):
                if (m,step) in backward:
                    pred[i]+=np.linalg.norm(delta[i]-backward[m,step],axis=1)
                    sides[i]+=1
            for j,n in enumerate(b):
                if (n,step) in forward:
                    pred[:,j]+=np.linalg.norm(delta[:,j]-forward[n,step],axis=1)
                    sides[:,j]+=1
            cost=np.where(sides>0,(1-CONTEXT)*d+CONTEXT*pred/np.maximum(1,sides),d)
            contextual=assign(cost,d,limit)
            hits0={i for i,j in direct}
            hits1={j for i,j in direct}
            # Direction is always +column or +row. A second unmatched target
            # near the same source is a possible split, and vice versa.
            split={i for i,j in direct if any(k not in hits1 and d[i,k]<=.16 for k in range(len(b)))}
            merge={j for i,j in direct if any(k not in hits0 and d[k,j]<=.16 for k in range(len(a)))}
            options=np.ndindex(d.shape) if keep_options else sorted(direct.keys()|contextual.keys())
            for i,j in options:
                old=(i,j) in direct
                new=(i,j) in contextual
                md=direct.get((i,j),np.nan)
                mc=contextual.get((i,j),np.nan)
                weak=self.peaks['weak_support'][a[i]] or self.peaks['weak_support'][b[j]]
                edge=self.peaks['touches_edge'][a[i]] or self.peaks['touches_edge'][b[j]]
                sp=(i in split and (old or (j not in hits1 and d[i,j]<=.16)))
                mg=(j in merge and (old or (i not in hits0 and d[i,j]<=.16)))
                reason=('outside_gate' if d[i,j]>MAX else 'alternative' if not(old or new) else
                        'disagreement' if old!=new else 'close_choice' if min(md,mc)<CLEAR else
                        'split_or_merge' if sp or mg else 'weak' if weak else 'edge' if edge else 'eligible')
                result.append((a[i],b[j],self.ids[a[i]],self.ids[b[j]],p,q,step,d[i,j],cost[i,j],sides[i,j],
                    old,new,md,mc,weak,edge,sp,mg,reason,False))
        return np.array(result,dtype=LINK)

LINK=np.dtype([('a','i4'),('b','i4'),('parent_id','u8'),('candidate_id','u8'),('pixel_a','i4'),
    ('pixel_b','i4'),('step','i2'),('distance_deg','d'),('context_cost_deg','d'),('context_sides','u1'),
    ('direct','?'),('context','?'),('direct_margin_deg','d'),('context_margin_deg','d'),('weak','?'),
    ('edge','?'),('split_candidate','?'),('merge_candidate','?'),('reason','S20'),('retained','?')])

def group(peaks,links):
    # Build reversible groups, forbidding duplicate pixels in each connected set.
    n=len(peaks)
    root=np.arange(n)
    px=[{int(p)} for p in peaks['pixel_id']]
    def find(i):
        while root[i]!=i:
            root[i]=root[root[i]]
            i=root[i]
        return int(i)
    indices=np.flatnonzero(links['reason']==b'eligible')
    margin=np.minimum(links['direct_margin_deg'],links['context_margin_deg'])
    for k in indices[np.argsort(-margin[indices],kind='stable')]:
        a,b=find(links['a'][k]),find(links['b'][k])
        if a!=b:
            if px[a]&px[b]:
                links['reason'][k]=b'pixel_conflict'
                continue
            if len(px[a])<len(px[b]):a,b=b,a
            root[b]=a
            px[a].update(px[b])
        links['retained'][k]=True
        links['reason'][k]=b'kept'
    roots=np.array([find(i) for i in range(n)])
    uid=peaks['id'].copy()
    np.minimum.at(uid,roots,peaks['id'])
    return uid[roots],np.bincount(roots,minlength=n)[roots]

def cycles(links,which):
    nxt={(int(l['a']),int(l['step'])):int(l['b']) for l in links[links[which]]}
    agree=conflict=0
    for (a,step),b in nxt.items():
        if step!=1 or (a,256) not in nxt:continue
        c=nxt[a,256]
        if (b,256) in nxt and (c,1) in nxt:
            if nxt[b,256]==nxt[c,1]:agree+=1
            else:conflict+=1
    return dict(agreed=agree,conflicts=conflict)

def counts(links):
    summary={}
    for name in ['direct','context','retained']:
        chosen=links[links[name]]
        summary[name]=dict(links=len(chosen),cycles=cycles(links,name))
    summary['both']=int((links['direct']&links['context']).sum())
    summary['possible_splits']=int((links['split_candidate']&links['direct']).sum())
    summary['possible_merges']=int((links['merge_candidate']&links['direct']).sum())
    summary['reasons']={k.decode():int(n) for k,n in zip(*np.unique(links['reason'],return_counts=True))}
    return summary

def run():
    with h5py.File(local('native.h5'),'r') as h:
        peaks=h['peaks'][:]
        pixels=np.flatnonzero(h['analyzed'][:])
        anchors=h['anchors'][:]
    field=Field(peaks,pixels)
    links=field.score()
    uid,size=group(peaks,links)
    q=counts(links)
    q.update(pixels=len(pixels),edges=len(field.edges),candidates=len(links),nodes=len(peaks),groups=len(np.unique(uid[size>1])),
             linked_peaks=int((size>1).sum()),largest_group=int(size.max()),
             grouped_mass_share=float(peaks['assigned_sum'][size>1].sum()/peaks['assigned_sum'].sum()))
    print(q,flush=True)
    with h5py.File(local('associations.h5'),'x') as h:
        h.attrs.update(source='native.h5',revision=1,policy='one-to-one adjacent assignment with abstention',
            max_deg=MAX,unmatched_pair_cost_deg=LIMIT,margin_deg=CLEAR,context_weight=CONTEXT,
            split_merge_radius_deg=.16,step='1 means right, 256 means down',index='a and b index native.h5 peaks. IDs are persistent within this revision.')
        for name,data in dict(candidates=links,pixel_edges=field.edges,detection_id=peaks['id'],
                              group_id=uid,group_size=size).items():save(h,name,data)
    with local('example_links.csv').open('x',newline='') as f:
        w=csv.writer(f)
        w.writerow(links.dtype.names)
        for l in links[(links['pixel_a']==anchors[0])&(links['pixel_b']==anchors[1])]:
            w.writerow([x.decode() if isinstance(x,bytes) else x for x in l])
    with local('measured.json').open('x') as f:json.dump(q,f,indent=2)
if __name__=='__main__':run()

