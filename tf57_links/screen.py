"""Exploratory B4 revision 2. Guard against changes in angular slope and missing spatial evidence."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from link import *
from validation import simulate,CASES
from models import native,filtered,motors
STEP=.10
def screen(peaks,links):
    # Apply extra vetoes before enforcing the one-observation-per-pixel constraint.
    links=links.copy()
    links['retained']=False
    old=np.isin(links['reason'],[b'eligible',b'kept',b'pixel_conflict'])
    links['reason'][old]=b'eligible'
    err=(links['context_cost_deg']-(1-CONTEXT)*links['distance_deg'])/CONTEXT
    links['reason'][old & (links['context_sides']==0)]=b'no_context'
    links['reason'][old & (links['context_sides']>0) & (err>STEP)]=b'step_change'
    uid,size=group(peaks,links)
    return links,uid,size

def measured():
    with h5py.File(local('native.h5'),'r') as f:
        peaks=f['peaks'][:];pixels=np.flatnonzero(f['analyzed'][:]);anchors=f['anchors'][:]
    with h5py.File(local('associations.h5'),'r') as h:raw=h['candidates'][:]
    links,uid,size=screen(peaks,raw)
    q=counts(links)
    selected=links[links['retained']]
    def pairs(v):return set(zip(v['a'].tolist(),v['b'].tolist()))
    keep=pairs(selected)
    field=Field(peaks,pixels)
    stable=keep.copy()
    robust={}
    for cutoff in [.17,.25]:
        lk,_,_=screen(peaks,field.score(limit=cutoff,keep_options=False))
        s=pairs(lk[lk['retained']])
        stable &= s
        robust[str(cutoff)]=dict(n=len(s),also_nominal=len(s&keep))
    q.update(thresholds=robust,stable=len(stable),grouped=int((size>1).sum()),groups=len(np.unique(uid[size>1])),
        largest=int(size.max()),mass_fraction=float(peaks['assigned_sum'][size>1].sum()/peaks['assigned_sum'].sum()))
    shared=uid[links['a']]==uid[links['b']]
    q['indirect_only']=int(np.sum(shared & ~links['retained']))
    flags=np.zeros(len(links),bool)
    indices=np.flatnonzero(links['retained'])
    flags[indices]=[(int(k['a']),int(k['b'])) in stable for k in selected]
    with h5py.File(local('screened.h5'),'x') as h:
        h.attrs.update(source='native.h5',baseline='associations.h5',revision=2,
            mean_step_change_limit_deg=STEP,minimum_context_sides=1,
            stability='link also retained at unmatched-pair costs 0.17 and 0.25 degrees',
            warning='Indirect membership never overrides the direct edge status or establishes identity.')
        for key,data in dict(candidates=links,detection_id=peaks['id'],group_id=uid,group_size=size,
                             also_at_both_costs=flags,indirect_only=shared & ~links['retained']).items():save(h,key,data)
    with local('groups.csv').open('x',newline='') as f:
        w=csv.writer(f)
        w.writerow('id,column,row,local_number,phi_deg,mu_deg,assigned_counts,sample_max,support_cells,weak,edge,group_id,group_size,local_links'.split(','))
        degree=np.bincount(np.r_[selected['a'],selected['b']],minlength=len(peaks))
        for i,row in enumerate(peaks):
            y,x=divmod(int(row['pixel_id']),256)
            w.writerow([row['id'],x,y,row['local_id'],*row['center_deg'],row['assigned_sum'],row['sample_max'],
                        row['support_cells'],int(row['weak_support']),int(row['touches_edge']),uid[i],size[i],degree[i]])
    with local('review.csv').open('x',newline='') as f:
        w=csv.writer(f)
        w.writerow([*links.dtype.names,'also_at_both_costs','indirect_only'])
        for k in np.flatnonzero(links['distance_deg']<=MAX):
            w.writerow([*[v.decode() if isinstance(v,bytes) else v for v in links[k]],int(flags[k]),int(shared[k] and not links['retained'][k])])
    with local('screened.json').open('x') as f:json.dump(q,f,indent=2)
    print(q)

def additional(name,rep):
    # The first two pairs use identical data with different true identities.
    delta=.13 if '013' in name else .06
    same='continuous' in name
    rng=np.random.default_rng(92011+rep)
    center=np.array([3.02,12.36])+rng.uniform(-.04,.04,2)
    pixels=np.arange(10)*(256 if rep%2 else 1)
    peaks=[];labels=[];truth=[]
    for t,p in enumerate(pixels):
        dx=delta*(t>=5)
        if name=='smooth':dx=.08*t
        if name=='turn':dx=.075*abs(t-4)
        xy=center+np.array([dx,.01*t])
        label=1 if same or name in ('smooth','turn') or t<5 else 2
        truth.append({label})
        img=rng.normal(0.,1.9,motors.shape[1:])+185*np.exp(-.5*(((motors[0]-xy[0])/.085)**2+((motors[1]-xy[1])/.09)**2))
        detections=native(filtered(np.round(img*8)/8))
        for j,mu in enumerate(detections['mu']):
            peaks.append((len(peaks)+1,p,mu,(detections['assigned'][j]>0).sum()<3,False,detections['mass'][j],t))
            labels.append(label if np.linalg.norm(xy-mu)<=.085 else -1)
    return np.array(peaks,dtype=[('id','u8'),('pixel_id','i4'),('center_deg','d',2),('weak_support','?'),
         ('touches_edge','?'),('assigned_sum','d'),('position','i4')]),pixels,np.array(labels),truth

def controls():
    recs=[]
    for case in CASES+['jump_006','continuous_006','jump_013','continuous_013','smooth','turn']:
        for rep in range(16,32):
            peaks,pixels,labels,truth=simulate(case,rep)[:4] if case in CASES else additional(case,rep)
            raw=Field(peaks,pixels).score()
            v2,_,_=screen(peaks,raw)
            group(peaks,raw)
            ii=peaks['position'][raw['a']]==4
            right=(labels[raw['a']]==labels[raw['b']])&(labels[raw['a']]>0)
            denom=sum(len(a&b) for a,b in zip(truth,truth[1:]))
            for tag,use in [('direct',raw['direct']),('context',raw['context']),('v1',raw['retained']),('v2',v2['retained'])]:
                recs.append(dict(case=case,rep=rep,method=tag,expected=denom,correct=int((use&right).sum()),
                     wrong_or_unresolved=int((use&~right).sum()),expected_middle=len(truth[4]&truth[5]),
                     correct_middle=int((use&ii&right).sum()),other_middle=int((use&ii&~right).sum()),
                     selected_middle=int((use&ii).sum())))
    with local('fresh_controls.csv').open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=recs[0].keys())
        w.writeheader()
        w.writerows(recs)
    sums={}
    for case in dict.fromkeys(v['case'] for v in recs):
        sums[case]={}
        for tag in ['direct','context','v1','v2']:
            chunk=[v for v in recs if v['case']==case and v['method']==tag]
            sums[case][tag]={k:sum(v[k] for v in chunk) for k in list(chunk[0])[3:]}
        print(case,[(v['correct_middle'],v['other_middle']) for v in sums[case].values()])
    with local('fresh_controls.json').open('x') as f:json.dump(sums,f,indent=2)
if __name__=='__main__':
    measured()
    controls()

