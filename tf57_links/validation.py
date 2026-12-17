"""Known angular tracks, passed through the measured 8.1 grid and native detector."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from link import Field,group,local,save,h5py,np,csv,json,linear_sum_assignment
sys.path.insert(0,str(local('../tf57_peaks')))
from models import native,filtered,motors

CASES=['rank_swap','crossing','turn_back','large_jump','small_jump','blank','split','merge']
REPS=16
def true_peaks(case,t):
    s=t-4.5
    if case=='rank_swap':
        return [(1,2.86+.030*s,12.21,180-22*s),(2,3.63+.018*s,12.62,180+22*s)]
    if case in ('crossing','turn_back'):
        # Identical images. Two valid labelings of the very same crossing.
        return [(3-id if s>0 and case=='turn_back' else id,3.50+sign*.16*s,12.40+sign*.05,240)
                for id,sign in [(1,-1),(2,1)]]
    if case in ('large_jump','small_jump'):
        jump=.52 if case=='large_jump' else .13
        return [(1+int(s>0),3.18+jump*(s>0),12.48,205)]
    if case=='blank':
        return [] if t==5 else [(1,3.25+.022*s,12.39,210)]
    two=(s>0)==(case=='split')
    if two:return [(2,3.34,12.45,206),(3,3.64,12.45,180)]
    return [(1,3.49,12.45,280)]

def simulate(case,rep):
    # Same realizations for observationally identical or paired cases.
    code=CASES.index(dict(turn_back='crossing',small_jump='large_jump').get(case,case))
    rng=np.random.default_rng(19037+rep+code*1000)
    shift=rng.uniform(-.035,.035,2)
    peaks=[];lab=[];imgs=[];truth=[]
    pids=np.arange(10)*(256 if rep%2 else 1)
    for t,pid in enumerate(pids):
        centers=true_peaks(case,t)
        target=np.array([[x,y] for _,x,y,_ in centers],float).reshape(-1,2)+shift
        image=rng.normal(0.,1.9,motors.shape[1:])
        for (x,y),(k,_,_,height) in zip(target,centers):
            image+=height*np.exp(-.5*(((motors[0]-x)/.073)**2+((motors[1]-y)/.073)**2))
        s=filtered(np.round(image*8)/8)
        imgs.append(s)
        a=native(s)
        labels=np.full(a['count'],-1,dtype=int)
        cost=np.linalg.norm(target[:,None,:]-a['mu'][None,:,:],axis=2)
        for i,j in zip(*linear_sum_assignment(cost)):
            if cost[i,j]<=.085:
                labels[j]=centers[i][0]
        for j,mu in enumerate(a['mu']):
            peaks.append((len(peaks)+1,pid,mu,(a['assigned'][j]>0).sum()<3,False,a['mass'][j],t))
            lab.append(labels[j])
        truth.append({x[0] for x in centers})
    peaks=np.array(peaks,dtype=[('id','u8'),('pixel_id','i4'),('center_deg','d',2),
          ('weak_support','?'),('touches_edge','?'),('assigned_sum','d'),('position','i4')])
    return peaks,pids,np.array(lab),truth,np.array(imgs)

def run():
    records=[];examples={}
    for case in CASES:
        for rep in range(REPS):
            peaks,pixels,labels,truth,images=simulate(case,rep)
            if case=='turn_back':
                assert np.array_equal(images,simulate('crossing',rep)[-1])
            links=Field(peaks,pixels).score()
            group(peaks,links)
            if rep==0:examples[case]=peaks,labels,links,images
            middle=peaks['position'][links['a']]==4
            a,b=labels[links['a']],labels[links['b']]
            right=(a==b)&(a>0)
            denom=sum(len(x&y) for x,y in zip(truth,truth[1:]))
            expected=len(truth[4]&truth[5])
            for method in ['direct','context','retained']:
                use=links[method]
                rec=dict(case=case,rep=rep,method=method,expected=denom,matched=int((use&right).sum()),
                   wrong=int((use&~right).sum()),expected_middle=expected,correct_middle=int((middle&use&right).sum()),
                   wrong_middle=int((middle&use&~right).sum()),links_middle=int((middle&use).sum()),
                   flagged_middle=int(np.any(middle&(links['split_candidate']|links['merge_candidate']))),
                   det_count=len(peaks),truth_count=sum(map(len,truth)),identified=int((labels>0).sum()))
                records.append(rec)
    with local('controls.csv').open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=records[0].keys())
        w.writeheader();w.writerows(records)
    stats={}
    for case in CASES:
        stats[case]={}
        for tag in ['direct','context','retained']:
            sel=[v for v in records if v['case']==case and v['method']==tag]
            stats[case][tag]={k:sum(v[k] for v in sel) for k in sel[0] if k not in ('case','method','rep')}
        print(case,[(a['correct_middle'],a['wrong_middle'],a['flagged_middle']) for a in stats[case].values()])
    with local('controls.json').open('x') as f:json.dump(stats,f,indent=2)
    with h5py.File(local('controls.h5'),'x') as h:
        h.attrs.update(realization=0,match_radius_deg=.085,noise_sigma_counts=1.9)
        for case,data in examples.items():
            g=h.create_group(case)
            for k,v in zip(['peaks','truth_identity','links','signal'],data):save(g,k,v)
if __name__=='__main__':run()

