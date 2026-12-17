"""B2 comparisons on observed panel, predictive holdouts and K=2 diagnostic."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from controls import cases, draw, REPS
from models import *
from scipy import sparse
import csv
def write_csv(name,items):
    with path(name).open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=items[0].keys())
        w.writeheader()
        w.writerows(items)

def crosscheck(s):
    # Mask once per cell. Selection is repeated using only training intensities.
    i,j=np.indices(shape)
    fold=(i+2*j)%3
    predicted=np.zeros((3,*shape))
    for k in range(3):
        test=fold==k
        fits,_=run(np.where(test,0.,s))
        for b,fit in enumerate(fits):
            # Scale predicted surface to match the total in the training region.
            # Masked cells have no positive weights during the fit.
            a=fit['surface'].sum(0).reshape(shape)
            scale=s[~test].sum()/a[~test].sum() if a[~test].sum()>0 else 0.
            predicted[b,test]=scale*a[test]
    return predicted

def real_analysis():
    records=[]
    preds=[]
    for i,c in enumerate(corrected):
        s=filtered(c)
        a,trials=run(s)
        held=crosscheck(s)
        preds.append(held)
        alt={th:run(filtered(c,th))[0] for th in (8,16)}
        major=choose(s,candidates(s,10),10)
        for j,fit in enumerate(a):
            nr,lag=fit_error(fit)
            diff=np.linalg.norm(held[j]-s)/np.linalg.norm(s) if s.any() else np.nan
            n=fit['count']
            m=fit['mass']
            peak=fit['assigned'].max(axis=1)
            alt_count=[alt[th][j]['count'] for th in [8,16]]
            rec=dict(panel=i+1,method=METHODS[j],k8=alt_count[0],k12=n,k16=alt_count[1],
                     singleton_count=int(np.sum((fit['assigned']>0).sum(axis=1)==1)),
                     mass=m.sum(),largest_mass=m.max() if n else 0,highest_sample=peak.max() if n else 0,
                     height_sum_winner_differ=int(n>0 and peak.argmax()!=m.argmax()),
                     residual_nrmse=nr,lag_one=lag,interleaved_nrmse=diff,
                     smooth_k=native(s,.65)['count'] if j==1 else '',
                     start0_k=choose(s,trials,seed=0)['count'] if j==2 else '',
                     start1_k=choose(s,trials,seed=1)['count'] if j==2 else '',
                     cap4_k=choose(s,trials,4)['count'] if j==2 else '',
                     cap10_k=major['count'] if j==2 else '',cap_hit=int(fit['cap']),status=fit['status'])
            records.append(rec)
        print(i+1,[x['k12'] for x in records[-3:]],np.round([x['interleaved_nrmse'] for x in records[-3:]],2))
    return records,np.array(preds)

def row_check():
    # Re-use the measured gain from A3, only on the A3 prediction.
    g=np.genfromtxt(path('../tf57_match/full/row_profile.csv'),delimiter=',',names=True)['registered_gain']
    with h5py.File(path('panel.h5'),'r') as f:
        pids=f['pixel_id'][:]
        rows=f['row'][:]
        exposure=np.median(f['sec'][:])
        obs=f['signal'][:].reshape(12,-1)/exposure
    with h5py.File(path('../tf57_match/full/comparison.h5'),'r') as f:
        test=f['test'][:].ravel()
        common=test|f['train'][:].ravel()
    pred=sparse.load_npz(path('../tf57_match/full/TF57_predicted.npz'))[:,pids].toarray().T.astype('d')
    records=[]
    for i in range(12):
        a,b=obs[i],pred[i]
        k=g[rows[i]]
        for label,mask in (('shared',common),('heldout',test)):
            x=a[mask]
            y=b[mask]
            def cos(u,v):
                denom=np.linalg.norm(u)*np.linalg.norm(v)
                return u@v/denom if denom else np.nan
            assert np.isclose(cos(x,y),cos(x,k*y),equal_nan=True)
            records.append(dict(panel=i+1,subset=label,row=rows[i],row_gain=k,measured_rate=x.sum(),
                uniform_rate=y.sum(),row_gain_rate=(k*y).sum(),local_cosine=cos(x,y)))
    return records

def forced_k():
    result=[]
    for name,t in cases.items():
        if len(t)!=2:continue
        for rep in range(REPS):
            noisy,truth,target=draw(name,rep)
            s=filtered(noisy)
            trial=candidates(s,cap=2)
            a=choose(s,[v for v in trial if v['k']==2])
            i,j,dist=pair(target,a['mu'])
            assert len(dist)==2
            result.append(dict(case=name,rep=rep,max_center_error_deg=dist.max(),mean_center_error_deg=dist.mean(),
                           relative_abs_intensity_error=np.abs(a['mass'][j]-truth.sum((1,2))[i]).sum()/truth.sum(),
                           both_within_005_deg=int(dist.max()<=.05)))
    return result

if __name__=='__main__':
    stats,fields=real_analysis()
    g=row_check()
    forced=forced_k()
    write_csv('comparison.csv',stats)
    write_csv('row_gain.csv',g)
    write_csv('two_components.csv',forced)
    with path('predictive.npz').open('xb') as f:
        np.savez_compressed(f,method=METHODS,heldout_predictions=fields,mask_id=(np.indices(shape)[0]+2*np.indices(shape)[1])%3)

