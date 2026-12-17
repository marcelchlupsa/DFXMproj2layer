"""B2. Repeated synthetic tests on the actual, slightly irregular 8.1 motor grid."""
import csv
from scipy.special import ndtr
from models import *

# Each term gives phi, mu, two widths, peak height and skew parameter.
cases={
 'symmetric':[(3.1,12.45,.16,.13,210,0)],
 'area_height':[(2.50,12.35,.20,.17,130,0),(3.36,12.59,.085,.082,310,0)],
 'skew':[(3.1,12.52,.26,.13,150,5)],
 'shoulder':[(3.05,12.42,.158,.14,230,0),(3.32,12.44,.085,.11,73,0)],
 'separation_048':[(2.96,12.45,.115,.12,190,0),(3.44,12.45,.115,.12,170,0)],
 'separation_028':[(3.06,12.45,.115,.12,190,0),(3.34,12.45,.115,.12,170,0)],
 'separation_014':[(3.13,12.45,.115,.12,190,0),(3.27,12.45,.115,.12,170,0)],
 'edge':[(1.525,12.39,.155,.11,220,0)],
 'noise':[]}
REPS=8
def draw(name,r):
    rng=np.random.default_rng(520017+100*list(cases).index(name)+r)
    components=[]
    centers=[]
    # Alternate grid phase by half a nominal motor step, add independent noise.
    for x,y,sx,sy,A,skew in cases[name]:
        x+=.05*(r%2)
        y+=.05*((r//2)%2)
        a=(xy[:,0]-x)/sx
        b=(xy[:,1]-y)/sy
        value=A*np.exp(-.5*(a*a+b*b))*2*ndtr(skew*a)
        components.append(value.reshape(shape))
        centers.append((x+sx*np.sqrt(2/np.pi)*skew/np.sqrt(1+skew**2),y))
    arr=np.array(components).reshape(-1,*shape)
    noisy=arr.sum(0)+rng.normal(0.,1.9,shape)
    return np.round(noisy*8)/8,arr,np.array(centers).reshape(-1,2)

def evaluate(name,r,threshold):
    noisy,truth,target=draw(name,r)
    s=filtered(noisy,threshold)
    fits,trials=run(s)
    more=[('darling_smooth',native(s,.65)),('mixture_start0',choose(s,trials,seed=0)),
          ('mixture_start1',choose(s,trials,seed=1)),('mixture_cap2',choose(s,trials,cap=2))]
    records=[]
    for method,a in list(zip(METHODS,fits))+more:
        ii,jj,dist=pair(target,a['mu'])
        keep=dist<=.15
        I,J=ii[keep],jj[keep]
        wt=truth.sum((1,2))
        delta=a['mass'][J]-wt[I]
        err,lag=fit_error(a)
        rank=np.nan
        if name=='area_height':
            rank=int(len(I)==2 and a['mass'][J[0]]>a['mass'][J[1]] and
                     a['assigned'][J[0]].max()<a['assigned'][J[1]].max())
        records.append(dict(case=name,rep=r,threshold=threshold,method=method,true_count=len(target),
            found=a['count'],matched=len(I),extra=a['count']-len(I),missed=len(target)-len(I),
            exact=int(len(I)==a['count']==len(target)),split_single=int(len(target)==1 and a['count']>1),
            center_mae_deg=dist[keep].mean() if len(I) else np.nan,
            matched_abs_intensity_error_fraction=np.abs(delta).sum()/wt[I].sum() if len(I) else np.nan,
            total_fraction_lost=1-s.sum()/wt.sum() if len(target) else np.nan,
            fit_nrmse=err,residual_lag1=lag,area_height_order=rank,cap_hit=int(a['cap']),
            edge_detected=int(np.any(a['assigned'][:,border]>0))))
    return records

def main():
    report=[]
    for name in cases:
        for r in range(REPS):
            for threshold in [8,12,16]:
                report.extend(evaluate(name,r,threshold))
        print(name, [sum(x['exact'] for x in report if x['case']==name and x['threshold']==12 and x['method']==meth) for meth in METHODS],flush=True)
    with path('controls.csv').open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(report[0]))
        w.writeheader()
        w.writerows(report)
    with h5py.File(path('controls.h5'),'x') as h:
        h.attrs['noise_sigma']=1.9
        h.attrs['match_radius_deg']=.15
        h['motors_deg']=motors
        for name in cases:
            g=h.create_group(name)
            items=[draw(name,r) for r in range(REPS)]
            for k,vals in zip(['noisy','noiseless_components','centers_deg'],zip(*items)):
                g.create_dataset(k,data=np.array(vals),compression='gzip')
if __name__=='__main__':main()

