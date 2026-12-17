"""B3. Immutable demonstration catalog for the fixed B1 panel and B2 settings."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import json
from importlib.metadata import version
from models import *
from benchmark import write_csv

PEAK=np.dtype([('id','u8'),('pixel_id','u4'),('panel_id','u2'),('method','S10'),
    ('center_deg','f8',(2,)),('cov_deg2','f8',(2,2)),('sample_max','f8'),('max_at_deg','f8',(2,)),
    ('amplitude','f8'),('assigned_sum','f8'),('integral_counts_deg2','f8'),('support_cells','u2'),
    ('touches_edge','?'),('weak_support','?'),('cap_hit','?'),('fit_status','S24'),
    ('center_se_deg','f8',(2,)),('center_shift_deg_at_8_16','f8',(2,)),('peak_ccmth_deg','f8'),('strain','f8')])
LINK=np.dtype([('parent_id','u8'),('candidate_id','u8'),('kind','S20'),('score','f8'),('reason','S48'),('revision','u4')])
TRIAL=np.dtype([('panel_id','u2'),('k','u2'),('seed','u2'),('score','f8'),('logp','f8'),
    ('iterations','u2'),('converged','?'),('selected','?'),('decision','S28'),
    ('center_deg','f8',(8,2)),('cov_deg2','f8',(8,2,2)),('weight_counts','f8',(8,))])

def save(h,key,value):
    h.create_dataset(key,data=value,compression='gzip',shuffle=True)

def shifts(fits,alt):
    shift=np.full((fits['count'],2),np.nan)
    for n,b in enumerate(alt):
        i,j,d=pair(fits['mu'],b['mu'])
        ok=d<=.15
        shift[i[ok],n]=d[ok]
    return shift

def write_method(g,name,pids,results,sens,spatial_shape):
    m=METHODS.index(name)+1
    px=int(np.prod(spatial_shape))
    counts=np.zeros(px,dtype='u2')
    assessed=np.zeros(px,dtype=bool)
    counts[pids]=[fit['count'] for fit in results]
    assessed[pids]=True
    offsets=np.r_[np.int64(0),np.cumsum(counts,dtype=np.int64)]
    cap=np.zeros(px,dtype=bool)
    cap[pids]=[fit['cap'] for fit in results]
    peaks=np.zeros(offsets[-1],dtype=PEAK)
    assigned=np.empty((len(peaks),*shape))
    surfaces=np.empty_like(assigned)
    rejects=np.zeros(px,dtype='u1')
    for i,(pid,fit) in enumerate(zip(pids,results)):
        if fit['count']==0:continue
        supp=fit['assigned']
        who=supp.argmax(axis=0)
        for j,part in enumerate(supp):
            k=offsets[pid]+j
            winner=(who==j)&(part>0)
            num=winner.sum()
            peaks[k]=(m*1_000_000_000+int(pid)*10000+j+1,pid,i+1,name,
                fit['mu'][j],fit['cov'][j],part.max(),xy[part.argmax()],fit['amplitude'][j],
                fit['mass'][j],fit['integral'][j],num,bool(np.any(winner&border)),num<3,fit['cap'],
                fit['status'],[np.nan,np.nan],sens[i][j],np.nan,np.nan)
            assigned[k]=part.reshape(shape)
            surfaces[k]=fit['surface'][j].reshape(shape)
    for k,v in dict(pixel_offsets=offsets,analyzed=assessed,detection_count=counts,cap_hit=cap,
                    rejection_flags=rejects,peaks=peaks,assigned=assigned,model_components=surfaces).items():
        save(g,k,v)
    g.attrs.update(spatial_shape=spatial_shape,index='zero-based, pixel_id = row * width + column, offsets are half-open',
        id_rule='frozen catalog, method number * 1e9 + pixel_id * 10000 + 1-based local ID ordered by phi then mu',
        flag_rules='no detections discarded, rejection_flags zero. weak_support means <3 winning cells. edge means at least one winning cell on perimeter.',
        assigned='observed counts assigned by domain or fractional responsibility',
        support='number of retained cells for which this component has the largest assignment',
        uncertainty='center_se_deg unavailable. threshold shifts at 8 and 16 counts use one-to-one matches within 0.15 deg. NaN means unavailable.',
        widths='covariance in degrees squared. Gaussian eigenvalue floor 0.055 squared. Native covariance is unregularized.',
        components='moment-matched Gaussian proxy for DARLING. Integrated area for Gaussian fits is the infinite-plane model integral in count deg^2.',
        units='assigned_sum, amplitude and sample_max in binned counts. sample_max is the maximum assigned sample.')
    return peaks

def record_trials(i,options):
    if not options:return []
    best=min(options,key=lambda x:x['score'])
    a=np.zeros(len(options),dtype=TRIAL)
    for field in ['center_deg','cov_deg2','weight_counts']:a[field]=np.nan
    for j,f in enumerate(options):
        k=f['k']
        a['panel_id'][j]=i+1
        for key in ('k','seed','score','logp','iterations','converged'):a[key][j]=f[key]
        a['selected'][j]=(f is best)
        a['decision'][j]='minimum score' if f is best else 'alternate fit'
        a['center_deg'][j,:k]=f['mu']
        a['cov_deg2'][j,:k]=f['cov']
        a['weight_counts'][j,:k]=f['model_weight']
    return list(a)

def rank_fixture(h):
    # Separate namespace and synthetic detector row. Two centers exchange brightness.
    phi,mu=motors
    low=np.exp(-.5*(((phi-2.5)/.11)**2+((mu-12.45)/.10)**2))
    high=np.exp(-.5*(((phi-4.5)/.11)**2+((mu-12.45)/.10)**2))
    known=[0*low,185*low,245*low+90*high,90*low+245*high]
    fits=[native(filtered(a)) for a in known]
    assert [f['count'] for f in fits]==[0,1,2,2]
    g=h.create_group('synthetic_rank_swap')
    g.attrs['scope']='separate test namespace. 1 x 4 adjacent virtual pixels. Excluded from measured data.'
    save(g,'signal',np.stack([f['signal'] for f in fits]))
    write_method(g,'darling',np.arange(4),fits,[np.full((f['count'],2),np.nan) for f in fits],(1,4))

def build():
    results={k:[] for k in METHODS}
    changes={k:[] for k in METHODS}
    options=[]
    for i,c in enumerate(corrected):
        fits,log=run(filtered(c))
        options+=record_trials(i,log)
        alt=[run(filtered(c,th))[0] for th in (8,16)]
        for j,k in enumerate(METHODS):
            results[k].append(fits[j])
            changes[k].append(shifts(fits[j],[a[j] for a in alt]))
    with h5py.File(path('panel.h5'),'r') as p:
        aa={k:v[:] for k,v in p.items()}
        attrs=dict(p.attrs)
    ids=aa['pixel_id']
    csvrows=[]
    with h5py.File(path('catalog.h5'),'x') as h:
        h.attrs.update(schema='TF57.panel.v1',scope='only 12 measured locations, check analyzed before reading pixel counts',
            methods=json.dumps({a:version(a) for a in ['darling-pypi','numpy','scipy','h5py']}),
            configuration=json.dumps(dict(threshold=12,threshold_checks=[8,16],gmm_cap=8,starts=[0,1],
                min_sigma_deg=FLOOR,area_deg2=area,score='-2 n mean_weighted_logp + (6k-1) log(max(2,n)), n is occupied cells',
                assignment='no postfilter; deterministic IDs for this revision',darling='no smoothing, k=number of labels')),
            recalc='models.py, catalog.py, panel.py in tf57_peaks',revision=1)
        acquisition=h.create_group('acquisition')
        acquisition.attrs.update(attrs)
        for k,v in aa.items():save(acquisition,k,v)
        diagnostic=h.create_group('diagnostics')
        save(diagnostic,'discarded',aa['corrected']-aa['signal'])
        save(diagnostic,'mixture_trials',np.array(options,dtype=TRIAL))
        with np.load(path('predictive.npz')) as a:
            assert list(a['method'])==METHODS
            save(diagnostic,'fold_index',a['mask_id'])
            pred=a['heldout_predictions']
        for j,k in enumerate(METHODS):
            g=h.create_group(k)
            peaks=write_method(g,k,ids,results[k],changes[k],(256,256))
            modeled=np.stack([f['surface'].sum(0).reshape(shape) for f in results[k]])
            save(g,'shape_residual',aa['signal']-modeled)
            save(g,'heldout_predictions',pred[:,j])
            g.attrs['panel_order']='shape_residual and heldout_predictions use acquisition panel order. assigned and model_components use peak table order.'
            print(k,len(peaks),int(peaks['weak_support'].sum()),int(peaks['touches_edge'].sum()))
            for v in peaks:
                a=int(v['panel_id'])-1
                csvrows.append(dict(panel=f'P{a+1:02}',col=aa['column'][a],row=aa['row'][a],method=k,id=v['id'],
                    phi_deg=v['center_deg'][0],mu_deg=v['center_deg'][1],assigned_sum=v['assigned_sum'],sample_max=v['sample_max'],
                    amplitude=v['amplitude'],integral_counts_deg2=v['integral_counts_deg2'],support_cells=v['support_cells'],
                    edge=int(v['touches_edge']),weak=int(v['weak_support']),cap_hit=int(v['cap_hit']),
                    status=v['fit_status'].decode(),shift8_deg=v['center_shift_deg_at_8_16'][0],shift16_deg=v['center_shift_deg_at_8_16'][1]))
        assoc=h.create_dataset('associations',shape=(0,),maxshape=(None,),dtype=LINK)
        assoc.attrs['status']='Empty. Neighbor linking and layer matching are outside B1-B3.'
        rank_fixture(h)
    write_csv('peaks.csv',csvrows)
if __name__=='__main__':build()

