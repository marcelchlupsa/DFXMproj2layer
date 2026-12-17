"""B2 weighted 2-D Gaussian EM and direct DARLING segmentation on the same grid."""
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.optimize import linear_sum_assignment
from darling import properties
from panel import path,h5py

with h5py.File(path('panel.h5'),'r') as f:
    motors=f['motors_deg'][:]
    corrected=f['corrected'][:].astype('d')
    border=f['angular_border'][:].ravel()
xy=motors.reshape(2,-1).T.copy()
shape=motors.shape[1:]
area=float(np.median(np.diff(motors[0],axis=0))*np.median(np.diff(motors[1],axis=1)))
METHODS=['single','darling','mixture']
FLOOR=.055
def filtered(a,threshold=12):
    return np.where(a>=threshold,a,0.).astype('d').reshape(shape)

def floor_cov(c):
    eig,v=np.linalg.eigh(c)
    return (v*np.maximum(eig,FLOOR**2)[:,None,:]) @ v.transpose(0,2,1)

def stats(x,w):
    mass=w.sum(axis=1)
    mu=(w@x)/np.maximum(mass[:,None],1.e-200)
    a=x[:,0][None,:]-mu[:,0,None]
    b=x[:,1][None,:]-mu[:,1,None]
    v=np.array([(w*a*a).sum(1),(w*a*b).sum(1),(w*b*b).sum(1)]).T
    cov=v[:,[0,1,1,2]].reshape(-1,2,2)/np.maximum(mass[:,None,None],1.e-200)
    return mass,mu,cov

def logprob(x,mass,mu,cov):
    a=x[:,0][None,:]-mu[:,0,None]
    b=x[:,1][None,:]-mu[:,1,None]
    A,B,D=cov[:,0,0,None],cov[:,0,1,None],cov[:,1,1,None]
    det=A*D-B*B
    return np.log(mass[:,None]/(2*np.pi*np.sqrt(det)))-.5*(D*a*a-2*B*a*b+A*b*b)/det

def init(x,w,k,seed):
    # Both initializers allow components without a distinct local maximum.
    if seed==0:
        c=[np.argmax(w)]
        for _ in range(1,k):
            ds=np.sum((x[:,None,:]-x[c])**2,axis=2).min(axis=1)
            c.append(np.argmax(ds*w))
    else:
        rng=np.random.default_rng(371+59*k+seed)
        c=[rng.choice(len(x),p=w/w.sum())]
        for _ in range(1,k):
            ds=np.sum((x[:,None,:]-x[c])**2,axis=2).min(axis=1)
            c.append(rng.choice(len(x),p=ds*w/(ds@w)))
    return np.argmin(np.sum((x[:,None,:]-x[c])**2,axis=2),axis=1)

def fit_one(x,w,k,seed):
    lab=init(x,w,k,seed)
    p=(lab[None,:]==np.arange(k)[:,None])*w
    last=-np.inf
    for it in range(120):
        mass,mu,cov=stats(x,p)
        if mass.min()<1.e-6*w.sum():return None
        cov=floor_cov(cov)
        lp=logprob(x,mass/mass.sum(),mu,cov)
        top=lp.max(0)
        rel=np.exp(lp-top)
        norm=rel.sum(0)
        ll=(w@(top+np.log(norm)))/w.sum()
        p=rel*(w/norm)
        if abs(ll-last)<1.e-7:break
        last=ll
    # Scale-invariant BIC-style heuristic, one observation per occupied grid bin.
    n=len(x)
    score=-2*n*ll+(6*k-1)*np.log(max(2,n))
    return dict(k=k,seed=seed,score=score,logp=ll,iterations=it+1,converged=it<119,
                mu=mu,cov=cov,positive=p,model_weight=mass)

def finish(signal,method,assigned,mu,cov,model_weight=None,cap=False,status='ok'):
    n=len(mu)
    w=assigned.sum(axis=1)
    if n:
        idx=np.lexsort((mu[:,1],mu[:,0]))
        assigned,mu,cov,w=assigned[idx],mu[idx],cov[idx],w[idx]
        # A common smooth proxy for shape comparisons. DARLING itself supplies
        # domains and moments. Its actual assignments are saved separately.
        used=floor_cov(cov)
        amt=w if model_weight is None else model_weight[idx]
        amp=area*amt/(2*np.pi*np.sqrt(np.linalg.det(used)))
        surface=np.exp(logprob(xy,amt,mu,used))*area
    else:
        surface=np.zeros((0,len(xy)))
        amp=np.zeros(0)
    return dict(method=method,count=n,assigned=assigned,mu=mu,cov=cov,mass=w,
                amplitude=amp if method!='darling' else np.full(n,np.nan),
                integral=area*amt if n and method!='darling' else np.full(n,np.nan),
                surface=surface,cap=bool(cap),status=status,signal=signal)

def empty(s,method):
    return finish(s,method,np.zeros((0,len(xy))),np.empty((0,2)),np.empty((0,2,2)),status='empty')

def native(s,sigma=0.):
    if not s.any():return empty(s,'darling')
    # Smooth only for label discovery in the sensitivity test, never for photometry.
    a=gaussian_filter(s,sigma) if sigma else s.copy()
    labels,n=properties.local_max_label(np.ascontiguousarray(a),loop_outer_dims=False)
    if not sigma:
        feat=properties.peaks(np.ascontiguousarray(a),coordinates=motors,k=int(n),loop_outer_dims=False)
    assign=(labels.ravel()[None,:]==np.arange(1,n+1)[:,None])*s.ravel()
    assign=assign[assign.sum(1)>0]
    m,mu,cov=stats(xy,assign)
    if not sigma:
        assert np.allclose(np.sort(feat['sum_intensity'].ravel()),np.sort(m),rtol=1.e-5)
        fm=np.stack([feat['mean_axis_0'].ravel(),feat['mean_axis_1'].ravel()],axis=1)
        dist=np.linalg.norm(fm[:,None]-mu[None,:],axis=2)
        assert dist[linear_sum_assignment(dist)].max()<1.e-4
    assert np.allclose(assign.sum(0),s.ravel())
    return finish(s,'darling',assign,mu,cov)

def candidates(s,cap=8,seeds=(0,1)):
    mask=s.ravel()>0
    if not mask.any():return []
    x=xy[mask]
    w=s.ravel()[mask]
    return [r for k in range(1,min(cap,len(w))+1) for j in (seeds if k>1 else (0,))
            if (r:=fit_one(x,w,k,j)) is not None]

def choose(s,trials,cap=8,seed=None,single=False):
    method='single' if single else 'mixture'
    if not trials:return empty(s,method)
    opts=[r for r in trials if r['k']<=(1 if single else cap) and (seed is None or r['seed']==seed or r['k']==1)]
    r=min(opts,key=lambda t:t['score'])
    assignment=np.zeros((r['k'],len(xy)))
    assignment[:,s.ravel()>0]=r['positive']
    assert np.allclose(assignment.sum(0),s.ravel())
    return finish(s,method,assignment,r['mu'],r['cov'],r['model_weight'],
                  cap=r['k']==cap and not single,status='ok' if r['converged'] else 'iteration_limit')

def run(s,cap=8,seeds=(0,1)):
    fits=candidates(s,cap,seeds)
    return [choose(s,fits,single=True),native(s),choose(s,fits,cap)],fits

def pair(a,b):
    dist=np.linalg.norm(np.asarray(a)[:,None,:]-np.asarray(b)[None,:,:],axis=-1)
    ii,jj=linear_sum_assignment(dist)
    return ii,jj,dist[ii,jj]

def fit_error(a):
    diff=a['signal']-a['surface'].sum(axis=0).reshape(shape)
    denom=np.linalg.norm(a['signal'])
    adj=(np.sum(diff[:,1:]*diff[:,:-1])+np.sum(diff[1:]*diff[:-1]))/(2*np.sum(diff**2)) if diff.any() else np.nan
    return np.linalg.norm(diff)/denom if denom else np.nan,adj

