"""Estimate translations using only the training subset of matching phi-mu channels."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from projection import *
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize
def pairs(m,t):
    # A sum of spatial cross-correlations over matched angular channels.
    # Pair weights are square roots of signal, to limit single-pixel leverage.
    n=np.diff(m.indptr); v=np.diff(t.indptr)
    i=np.repeat(np.arange(len(n)),n*v)
    if not len(i):raise ValueError('No common signal')
    k=np.arange(len(i))-(np.cumsum(n*v)-n*v)[i]
    u=m.indptr[i]+k//v[i]
    j=t.indptr[i]+k%v[i]
    yl,xl=np.divmod(m.indices[u],256); yp,xp=np.divmod(t.indices[j],256)
    weights=np.sqrt(m.data[u]*t.data[j]).astype('d')
    weights/=np.sqrt(float(m.sum())*float(t.sum()))
    return yl,xl,yp,xp,weights
def corr(m,t,flips=False):
    yl,xl,yp,xp,wt=pairs(m,t)
    ys=[yl,255-yl] if flips else [yl]
    xs=[xl,255-xl] if flips else [xl]
    maps=[]
    for yi in ys:
        for xi in xs:
            v=(yp-yi+255)*511+xp-xi+255
            cc=np.bincount(v,weights=wt,minlength=511**2).reshape(511,511)
            maps.append(gaussian_filter(cc,1.6)[115:396,115:396].astype('f'))
    return np.array(maps)
def result(ids,maps):
    # Global offset estimate for each fixed ray sign and axis reversal.
    # Each normalized layer contributes one vote for its highest score.
    y0=140
    best=[]
    for k in range(maps.shape[1]):
        a=maps[:,k]
        for sign in (1,-1,0):
            offset=sign*slope*d[ids]
            total=np.zeros(a.shape[1:])
            for j,m in enumerate(a):
                delta=int(round(offset[j]))
                lo,hi=max(0,-delta),min(len(m),len(m)-delta)
                total[lo:hi]+=m[lo+delta:hi+delta]
            sy0,sx0=np.unravel_index(total.argmax(),total.shape)
            pos=[sx0-y0,sy0-y0]
            best.append([total.max()/len(ids),k,sign,*pos])
    return sorted(best,reverse=True)
def get_maps(ids,redo=False):
    op,valid=matrix_set()
    train,_=split(valid)
    obs=observed()[train].tocsr()
    maps=[]
    cache=local('correlation')
    cache.mkdir(exist_ok=True)
    for i in ids:
        dest=local('correlation/%02d.npy'%i)
        if dest.exists():maps.append(np.load(dest));continue
        cand=(op[i][train]@layer(i)).tocsr()
        a=corr(cand,obs,True)
        with dest.open('xb') as f:np.save(f,a)
        maps.append(a)
    return np.array(maps)
def coarse(ids,maps):
    res=result(ids,maps)
    print('global [score,flip code,sign,dx,dy]',np.round(res[:6],6))
    for i,a in zip(ids,maps):
        y,x=np.unravel_index(a[0].argmax(),a[0].shape)
        print('%2d  %6.1f     %4d %4d   %.5f   %.5f'%(i,d[i],x-140,y-140,a[0].max(),a.max()))
if __name__=='__main__':
    ids=np.array(sorted(int(x.stem[1:]) for x in local('layers').glob('L*.npz')))
    if '--coarse' in sys.argv:ids=ids[ids%5==0]
    coarse(ids,get_maps(ids))
