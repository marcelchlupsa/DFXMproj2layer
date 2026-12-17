"""A2. Train on angle blocks and a subset of layers. Freeze models before evaluating."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from align import *
from scipy.interpolate import RectBivariateSpline

def fit_models(ids,allmaps):
    # Never fit to the validation layers. Every fourth slice is withheld.
    fit=ids%4!=1
    use=ids[fit]; maps=allmaps[fit]
    coarse=result(use,maps)
    # The primary geometry preserves raw camera orientation in both acquisitions.
    # Check both signs with exact physical magnitude, plus a zero-motion baseline.
    def peak(sign):
        return next(v for v in coarse if v[1]==0 and v[2]==sign)
    sign=max((1,-1),key=lambda k:peak(k)[0])
    axis=np.arange(-140,141)
    spl=[RectBivariateSpline(axis,axis,q) for q in maps[:,0]]
    def objective(x):
        a,b,u,v=x
        return -np.mean([s.ev(b+v*depth,a+u*depth) for s,depth in zip(spl,d[use])])*1000
    def optimize(s):
        x=peak(s)
        u,v=0.,s*slope
        r=minimize(lambda vec:objective([*vec,u,v]),x[3:],method='Nelder-Mead',options={'xatol':.0001})
        return np.array([*r.x,u,v])
    fixed=optimize(0)
    phys=optimize(sign)
    bounds=[(phys[0]-12,phys[0]+12),(phys[1]-12,phys[1]+12),(-.10,.10),(phys[3]-.12,phys[3]+.12)]
    # Fixed magnification and continuous offsets. The last two terms shear the volume.
    reg=minimize(objective,phys,method='L-BFGS-B',bounds=bounds)
    assert reg.success or reg.fun<=objective(phys)
    def convert(p):return [127.5+p[0],127.5+p[1],sx,sy,p[2],p[3],0.,0.]
    return {k:convert(v) for k,v in [('column',fixed),('geometry',phys),('registered',reg.x)]},coarse
def holdout_maps(ids):
    W,g=matrix_set()
    tr,te=split(g)
    obs=observed()[te].tocsr()
    return np.stack([corr((W[i][te]@layer(i)).tocsr(),obs)[0] for i in ids])
def displacement(par,ds):
    return (par[0]-127.5+par[4]*ds,par[1]-127.5+par[5]*ds)
def check_offsets(ids,maps,par):
    response=[]
    for i,q in zip(ids,maps):
        yy,xx=np.unravel_index(q.argmax(),q.shape)
        x,y=xx-140,yy-140
        xp,yp=displacement(par,d[i])
        dist=np.hypot(x-xp,y-yp)
        # Use the global offset maximum so ambiguity is visible even far from fit.
        response.append([i,z[i],d[i],x,y,xp,yp,dist,q.max(),map_coordinates(q,[[yp+140],[xp+140]],order=1)[0],int(i%4==1)])
    return np.asarray(response)
def get(ids):
    tm=get_maps(ids)
    models,coarse=fit_models(ids,tm)
    return models,coarse,tm[:,0]
if __name__=='__main__':
    ids=np.array(sorted(int(x.stem[1:]) for x in local('layers').glob('L*.npz')))
    models,coarse,tm=get(ids)
    for k,x in models.items():print(k,np.round(x,4))
    print('training offset peaks (unvalidated)')
    print(np.round(check_offsets(ids,tm,models['registered']),3))

