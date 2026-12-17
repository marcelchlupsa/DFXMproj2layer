"""Apply an independently specified transform to the cached angular stack.

Run with --params cx cy sx sy dx dy tilt skew --tag NAME.
Coordinates in 4x4 detector bins. dx and dy per micrometre of increasing uz.
No raw data access. Requires geometry.csv, angles.npy and extracted layers.
"""
from pathlib import Path
import sys,csv,json,argparse,re
sys.path.insert(0,str(Path(__file__).resolve().parent))
from projector import *

def metadata():
    table=list(csv.DictReader(local('geometry.csv').open()))
    assert [int(r['layer']) for r in table]==list(range(-2,61))
    rows=table[2:]
    d=np.array([float(r['uz']) for r in rows])
    d=(d-d[30])*1000
    assert np.all(np.diff(d)>0)
    weights=np.abs(np.gradient(d))
    grid=np.load(local('angles.npy'))[2:]
    assert grid.shape==(61,2,41,40)
    times=np.array([float(r['exposure_s']) for r in rows])
    return d,weights,grid,times
def support(grids,p):
    return np.logical_and.reduce([transfer(grid,p)[1] for grid in grids])
def split(valid):
    # Whole 5x5 angular blocks, one in four withheld. No random-pixel leakage.
    i,j=np.indices((41,40))
    hold=((i//5+2*(j//5))%4==0).ravel()
    return valid&~hold,valid&hold
def model(par,d,weights,grids,times,p,valid):
    pred=sparse.csr_matrix((1640,65536),dtype='f')
    footprint=np.zeros((256,256))
    yy,xx=np.indices((252,252));yy=yy.ravel()+2;xx=xx.ravel()+2
    J=abs(par[2]*par[3]-par[6]*par[7])
    assert J>1e-6
    for i,z in enumerate(d):
        W,ok=transfer(grids[i],p)
        part=deposit(layer(i),z,par)
        pred+=(W@part)*np.float32(weights[i]*J/times[i])
        for _,col,w in stencil(*mapxy(xx,yy,z,par)):
            footprint.ravel()[:]+=np.bincount(col,weights=w,minlength=65536)*weights[i]*J
    pred=pred.multiply(valid[:,None]).tocsr()
    pred.eliminate_zeros()
    return pred,footprint/weights.sum()
def scores(obs,sim,idx,mask):
    a,b=obs[idx][:,mask.ravel()],sim[idx][:,mask.ravel()]
    za,zb=a.sum(0).A1,b.sum(0).A1
    aa,ab=a.sum(1).A1,b.sum(1).A1
    an=np.sqrt(a.multiply(a).sum(0).A1)
    bn=np.sqrt(b.multiply(b).sum(0).A1)
    angular=a.multiply(b).sum(0).A1/np.maximum(an*bn,1e-20)
    active=za>0
    return dict(channels=int(idx.sum()),spatial_cosine=cosine(za,zb),angular_cosine=cosine(aa,ab),
        relative_L1=float(abs(za-zb).sum()/max(za.sum(),1e-12)),sum_ratio=float(zb.sum()/max(za.sum(),1e-12)),
        detector_bins=int(mask.sum()),active_bins=int(active.sum()),
        weighted_local_angular_cosine=float(np.average(angular[active],weights=za[active])))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--params',type=float,nargs=8,required=True)
    parser.add_argument('--tag',type=str,required=True)
    args=parser.parse_args()
    assert re.fullmatch('[a-zA-Z0-9_-]+',args.tag)
    d,w,G,t=metadata()
    obs,p,sec=measured();obs=mask_detector(obs)/float(sec)
    valid=support(G,p)
    train,test=split(valid)
    pred,coverage=model(args.params,d,w,G,t,p,valid)
    mask=coverage>.01
    scale=float(obs[train][:,mask.ravel()].sum()/pred[train][:,mask.ravel()].sum())
    assert np.isfinite(scale) and scale>0
    pred*=scale
    report=dict(transform=args.params,scale=scale,supported=int(valid.sum()),TF57_intensity_in_footprint=float(zsum(obs[valid])[mask].sum()/obs[valid].sum()))
    for k,ix in [('train',train),('test',test),('all',valid)]:report[k]=scores(obs,pred,ix,mask)
    print(json.dumps(report,indent=2))
    folder=local(args.tag);folder.mkdir()
    (folder/'metrics.json').write_text(json.dumps(report,indent=2))
    sparse.save_npz(folder/'predicted.npz',pred)
    np.savez(folder/'support.npz',coverage=coverage,train=train,test=test,valid=valid,
        observed=zsum(obs[valid]),predicted=zsum(pred[valid]),angles=p)

