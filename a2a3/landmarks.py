"""Calibrate an affine projection from angular intensity centroids.

Candidate landmarks are weighted detector centroids of angular tiles. These are
signal statistics, not independently identified structural fiducials.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from compare import *
from scipy.optimize import least_squares
def summaries(s):
    a=s.tocoo()
    y,x=divmod(a.col,256)
    return np.stack([np.bincount(a.row,weights=v,minlength=1640) for v in (a.data,a.data*(x-127.5),a.data*(y-127.5))],axis=1)
def get_moments():
    d,w,G,t=metadata()
    obs,p,sec=measured()
    moments=[]
    for i,z in enumerate(d):
        W,ok=transfer(G[i],p)
        moments.append((W@summaries(layer(i)))*w[i]/t[i])
    return summaries(mask_detector(obs))/sec,np.stack(moments),d,support(G,p)
def tiles(S,M,d,valid):
    train,test=split(valid)
    x,y=np.indices((41,40))
    ids=((x//5)*8+(y//5)).ravel()
    rows=[]
    for k in np.unique(ids[valid]):
        idx=(ids==k)&valid
        if idx.sum()<10:continue
        part=M[:,idx].sum(1)
        L=part.sum(0)
        A=S[idx].sum(0)
        if min(L[0],A[0])<=0:continue
        rows.append([k,int(train[idx].all()),A[0],L[0],*list(A[1:]/A[0]+127.5),*list(L[1:]/L[0]),part[:,0]@d/L[0]])
    return np.array(rows)
def fit(rows):
    train=rows[:,1]>0
    X=np.c_[np.ones(len(rows)),rows[:,6:9]];Y=rows[:,4:6]
    w=rows[:,2:4]/np.median(rows[train,2:4],axis=0)
    w=np.clip(np.sqrt(np.min(w,axis=1)),.1,2.)
    def err(a):
        return ((X[train]@a.reshape(4,2)-Y[train])*w[train,None]).ravel()
    seed=np.linalg.lstsq(X[train],Y[train],rcond=None)[0]
    mat=least_squares(err,seed.ravel(),loss='soft_l1',f_scale=4).x.reshape(4,2)
    pred=X@mat
    par=[*mat[0],mat[1,0],mat[2,1],*mat[3],mat[2,0],mat[1,1]]
    return np.array(par),pred,np.linalg.norm(pred-Y,axis=1)
if __name__=='__main__':
    S,M,d,valid=get_moments()
    with local('angular_moments.npz').open('xb') as h:np.savez(h,obs=S,stack=M,d=d,valid=valid)
    rows=tiles(S,M,d,valid)
    par,pred,rd=fit(rows)
    print('candidate transform',par)
    for i in (1,0):
        ii=rows[:,1]==i
        print('train' if i else 'holdout',ii.sum(),'error quartiles',np.percentile(rd[ii],[25,50,75]))
    with local('tile_centroids.csv').open('x') as h:
        np.savetxt(h,np.c_[rows,pred,rd],delimiter=',',comments='',header='tile,train,TF57_sum,layer_sum,x_obs,y_obs,x_layer_centered,y_layer_centered,uz_relative_um,x_pred,y_pred,error_bins')

