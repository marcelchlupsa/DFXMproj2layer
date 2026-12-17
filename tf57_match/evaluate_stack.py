"""A2 and A3. Train registration and a single gain on training blocks only."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from registration import *
from scipy.ndimage import gaussian_filter
def smooth(a,sigma=1.25):
    return gaussian_filter(np.asarray(a,dtype='d'),sigma,mode='constant')
def angular(a):return a.sum(1).A1.reshape(41,40)
def measure(obs,pred,sel):
    a=obs[sel];b=pred[sel]
    A=zsum(a).astype('d'); B=zsum(b).astype('d')
    P=a.sum(1).A1;Q=b.sum(1).A1
    den=np.sqrt(a.multiply(a).sum(0).A1.astype('d')*b.multiply(b).sum(0).A1)
    local_score=(a.multiply(b).sum(0).A1/np.maximum(den,1e-18)).reshape(256,256)
    # Spatial tolerance test. Both maps receive the same Gaussian blur.
    return dict(observed_sum=float(A.sum()),predicted_sum=float(B.sum()),ratio=float(B.sum()/A.sum()),
        relative_L1=float(abs(A-B).sum()/A.sum()),spatial_cosine=cosine(A,B),
        blurred_cosine=cosine(smooth(A),smooth(B)),angular_cosine=cosine(P,Q),
        local_angular_cosine=float((local_score*A).sum()/A.sum()),
        joint_cosine=float(a.multiply(b).sum()/np.sqrt(float(a.multiply(a).sum())*float(b.multiply(b).sum())))),local_score
def project(ids,par,op,valid,obs,train):
    pred=stack(ids,op,par)
    pred=pred.multiply(valid[:,None]).tocsr()
    pred.eliminate_zeros()
    gain=float(obs[train].sum()/pred[train].sum())
    return pred*gain,gain
def run(ids,out):
    out.mkdir(exist_ok=False)
    op,valid=matrix_set()
    train,test=split(valid)
    obs=observed()
    models,coarse,training=get(ids)
    summary=dict(ids=ids.tolist(),model_params=models,coarse_orientation=np.asarray(coarse).tolist(),
        train_channels=int(train.sum()),test_channels=int(test.sum()),supported_intensity=float(obs[valid].sum()/obs.sum()))
    saved=dict(z_um=z[ids],layer_index=ids,phi_mu=proj,train=train.reshape(41,40),test=test.reshape(41,40),
        measured=zsum(obs[valid]),test_measured=zsum(obs[test]),angular_measured=angular(obs),depth_weights=weights(z[ids]))
    offset_header='layer,samz_um,relative_samz_um,xcorr_dx,xcorr_dy,fit_dx,fit_dy,error_bins,max_score,score_at_fit,layer_excluded_from_fit'
    testmaps=holdout_maps(ids)
    for tag,maps in [('training',training),('heldout',testmaps)]:
        arr=check_offsets(ids,maps,models['registered'])
        np.savetxt(out/(tag+'_offsets.csv'),arr,delimiter=',',header=offset_header,comments='')
        saved[tag+'_offsets']=arr
        for subset in [arr,arr[arr[:,-1]==1]]:
            print(tag,len(subset),'quartiles bins',np.percentile(subset[:,7],[25,50,75]),'within 3',int((subset[:,7]<=3).sum()))
    for key,par in models.items():
        p,gain=project(ids,par,op,valid,obs,train)
        stats=dict(gain=gain)
        for tag,sel in [('train',train),('test',test),('all',valid)]:
            stats[tag],loc=measure(obs,p,sel)
            if tag=='test':saved['local_'+key]=loc
        saved[key]=zsum(p[valid])
        saved['test_'+key]=zsum(p[test])
        saved['angular_'+key]=angular(p)
        print(key,'params',np.round(par,5),'test',stats['test'])
        summary[key]=stats
        if key=='registered':
            sparse.save_npz(out/'TF57_predicted.npz',p)
            cov=coverage(ids,par); saved['coverage']=cov
            summary['TF57_mass_with_full_lateral_coverage']=float(saved['measured'][cov>.99].sum()/saved['measured'].sum())
            # Per-layer inverse paths in native layer (binned) coordinates.
            Y,X=np.indices((256,256))
            for axis,basecoord,center,grad,scale in [('x',X,par[0],par[4],par[2]),('y',Y,par[1],par[5],par[3])]:
                saved['path_'+axis]=np.asarray([127.5+((basecoord[0] if axis=='x' else basecoord[:,0])-center-grad*d[i])/scale for i in ids],dtype='f')
    with h5py.File(out/'comparison.h5','x') as h:
        for k,v in saved.items():h.create_dataset(k,data=v,compression='gzip')
        h.attrs.update(angle_order='phi, mu_center',spatial_order='row,column in 4x4 saved detector bins',
            units='signal/s, predictions scaled on training channels',stages='samz in micrometres',pixel_um=pitch,layer_y_um=row_pitch,
            mapping='path_x[layer index in file, TF57 col], path_y[layer index in file, TF57 row] in layer bins')
    (out/'metrics.json').write_text(json.dumps(summary,indent=2))
if __name__=='__main__':
    ids=np.arange(48) if '--full' in sys.argv else np.arange(0,26,5)
    run(ids,local('full' if len(ids)==48 else 'six_layers'))



