from pathlib import Path
import sys,time
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'tf57_slices'))
from slices import *
from projection import pr,mask_detector
ids=range(26,35)
op,common=matrix_set()
train,test=split(common)
def load(i,k):
    with h5py.File(out/f'raw{i}.h5') as h:
        assert h.attrs['complete']
        raw=h['raw'][:];lo=h.attrs['lo'];med=h['median'][:]
    n,ny,nx=raw.shape
    a=raw.reshape(n,ny//k,k,nx//k,k).mean((2,4),dtype='f')
    if i<0 and k==4:a=np.floor(a*8+.5)/8
    a-=med[:,None,None]
    a-=np.median(a[::7],axis=0)
    return a,int(lo)//k
def transform(i,k,lo,h):
    fac=4//k
    w=1024//k
    yy,xx=np.indices((h,w))
    x1,y1=mapxy((xx.ravel()+.5)/fac-.5,(yy.ravel()+lo+.5)/fac-.5,d[i],param)
    x1=(x1+.5)*fac-.5-8//k;y1=(y1+.5)*fac-.5-392//k
    v=(xx.ravel()>=8//k)&(xx.ravel()<1016//k)
    assert y1.min()<-1 and y1.max()>20//k
    tr=sparse.csr_matrix((h*w,(1008//k)*(20//k)),dtype='f')
    for g,c,wg in stencil(x1,y1,(20//k,1008//k)):
        tr+=sparse.csr_matrix((wg.astype('f')*v[g],(np.flatnonzero(g),c)),shape=tr.shape)
    return tr
def block(a,k):
    f=4//k
    return a.reshape(5,f,252,f).mean((1,3))
def analyze(k,cut,saveit):
    a,lo=load(-1,k)
    bg=a[:,:,32//k:160//k]
    a=a[:,:,8//k:1016//k]
    shape=a.shape[1:]
    obs=sparse.csr_matrix(np.where(a>=cut,a,0).reshape(1640,-1)).T.tocsr()/float(pr['exposure_s'])
    with h5py.File(file('slices.h5')) as h:
        if k==4:
            p=unpack(h['measured'])[4*M:5*M]
            assert abs(p-obs).sum()/p.sum()<1e-6
            ref=unpack(h['layer_angular'])
    pred=sparse.csr_matrix(obs.shape,dtype='f')
    parts=[]
    for i in ids:
        a,lo=load(i,k)
        tr=transform(i,k,lo,a.shape[1])
        s=sparse.csr_matrix(np.where(a>=cut,a,0).reshape(1320,-1))
        part=(op[i]@(s@tr)).T.tocsr().astype('d')*(meta['registered']['gain']*weights(z)[i]/times[i])
        part=part.multiply(common[None,:]).tocsr();part.eliminate_zeros()
        if k==4:
            r=ref[i*len(flat)+4*M:i*len(flat)+5*M]
            assert abs(part-r).sum()/r.sum()<1e-5
        pred=pred+part
        if saveit:parts.append(part)
    rg=np.interp((np.arange(392//k,412//k)+.5)*k/4-.5,np.arange(256),row_gain).repeat(shape[1])
    if saveit:
        with h5py.File(out/f'bin{k}.h5','x') as h:
            h.attrs.update(shape=shape,threshold=cut,first_row=392//k,first_column=8//k)
            for name,v in dict(measured=obs,prediction=pred,by_layer=sparse.vstack(parts)).items():pack(h,name,v)
            for name,v in dict(row_gain=rg,train=train,test=test,layers=list(ids),samz_um=z[list(ids)],phi_mu=proj).items():save(h,name,np.array(v))
    f=4//k
    aggregate=sparse.csr_matrix((np.ones(obs.shape[0])/f**2,(np.arange(obs.shape[0]),np.repeat(np.arange(1260).reshape(5,252).repeat(f,1),f,0).ravel())),shape=(obs.shape[0],1260))
    for mask,label in [(test,'heldout'),(common,'shared')]:
        for mode,p in [('uniform',pred),('row_gain',pred.multiply(rg[:,None]).tocsr())]:
            x1,x2=obs[:,mask],p[:,mask]
            stats=all_stats(x1,x2)
            co=all_stats(aggregate.T@x1,aggregate.T@x2)
            yield dict(bin=k,threshold=cut,noise_sigma=float(bg.std()),background_passing=float((bg>=cut).mean()),angles=label,mode=mode,
               cosine_at_4x4=co['local_angular_cosine'],**stats)
def main():
    report=[]
    for k,cut in [(4,12),(1,42),(2,23),(2,12),(1,12)]:
        records=list(analyze(k,cut,k==4 or cut>12));report+=records
        print(records[0],flush=True)
    with (out/'scores.csv').open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=report[0]);w.writeheader();w.writerows(report)
if __name__=='__main__':main()
