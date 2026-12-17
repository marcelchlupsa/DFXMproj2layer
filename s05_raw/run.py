from pathlib import Path
import sys
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'s05'))
from compare import transform,op,common,test,train,pr
from peaks import domains
from slices import *
ids=list(range(24,37))
def prep(i,k):
    folder=out if i in (24,25,35,36) else out.parent/'s05'
    with h5py.File(folder/f'raw{i}.h5') as h:
        assert h.attrs['complete']
        raw=h['raw'][:];lo=int(h.attrs['lo'])
    n,ny,nx=raw.shape
    a=raw.reshape(n,ny//k,k,nx//k,k).mean((2,4),dtype='f')
    assert np.array_equal(a.sum((1,2),dtype='d')*k*k,raw.sum((1,2)))
    rawmean=raw[:,8:12,500:504].mean((1,2))[common].sum() if i<0 else 0
    del raw
    def sides(x):return np.concatenate([x[:,:,32//k:160//k],x[:,:,864//k:992//k]],axis=2)
    a-=np.median(sides(a),axis=(1,2))[:,None,None]
    a-=np.median(a[::7],axis=0)
    noise=sides(a).std(dtype='d')
    cut=noise*6
    a[a<cut]=0
    if i<0:a=a[:,:,8//k:1016//k]
    return sparse.csr_matrix(a.reshape(n,-1)),lo//k,a.shape[1:],noise,cut,rawmean
def run(k):
    path=out/f'bin{k}.h5'
    logs=[];parts=[]
    with h5py.File(path,'x') as h:
        for i in [-1]+ids:
            s,lo,shape,noise,cut,rawmean=prep(i,k)
            if i<0:
                ny,w=shape
                pix=np.flatnonzero(s.getnnz(0))
                tr=None
                h.attrs.update(shape=shape,raw_p05_sum=rawmean)
            else:
                tr=transform(i,k,lo,shape[0]).astype('d')
                tr.eliminate_zeros()
                pix=np.flatnonzero((s.getnnz(0)>0)&(tr.getnnz(1)>0))
            peaks,ass,loc=domains(s,pix,proj if i<0 else grids[i],i)
            assert len(np.unique(peaks['id']))==len(peaks)
            assert np.allclose(rate(ass),peaks['assigned_counts'])
            g=h.create_group('measurement' if i<0 else f'L{i}')
            g.attrs.update(row_start=lo,column_start=8//k if i<0 else 0,width=shape[1],sigma=noise,threshold=cut)
            save(g,'peaks',peaks);pack(g,'native',ass)
            if i<0:
                projmap=sparse.csr_matrix((np.ones(len(loc)),(pix[loc],np.arange(len(loc)))),shape=(ny*w,len(loc)))
                obs=(projmap@ass)/float(pr['exposure_s'])
                assert np.allclose(abs(obs*float(pr['exposure_s'])-s.T).sum(),0,atol=1e-5)
            else:
                coeff=meta['registered']['gain']*weights(z)[i]/times[i]
                footprint=tr[pix[loc]].tocsr()
                angular=(ass@op[i].T).multiply(common[None,:]).tocsr()*coeff
                angular.eliminate_zeros()
                part=(footprint.T@angular).tocsr()
                direct=(op[i]@(s.astype('d')@tr)).T.multiply(common[None,:]).tocsr()*coeff
                assert abs(part-direct).sum()<=1.e-9*max(1,direct.sum())
                pack(g,'footprint',footprint);pack(g,'angular',angular)
                parts.append(part)
            logs.append(dict(bin=k,layer=i,noise=noise,threshold=cut,peaks=len(peaks),native_cells=ass.nnz,native_counts=ass.sum()))
            print(k,i,len(peaks),round(cut,2))
        pred=sum(parts)
        rg=np.interp((np.arange(392//k,412//k)+.5)*k/4-.5,np.arange(256),row_gain).repeat(w)
        for name,v in dict(measured=obs,prediction=pred,by_layer=sparse.vstack(parts)).items():pack(h,name,v)
        for name,v in dict(row_gain=rg,train=train,test=test,layers=ids,samz_um=z[ids],phi_mu=proj).items():save(h,name,np.asarray(v))
        h.attrs['complete']=True
    return logs
if __name__=='__main__':
    for k in [1,2,4]:
        if (out/f'bin{k}.h5').exists():
            with h5py.File(out/f'bin{k}.h5') as h:assert h.attrs['complete']
            continue
        logs=run(k)
        with (out/f'noise{k}.csv').open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=logs[0]);w.writeheader();w.writerows(logs)

