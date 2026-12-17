"""C1. Follow all native DARLING domains through A3's exact spatial and angular weights."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from slices import *
from darling import properties
from importlib.metadata import version

peak_dtype=np.dtype([('id','i8'),('pixel','i4'),('layer','i2'),('local_id','i2'),('center_deg','d',2),
    ('assigned_counts','d'),('sample_max','d'),('support','i2'),('edge','?')])
foot_dtype=np.dtype([('layer_peak','i4'),('position','i4'),('spatial_weight','d'),('rate','d')])
link_dtype=np.dtype([('projection_peak','i4'),('footprint','i4'),('distance_deg','d'),
                   ('shared_cells','i2'),('overlap_rate','d'),('near','?'),('strong_support','?')])

def domains(matrix,ids,motor,layer_id):
    # Climb at each native angular sample before interpolation. No maximum count.
    xy=motor.reshape(2,-1).T.copy()
    shape=motor.shape[1:]
    border=np.ones(shape,bool)
    border[1:-1,1:-1]=False
    matrix=matrix.tocsc()
    matrix.eliminate_zeros()
    matrix.sort_indices()
    records=[];av=[];ix=[];ind=[0];point=[]
    for ip,pixel in enumerate(ids):
        a,b=matrix.indptr[pixel:pixel+2]
        if a==b:continue
        keys=matrix.indices[a:b]
        vals=matrix.data[a:b].astype('d')
        dense=np.zeros(len(xy))
        dense[keys]=vals
        label,n=properties.local_max_label(dense.reshape(shape),loop_outer_dims=False)
        labels=label.ravel()[keys].astype(int)-1
        assert labels.min()>=0 and labels.max()==n-1
        mass=np.bincount(labels,weights=vals)
        mu=np.column_stack([np.bincount(labels,weights=vals*coord[keys])/mass for coord in xy.T])
        order=np.lexsort((mu[:,1],mu[:,0]))
        for rank,j in enumerate(order,1):
            match=labels==j
            bins=keys[match]
            uid=(2 if layer_id<0 else 10+layer_id)*10**9+int(pixel)*10000+rank
            records.append((uid,pixel,layer_id,rank,mu[j],mass[j],vals[match].max(),len(bins),border.ravel()[bins].any()))
            point.append(ip)
            av.extend(vals[match])
            ix.extend(bins)
            ind.append(len(ix))
    array=sparse.csr_matrix((av,ix,ind),shape=(len(records),len(xy)),dtype=float)
    assert array.nnz==matrix[:,ids].nnz and np.isclose(array.sum(),matrix[:,ids].sum(),rtol=1e-6)
    return np.array(records,dtype=peak_dtype),array,np.array(point,dtype=int)

def main():
    W,valid=matrix_set()
    from projection import measured,mask_detector
    raw,grid,sec=measured()
    assert np.array_equal(grid,proj)
    obs,assignment,indices=domains(mask_detector(raw),flat,proj,-1)
    for i in range(48):
        W[i]=W[i].multiply(valid[:,None]).tocsr()
        W[i].eliminate_zeros()
    group=np.zeros(len(obs),dtype='i8')
    with h5py.File(file('../tf57_links/native.h5'),'r') as f:
        prior=f['peaks'][:]
        mask=f['analyzed'][:].ravel()
    with h5py.File(file('../tf57_links/screened.h5'),'r') as f:
        groups=f['group_id'][:]
        counts=f['group_size'][:]
        assert np.array_equal(prior['id'],f['detection_id'][:])
    select=np.flatnonzero(mask[obs['pixel']])
    ii=np.flatnonzero(index[prior['pixel_id']]>=0)
    assert len(ii)==len(select)
    order=np.argsort(obs['id'][select])
    ss=select[order]
    assert np.array_equal(obs['id'][ss],prior['id'][ii])
    assert np.allclose(obs['center_deg'][ss],prior['center_deg'][ii],atol=1e-9)
    assert np.array_equal(obs['assigned_counts'][ss],prior['assigned_sum'][ii])
    group[ss]=np.where(counts[ii]>1,groups[ii],0)
    print('Projection peaks',len(obs),'B4 reproduced',len(ii),flush=True)
    # Label lookup sorted by combined destination pixel and angular sample.
    coo=assignment.tocoo()
    code=indices[coo.row]*1640+coo.col
    perm=np.argsort(code)
    code=np.r_[code[perm],np.iinfo(np.int64).max]
    lookup=coo.row[perm]
    assert (np.diff(code)>0).all()
    sources=[];intensities=[];footprints=[];matches=[]
    src_begin=0
    foot_begin=0
    with h5py.File(file('slices.h5'),'r') as h:
        truth=h['registered'][:].reshape(48,-1)
        angular=unpack(h['layer_angular'])
    err=[]
    for i,dz in enumerate(weights(z)):
        m=layer(i).tocsc()
        ids=np.flatnonzero(np.diff(m.indptr))
        yy,xx=divmod(ids,256)
        choices=[]
        for flag,pix,w in stencil(*mapxy(xx,yy,d[i],param)):
            dest=index[pix]
            keep=(dest>=0)&(w>0)
            choices.append((np.flatnonzero(flag)[keep],dest[keep],w[keep]))
        selected=np.unique(np.concatenate([c[0] for c in choices]))
        src,amps,point=domains(m,ids[selected],grids[i],i)
        mapped=(W[i].astype('d')@amps.T).T.tocsr()
        mapped.eliminate_zeros()
        mapped*=dz/times[i]*meta['registered']['gain']
        allpix=selected[point]
        terms=[]
        for keys,dest,wt in choices:
            slots=np.full(len(ids),-1)
            slots[keys]=np.arange(len(keys))
            local_index=slots[allpix]
            pick=np.flatnonzero(local_index>=0)
            ref=local_index[pick]
            terms.append((pick,dest[ref],wt[ref]))
        which,dest,wt=[np.concatenate(v) for v in zip(*terms)]
        val=mapped[which].multiply(wt[:,None]).tocoo()
        sums=np.bincount(val.row,weights=val.data,minlength=len(dest))
        rates=np.bincount(dest,weights=sums,minlength=len(flat))
        assert np.allclose(rates,truth[i],rtol=3e-5,atol=1.e-4),i
        chk=sparse.csr_matrix((val.data,(dest[val.row],val.col)),shape=(len(flat),1640))
        ref=angular[i*len(flat):(i+1)*len(flat)]
        err.append(float(abs(chk-ref).sum()/max(1.,ref.sum())))
        assert err[-1]<1e-5
        rec=np.empty(len(dest),dtype=foot_dtype)
        rec['layer_peak']=which+src_begin
        rec['position']=dest
        rec['spatial_weight']=wt
        rec['rate']=sums
        # Each pair has a positive product on at least one common angular sample.
        keys=dest[val.row]*1640+val.col
        where=np.searchsorted(code,keys)
        ok=code[where]==keys
        op=lookup[where[ok]].astype('i8')
        key=op*len(dest)+val.row[ok]
        unique,inverse=np.unique(key,return_inverse=True)
        pair,part=np.divmod(unique,len(dest))
        cand=np.empty(len(pair),dtype=link_dtype)
        cand['projection_peak']=pair
        cand['footprint']=part+foot_begin
        cand['distance_deg']=np.linalg.norm(obs['center_deg'][pair]-src['center_deg'][which[part]],axis=1)
        cand['overlap_rate']=np.bincount(inverse,weights=val.data[ok])
        cand['shared_cells']=np.bincount(inverse)
        cand['near']=cand['distance_deg']<=.15
        cand['strong_support']=(obs['support'][pair]>=3)&(src['support'][which[part]]>=3)&~obs['edge'][pair]&~src['edge'][which[part]]
        sources.append(src); intensities.append(amps);footprints.append(rec);matches.append(cand)
        src_begin+=len(src);foot_begin+=len(rec)
        if i%12==11:print(i+1,'layers, source peaks',src_begin,flush=True)
    src=np.concatenate(sources)
    rec=np.concatenate(footprints)
    cand=np.concatenate(matches)
    print('source peaks, footprints, overlaps, near',len(src),len(rec),len(cand),cand['near'].sum(),max(err))
    assert np.all(cand['overlap_rate']>0)
    assert np.all(rec['position'][cand['footprint']]==indices[cand['projection_peak']])
    assert np.all(np.bincount(cand['footprint'],weights=cand['overlap_rate'],minlength=len(rec))<=rec['rate']+1e-7)
    with h5py.File(file('peaks.h5'),'x') as h:
        h.attrs.update(method='DARLING native local_max_label, no smoothing or peak limit',version=version('darling-pypi'),
            ccmth_deg=5.9732400746967595,layer_ccmth_deg=float(rows[0]['ccmth']),basis='shared settings as in slices.h5. Rates include uniform A3 scaling.',
            indexes='zero based row references. position indexes flattened pixel_id in slices.h5; pixel = row*256+column',
            interpretation='near requires >0 retained common angular overlap and native centers within 0.15 deg. No exclusive assignment.',
            prior_b4_detections=len(ii),max_angular_relative_l1=max(err))
        for k,a in dict(projection_peaks=obs,position=indices,prior_b4_group=group,layer_peaks=src,
                  footprints=rec,overlap=cand,layer_motors=grids,mask=valid,projection_rate=rate(assignment[:,valid])/sec).items():save(h,k,a)
        pack(h,'projection_assignments',assignment)
        pack(h,'layer_assignments',sparse.vstack(intensities))
if __name__=='__main__':main()

