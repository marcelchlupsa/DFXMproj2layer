"""C1 entry point. Preserve the B4 floating-point ordering for tied projection centers."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import peaks
import numpy as np
from scipy import sparse
sys.path.insert(0,str(peaks.file('../tf57_peaks')))
from models import native,shape,motors
native_layer_domains=peaks.domains

def canonical_domains(matrix,ids,motor,layer_id):
    if layer_id>=0:
        return native_layer_domains(matrix,ids,motor,layer_id)
    assert np.array_equal(motor,motors)
    # B3/B4 order is determined by the original dense matrix multiplication.
    # A sparse reduction can exchange two nearly tied phi values by one ULP.
    m=matrix.tocsc()
    records=[];vals=[];ix=[];ptr=[0];points=[]
    border=np.ones(shape,bool);border[1:-1,1:-1]=False
    for slot,p in enumerate(ids):
        if m.indptr[p]==m.indptr[p+1]:continue
        a=native(m[:,p].toarray().astype('d').reshape(shape))
        for j,w in enumerate(a['assigned']):
            idx=np.flatnonzero(w)
            records.append((2000000000+int(p)*10000+j+1,p,-1,j+1,a['mu'][j],w.sum(),w.max(),len(idx),border.ravel()[idx].any()))
            vals.extend(w[idx]);ix.extend(idx);ptr.append(len(vals));points.append(slot)
    out=sparse.csr_matrix((vals,ix,ptr),shape=(len(records),motor[0].size))
    assert out.nnz==m[:,ids].nnz
    return np.array(records,dtype=peaks.peak_dtype),out,np.array(points)

if __name__=='__main__':
    peaks.domains=canonical_domains
    peaks.main()

