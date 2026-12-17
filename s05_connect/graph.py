from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from build import *
from scipy.sparse.csgraph import connected_components,dijkstra
with h5py.File(work/'volume.h5') as f:
    nodes=f['peaks'][:];profiles=unpack(f['angular']);target=f['targets'][:]
N=len(nodes)
Z=nodes['layer'].astype(int);Y,X=divmod(nodes['pixel'].astype(int),256)
C=nodes['center_deg']
ok=(nodes['support']>=3)&~nodes['edge']
samx=np.array([float(r['samx'])*1000 for r in rows])
coords=np.array([pitch*X+samx[Z]-samx[30],row_pitch*Y,z[Z]]).T
norms=np.sqrt(rate(profiles.multiply(profiles)))
code=65536*Z+256*Y+X
assert np.all(code[1:]>=code[:-1])
assert ok[target[:,1:]].all()
def edges(delta,good=ok):
    u=np.flatnonzero(good)
    q=code[u]+delta
    l=np.searchsorted(code,q);r=np.searchsorted(code,q,'right')
    a=np.repeat(u,r-l)
    b=np.repeat(l-np.cumsum(r-l)+(r-l),r-l)+np.arange(len(a))
    m=good[b]
    return a[m],b[m]
def mutual(a,b,gap):
    l=np.full(N,np.inf);r=l.copy()
    np.minimum.at(l,a,gap);np.minimum.at(r,b,gap)
    return (gap==l[a])&(gap==r[b])
def links(deltas,good=ok,reciprocal=True,overlap=0,angles=C):
    aa=[];bb=[];dd=[]
    for delta in deltas:
        a,b=edges(delta,good)
        gap=dist(angles[a],angles[b])
        sel=mutual(a,b,gap) if reciprocal else np.ones(len(a),bool)
        if overlap>0:sel&=rate(profiles[a].multiply(profiles[b]))>=overlap*norms[a]*norms[b]
        aa.append(a[sel]);bb.append(b[sel]);dd.append(gap[sel])
    a,b,d=map(np.concatenate,[aa,bb,dd])
    return a,b,d,dist(coords[a],coords[b])
def graph(e,cut):
    a,b,d,w=e;keep=d<=cut
    mat=sparse.csr_matrix((w[keep],(a[keep],b[keep])),shape=(N,N))
    return mat+mat.T
def check(e,cut,verbose=False):
    mat=graph(e,cut)
    _,comp=connected_components(mat,directed=False)
    count=np.bincount(comp)
    same=comp[target[:,1]]==comp[target[:,2]]
    ans=[]
    for i,u,v in target:
        direct=dist(coords[u],coords[v])
        rec=dict(**loc(i),index=i,u=u,v=v,layer_a=Z[u],layer_b=Z[v],gap_deg=dist(C[u],C[v]),distance_um=direct,
                 component_a=comp[u],component_b=comp[v],size_a=count[comp[u]],size_b=count[comp[v]],connected=0,local=0,length_um=np.nan,stretch=np.nan,max_deg=np.nan,steps=0,repeated_voxel=0,path='')
        if comp[u]==comp[v]:
            distances,prior=dijkstra(mat,indices=u,return_predecessors=True,limit=np.inf)
            path=[v]
            while path[-1]!=u:path.append(prior[path[-1]])
            p=np.array(path[::-1])
            repeat=len(p)-len(np.unique(code[p]))
            rec.update(connected=1,local=int(distances[v]<=2*direct and not repeat),length_um=distances[v],stretch=distances[v]/direct,max_deg=dist(C[p[1:]],C[p[:-1]]).max(),steps=len(p)-1,repeated_voxel=repeat,path=' '.join(map(str,p)))
        ans.append(rec)
    if verbose:print(cut,'links',mat.nnz//2,'largest',count.max(),'connected',sum(same),'local',sum(r['local'] for r in ans),'p05',[(r['stretch'],r['size_a'],r['size_b']) for r in ans if r['index']==1388])
    return ans
face=[1,256,65536]
if __name__=='__main__':
    print('supported nodes',sum(ok))
    for name,steps,rule,overlap in [('main',face,True,0),('all',face,False,0),('profile',face,True,.3),('diag',[1,256,65536,65535,65537,65280,65792],True,0)]:
        print(name)
        e=links(steps,reciprocal=rule,overlap=overlap)
        for t in [.08,.10,.125,.15,.175,.20]:
            a=check(e,t,True)
            if t==.15 and name=='main':
                for r in a:print(r['index'],r['layer_a'],r['layer_b'],round(r['distance_um'],1),round(r['stretch'],2),r['size_a'],r['size_b'])

