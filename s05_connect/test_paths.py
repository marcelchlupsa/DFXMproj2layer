from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from graph import *
from scipy.spatial import cKDTree
# A short path cannot leave the ellipsoid with the two endpoints as foci.
tree=cKDTree(coords)
def short(mat,angles=C,xyz=coords,tube=None):
    ans=[]
    tr=tree if xyz is coords else cKDTree(xyz)
    for i,u,v in target:
        D0=dist(xyz[u],xyz[v])
        pool=np.array(tr.query_ball_point((xyz[u]+xyz[v])/2,D0+1e-7))
        keep=ok[pool]&(dist(xyz[pool],xyz[u])+dist(xyz[pool],xyz[v])<=2*D0+1e-6)
        if tube is not None:
            direction=angles[v]-angles[u]
            t=np.clip((angles[pool]-angles[u])@direction/(direction@direction),0,1)
            keep&=dist(angles[pool],angles[u]+t[:,None]*direction)<=tube
        q=np.sort(pool[keep])
        s,t=np.searchsorted(q,[u,v])
        value,prev=dijkstra(mat[q][:,q],indices=s,return_predecessors=True,limit=2*D0+1e-7)
        if not np.isfinite(value[t]):ans.append([]);continue
        route=[t]
        while route[-1]!=s:route.append(prev[route[-1]])
        path=q[route[::-1]]
        ans.append(path.tolist() if len(np.unique(code[path]))==len(path) else [])
    return ans
def shifted(dx,dy):
    # Perturb even layers relative to odd ones. Registered positions change along with cross-layer neighbors.
    xyz=coords.copy();xyz[Z%2==0,:2]+=np.array([pitch*dx,row_pitch*dy])
    a,b,gap,w=links(face[:2])
    arrays=[(a,b,gap,w)]
    for parity in [0,1]:
        sign=1 if parity==0 else -1
        a,b,d,_=links([65536+sign*(dx+256*dy)])
        same=Z[a]%2==parity
        a,b=a[same],b[same]
        assert np.all(Z[b]-Z[a]==1)
        arrays.append((a,b,d[same],dist(xyz[a],xyz[b])))
    return xyz,tuple(map(np.concatenate,zip(*arrays)))
def main():
    e=links(face);report=[];allpaths={}
    for name,ed,t in [('face',e,k) for k in [.08,.10,.125,.15,.175,.20]]+[
       ('profile',links(face,overlap=.30),.10),('profile',links(face,overlap=.30),.15),
       ('narrow',links(face,ok&(Z>=24)&(Z<=36)),.15),
       ('no_mutual',links(face,reciprocal=False),.15),
       ('diagonal',links([1,256,65536,65535,65537,65280,65792]),.15)]:
        key=name+str(round(1000*t))
        r=check(ed,t)
        report.append(dict(variant=name,limit=t,connected=sum(q['connected'] for q in r),short=sum(q['local'] for q in r)))
        allpaths[key]=r
    tab('settings.csv',report);print(report)
    base=allpaths['face150']
    tab('routes.csv',[dict(variant=key,**r) for key,rows0 in allpaths.items() for r in rows0])
    strict=short(graph(e,.10),tube=.10)
    tests={}
    for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)]:
        xyz,ed=shifted(dx,dy)
        tests[f'even_x{dx}_y{dy}']=short(graph(ed,.15),xyz=xyz)
    matched=[];detail=[]
    for j,(i,u,v) in enumerate(target):
        main=base[j]
        rec=dict(**loc(i),event=i,main_source=S['id'][D['s'][choose(i)[0]]],offset_source=S['id'][D['s'][choose(i)[1]]],
          layer_a=Z[u],layer_b=Z[v],direct_um=main['distance_um'],center_gap=main['gap_deg'],
          connected=main['connected'],short=main['local'],strict=int(bool(strict[j])),
          profile_strict=allpaths['profile100'][j]['local'],alternate_steps=' '.join(str(t) for t in strict[j]),
          **{name:int(bool(a[j])) for name,a in tests.items()})
        rec['shift_passes']=sum(rec[k] for k in tests)
        rec['shape_checks']=int(min(ablate(i)['core_delta'],ablate(i)['neighborhood_delta'])>0)
        matched.append(rec)
        for name,route in [('baseline',list(map(int,main['path'].split()))),('strict',strict[j]),('relaxed',list(map(int,allpaths['face175'][j]['path'].split())))]:
            for k,h in enumerate(route):
                detail.append(dict(event=i,route=name,step=k,node=h,X=X[h],Y=Y[h],layer=Z[h],samz=z[Z[h]],phi=C[h,0],mu=C[h,1],support=nodes['support'][h],jump=0 if not k else dist(C[h],C[route[k-1]])))
        if rec['short'] or i==1388:print(i,rec['column'],rec['row'],rec['strict'],rec['profile_strict'],rec['shift_passes'],rec['shape_checks'])
    tab('pairs.csv',matched);tab('steps.csv',detail)
    with h5py.File(work/'components.h5','x') as f:
        save(f,'xyz_um',coords);save(f,'eligible',ok)
        for deg in [.10,.15]:
            mat=graph(e,deg);_,cc=connected_components(mat)
            cc[~ok]=-1
            save(f,'label'+str(int(100*deg)),cc)
            pack(f,'adjacency'+str(int(100*deg)),mat)
if __name__=='__main__':main()
