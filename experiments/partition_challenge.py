"""4C.4b. Blind angular propagation, followed by scoring on the partitioned cube."""
import argparse
from pathlib import Path
import sys
import h5py
import numpy as np
from scipy import sparse

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_inclined import (ROOT,SRC,identity,digest,read,save,store,table,pack,segment,
                          candidates,label,edge_seeds,propagate,resolve,verify)
from dfxmproj2layer.grain_cube import build,trace
from dfxmproj2layer.partition_cube import pieces,orientations,intersect,combine,components,overlap

RUNS=ROOT/"results/synthetic"
U=np.arange(-48.,49.,2.)
V=np.arange(-62.,63.,2.)
D=(np.arange(160)+.5)*.625-50
SHAPE=(len(V),len(U))
WIDTHS=(0.,10.,6.25,3.125)
STEP=(0.,.12,.40)
GAIN=35.


def inputs():
    cube=RUNS/"3b5-v1"
    geom=read(cube/"geometry.json")
    row=verify(cube,"row")
    assert row["geometry"]==digest(cube/"geometry.json")
    assert geom["code"]["grain_cube.py"]==digest(SRC/"grain_cube.py")
    assert geom["sha256"]==digest(cube/"grains.h5")
    with np.load(cube/"row.npz") as f:
        baseline=dict(f)
    noise=RUNS/"3c-v1"
    verify(noise,"noise")
    with h5py.File(noise/"noise.h5") as f:
        bg=f["background"][:].astype("d")/f["scan-1/bin4"].attrs["sigma"]
    hashes={file.name:digest(file) for file in [cube/"geometry.json",cube/"row.json",noise/"noise.json"]}
    return geom,baseline,bg,hashes


def geometry(meta,base):
    _,cells=build(meta["lattice_um"],meta["side_um"])
    beta=meta["beta_deg"]
    s,c=np.sin(np.deg2rad(beta)),np.cos(np.deg2rad(beta))
    limits=np.array([[g.vertices[:,0].min(),g.vertices[:,0].max()] for g in cells])
    v,u=np.meshgrid(V,U,indexing="ij")
    paths=np.zeros((u.size,15,2))
    for r,(x,y) in enumerate(zip(u.flat,v.flat)):
        for k,a,b in trace(cells,x,y,beta):
            paths[r,k]=[a*c-y*s,b*c-y*s]
    chord=paths[:,:,1]-paths[:,:,0]
    lower=np.maximum(-50,(-50*c-v.ravel())/s)
    upper=np.minimum(50,(50*c-v.ravel())/s)
    np.testing.assert_allclose(chord.sum(1),upper-lower,rtol=0,atol=1e-8)
    central=base["lengths_um"][np.searchsorted(base["u_um"],U)]
    np.testing.assert_allclose(chord[v.ravel()==0]/c,central,rtol=0,atol=1e-8)
    # Independent nearest-site truth for every detector/depth sample.
    h=(v.ravel()[:,None]+D*s)/c
    envelope=abs(h)<50
    dist=np.full(h.shape,np.inf)
    grain=np.full(h.shape,-1,"i4")
    for k,g in enumerate(cells):
        d0,u0,h0=g.seed
        delta=(D-d0)**2+(u.ravel()[:,None]-u0)**2+(h-h0)**2
        grain[(delta<dist)&envelope]=k
        np.minimum(dist,delta,out=dist)
    return limits,paths,c,grain,envelope


def partition(limits,paths,c,grain,envelope,width):
    parts=pieces(limits,width)
    cuts=np.bincount(parts["parent"],minlength=15)-1
    assert cuts.min()=={0.:0,10.:1,6.25:2,3.125:4}[width]
    length=intersect(paths,parts,c)
    # The estimator receives only beta support and the outside envelope.
    support=envelope.copy()
    if width:
        support &= (D%(2*width))>=width
        assert np.sum((D%(2*width))>=width)==len(D)//2
    truth=np.full(envelope.shape,-1,"i4")
    for k,(parent,_,lo,hi) in enumerate(parts):
        active=(grain==parent)&(D>=lo)&(D<hi)
        truth[active]=k
    np.testing.assert_array_equal(truth>=0,support)
    # Keep analytic slivers even if no detector ray or depth center hits one.
    sizes=np.bincount(truth[support],minlength=len(parts))
    assert not np.any((sizes>0)&(length.sum(0)==0))
    # Independent plate integral, clipped to each complete illuminated ray.
    valid=paths[:,:,1]>paths[:,:,0]
    a=np.where(valid,paths[:,:,0],np.inf).min(1)
    b=np.where(valid,paths[:,:,1],-np.inf).max(1)
    def primitive(x):
        if not width:
            return x
        return width*np.floor(x/(2*width))+np.maximum(0,x%(2*width)-width)
    np.testing.assert_allclose(length.sum(1)*c,primitive(b)-primitive(a),atol=1e-8,rtol=0)
    return parts,cuts,length,truth,support


def observe(g,signal,grid,support,envelope):
    # No parent labels, templates, material boundaries within beta or true angles.
    image=np.where(signal>=6,signal,0.)
    tags=label(image.reshape(-1,41,40)).reshape(image.shape)
    site,cell=np.nonzero(image)
    value=image[site,cell]
    keys,index=np.unique(site*1640+tags[site,cell]-1,return_inverse=True)
    r=keys//1640
    prof=sparse.csr_matrix((value,(index.ravel(),cell)),shape=(len(r),1640))
    angles=prof@grid.reshape(2,-1).T/prof.sum(1).A
    edge=np.ones((41,40),bool)
    edge[1:-1,1:-1]=False
    ok=(prof.getnnz(axis=1)>=3)&(prof[:,edge.ravel()].getnnz(axis=1)==0)
    np.testing.assert_allclose(np.bincount(r,prof.sum(1).A1,minlength=len(signal)),
                               image.sum(1),atol=1e-8,rtol=0)
    code,edges=candidates(np.c_[r%len(U),r//len(U)],angles,prof,ok)
    group,status=segment(code,edges,ok)
    linked=np.zeros(len(r),bool)
    for k in ("left","right"):
        linked[edges[k][status==1]]=True
    span,short,seed=edge_seeds(envelope,support,r,ok,linked)
    store(g,ray=r,angle=angles,eligible=ok,group=group,seed=seed,short=short)
    store(g.create_group("edges"),status=status,**edges)
    pack(g.create_group("profiles"),prof)
    results={}
    for name in ["population","direct"]:
        cost=propagate(support,r,ok,seed,edges,status,name=="direct")
        a,_=resolve(cost,r,support.shape)
        peak,z=np.nonzero(np.isfinite(cost))
        store(g.create_group(name),peak=peak,depth=z,cost=cost[peak,z])
        results[name]=a
    results["hybrid"]=combine(results["population"],results["direct"],cost,r)
    for name,a in results.items():
        mask=a>=0
        assert np.all(support[mask])
        np.testing.assert_array_equal(r[a[mask]],np.nonzero(mask)[0])
        store(g.require_group(name),assignment=a,component=components(a,group,SHAPE))
    return dict(domains=len(r),eligible=ok.sum(),seeds=seed.sum(),groups=group.max()+1)


def score(g,truth,centers,parts,length):
    angles=g["angle"][:]
    obs=g["ray"][:]
    supported=truth>=0
    nr,nz=np.nonzero(supported)
    # Exact conditional native ceiling for the .10 degree criterion.
    native=np.zeros(len(nr),bool)
    for k in range(len(parts)):
        pix=np.zeros(len(truth),bool)
        keep=g["eligible"][:]&(np.linalg.norm(angles-centers[k],axis=1)<=.10)
        pix[obs[keep]]=True
        use=truth[nr,nz]==k
        native[use]=pix[nr[use]]
    for name in ["population","direct","hybrid"]:
        node=g[name]
        a=node["assignment"][:]
        component=node["component"][:]
        selected=a>=0
        err=np.linalg.norm(angles[a[selected]]-centers[truth[selected]],axis=1)
        best,fragments,merges=overlap(truth,component,len(parts))
        # Depth faces between two sampled beta points only. Exclude alpha and abstentions.
        valid=selected[:,1:]&selected[:,:-1]
        change=truth[:,1:]!=truth[:,:-1]
        jump=component[:,1:]!=component[:,:-1]
        store(node.create_group("score"),iou=best,fragments=fragments,merges=merges)
        yield dict(method=name,beta=len(nr),native_ceiling=native.mean(),assigned=len(err),
                   unresolved=(a==-2).sum(),coverage=selected.sum()/len(nr),
                   angular_precision=(err<=.10).mean() if len(err) else "",
                   correct_fraction=(err<=.10).sum()/len(nr),
                   median_error=np.median(err) if len(err) else "",
                   partitions=len(parts),on_ray=(length.sum(0)>0).sum(),sampled=len(np.unique(truth[supported])),
                   found_iou25=(best>=.25).sum(),found_iou50=(best>=.5).sum(),
                   mean_iou=best.mean(),fragmented=(fragments>1).sum(),merged=(merges>1).sum(),
                   predicted=len(merges),true_interfaces=(change&supported[:,1:]&supported[:,:-1]).sum(),
                   scored_interfaces=(change&valid).sum(),missed_interfaces=(valid&change&~jump).sum(),
                   false_interfaces=(valid&~change&jump).sum(),
                   true_contributors=(length>1e-8).sum(1).mean())


def run(out,baseline_only):
    if out.parent!=RUNS or out.exists():
        raise ValueError("New directory under results/synthetic required")
    meta,base,noise,parents=inputs()
    limits,paths,c,grain,envelope=geometry(meta,base)
    grid=base["phi_mu_deg"]
    draws=np.random.default_rng(4404).integers(len(noise),size=len(paths))
    out.mkdir()
    rows=[]
    with h5py.File(out/"challenge.h5","x") as f:
        f.attrs.update(schema="planar-challenge-1",beta_deg=meta["beta_deg"],snr20=GAIN)
        store(f,U=U,V=V,D=D,grid=grid,envelope=envelope,noise_index=draws,limits=limits)
        for width in WIDTHS[:1] if baseline_only else WIDTHS[1:]:
            parts,cuts,length,truth,support=partition(limits,paths,c,grain,envelope,width)
            root=f.create_group(str(width))
            store(root,parts=parts,cuts=cuts,length=length,truth=truth,support=support)
            print("width",width,"cuts",cuts.min(),cuts.max(),"pieces",len(parts),flush=True)
            for step in STEP if width else [0.]:
                centers=orientations(base["centers_deg"],parts,step)
                r2=((grid[None]-centers[:,:,None,None])**2).sum(1)
                templates=np.exp(-4*np.log(2)*r2/.34**2).reshape(len(parts),-1)
                templates/=templates.sum(1,keepdims=True)
                clean=length@templates
                np.testing.assert_allclose(clean.sum(1),length.sum(1),atol=1e-9,rtol=0)
                if not width:
                    np.testing.assert_allclose(templates,base["profiles"].reshape(15,-1),atol=1e-12,rtol=0)
                    np.testing.assert_allclose(clean.reshape(*SHAPE,41,40)[len(V)//2],
                         base["intensity"][np.searchsorted(base["u_um"],U)],atol=1e-9,rtol=0)
                clean*=GAIN/(20*base["profiles"][0].max())
                trial=root.create_group(str(step))
                store(trial,centers=centers,templates=templates)
                for kind in ("clean","empirical"):
                    g=trial.create_group(kind)
                    image=clean if kind=="clean" else clean+noise[draws].reshape(clean.shape)
                    diag=observe(g,image,grid,support,envelope)
                    for stats in score(g,truth,centers,parts,length):
                        rows.append(dict(width=width,step=step,noise=kind,**diag,**stats))
                    print(step,kind,diag["seeds"],stats["coverage"],stats["angular_precision"],flush=True)
    table(out/"scores.csv",rows)
    scripts=[Path(__file__).resolve(),*(SRC/(k+".py") for k in
             ["partition_cube","grain_cube","ray_assignment","blind","populations"])]
    save(out/"challenge.json",dict(**identity(),parents=parents,baseline_only=baseline_only,
         code={p.name:digest(p) for p in scripts},
         outputs={name:digest(out/name) for name in ["challenge.h5","scores.csv"]}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    parser.add_argument("--baseline-only",action="store_true")
    args=parser.parse_args()
    run(args.out.resolve(),args.baseline_only)
