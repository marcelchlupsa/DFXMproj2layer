"""4B independent projection and layer segmentation. All local IDs are catalog-specific."""
import argparse
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy import sparse

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_panel import (ROOT,SRC,DATA,BACKGROUND,Catalog,anchors,capture,fit,selected_profiles,
                       legacy,verify,records,read,read_csr,save,store,table,identity,digest)
from dfxmproj2layer.populations import candidates,segment,moments

RUN4A = ROOT/"results/s05-4a-v2"
RULES = {"base":(.10,.30),"loose":(.15,.30),"angle_only":(.10,0.)}
METHODS = ("dominant","native","split")


def pack(h,mat):
    mat = mat.tocsr()
    mat.eliminate_zeros()
    h.attrs["shape"] = mat.shape
    store(h,data=mat.data,indices=mat.indices,indptr=mat.indptr)


def reserve(x):
    return (x>=146)&(x<=155)


def catalog(g,sites,centers,profiles,eligible,**fields):
    code,edges = candidates(sites,centers,profiles,eligible)
    if sites.shape[1]==2:
        same = reserve(sites[edges["left"],0])==reserve(sites[edges["right"],0])
        edges["same_region"] = same
        edges["reciprocal"] &= same
    store(g,sites=sites,centers=centers,eligible=eligible,**fields)
    pack(g.create_group("profiles"),profiles)
    for name,(angle,cosine) in RULES.items():
        pop,status = segment(code,edges,eligible,angle,cosine)
        g[name] = pop
        edges[name] = status
        assert len(np.unique(np.c_[pop[eligible],code[eligible]],axis=0))==eligible.sum()
        print(g.name,name,"sites",eligible.sum(),"groups",pop.max()+1,"max",np.bincount(pop[eligible]).max(),flush=True)
    store(g.create_group("edges"),**edges)


def layers(out):
    source = DATA/"s05_connect/volume.h5"
    parents = legacy([source,DATA/"tf57_match/full/layers.csv"])
    with h5py.File(source) as f,h5py.File(out/"layers.h5","x") as h:
        peaks = f["peaks"][:]
        profiles = read_csr(f["angular"]).astype(float)
        np.testing.assert_allclose(profiles.sum(1).A1,peaks["assigned_counts"],atol=1e-7,rtol=0)
        sites = np.stack([peaks["pixel"]%256,peaks["pixel"]//256,peaks["layer"]],1)
        ok = (peaks["support"]>=3)&~peaks["edge"]
        h.attrs.update(schema="populations-1",parent="D23",coordinates="column,row,layer")
        store(h,samz_um=f["samz_um"][:])
        catalog(h,sites,peaks["center_deg"],profiles,ok,peaks=peaks)
    return parents


def split(h,c,ok):
    p = c.peaks
    sigma = c.sigma
    positions,centers,weights,parents,branches,rows = [],[],[],[],[],[]
    grid = c.grid.reshape(2,-1)
    signed = c.signed[:].astype(float)
    store(h,signed=signed)
    ref = {int(r["id"]):r for r in records(RUN4A/"development.csv") if r["kind"]=="domain"}
    checked = 0
    diagnostics = []
    neighbors = {}
    for i,(x,y) in enumerate(c.xy):
        support = c.native[i].toarray()[0]>0
        uid = int(p["id"][i])
        internal,state = False,"ineligible"
        if ok[i]:
            if (x,y) not in neighbors:
                nearby = (np.linalg.norm(c.xy-[x,y],axis=1)<=2.25)&(reserve(c.xy[:,0])==reserve(x))
                neighbors[x,y] = (p[nearby],c.native[nearby],c.xy[nearby])
            groups = anchors([x,y],p["center_deg"][i],*neighbors[x,y],grid)
            groups = [a for a in groups if a[1][support].sum()>=.35]
            state = "unsupported"
            if groups:
                roi = (np.linalg.norm(grid.T-p["center_deg"][i],axis=1)<=.36)|support
                site = signed[:,y-c.y0,x]
                roi &= support|(site<6*sigma)
                result = fit(site[None]/sigma,c.grid,roi,np.stack([a[1] for a in groups]))
                model = result["selected"][0]
                state = result["state"][0].decode()
                candidate = selected_profiles(result,0)*sigma
                frac,apex = capture(candidate,support)
                internal = bool(state=="pair" and (frac>=.5).all() and apex.all())
                node = h.create_group(f"fits/{uid}")
                store(node,roi=roi,capture=frac,apex=apex,**result)
                for k,(_,_,ids) in enumerate(groups):
                    node[f"donors/{k}"] = ids
            if uid in ref:
                assert (state,str(internal))==(ref[uid]["state"],ref[uid]["internal"])
                checked += 1
        diagnostics.append(dict(id=uid,x=x,y=y,local_id=p["local_id"][i],reserved=reserve(x),
                                eligible=ok[i],state=state,internal=internal))
        if internal:
            # Partition each measured sample. In uncovered tails use the integrated
            # model fraction. Keep model centers separate from assigned intensities.
            area = candidate[:,support].sum(1)
            ratio = np.broadcast_to((area/area.sum())[:,None],candidate.shape).copy()
            np.divide(candidate,candidate.sum(0),out=ratio,where=candidate.sum(0)>0)
            profiles = c.native[i].toarray()*ratio
            np.testing.assert_allclose(profiles.sum(0),c.native[i].toarray()[0],atol=1e-9,rtol=0)
            node["fallback_cells"] = np.flatnonzero(support&(candidate.sum(0)==0))
            ctr = result["centers"][0,model]
        else:
            profiles = c.native[i].toarray()
            ctr = p["center_deg"][i:i+1]
        for k,(prof,center) in enumerate(zip(profiles,ctr)):
            positions.append([x,y])
            centers.append(center)
            weights.append(prof.sum())
            rows.append(sparse.csr_matrix(prof))
            parents.append(i)
            branches.append(k+1 if internal else 0)
    assert checked==37
    table(Path(h.file.filename).parent/"decisions.csv",diagnostics)
    idx = np.array(parents)
    np.testing.assert_allclose(np.bincount(idx,weights),p["assigned_counts"],rtol=0,atol=1e-8)
    catalog(h.create_group("split"),np.array(positions),np.array(centers),sparse.vstack(rows),ok[idx],
            parent=idx,branch=branches)


def projection(out):
    parents = legacy([DATA/"s05_raw/bin4.h5",DATA/"tf57_match/inventory.csv"])
    meta = verify(RUN4A,"development")
    for path in (SRC/"projection_panel.py",SRC/"blind.py",Path(__file__).with_name("s05_panel.py").resolve()):
        assert digest(path)==meta["code"][path.name]
    parents.update(meta["code"])
    parents["noise.h5"] = digest(BACKGROUND/"noise.h5")
    assert parents["noise.h5"]==meta["parents"]["noise.h5"]
    with h5py.File(BACKGROUND/"noise.h5") as f,h5py.File(out/"projection.h5","x") as h:
        cat = Catalog(4,f)
        p = cat.peaks
        h.attrs.update(schema="populations-1",exposure=float(records(DATA/"tf57_match/inventory.csv")[0]["exposure_s"]),
                       sigma=cat.sigma,scan="8.1",coordinates="column,row")
        store(h,peaks=p,grid=cat.grid,common=cat.train|cat.test)
        ok = (p["support"]>=3)&~p["edge"]
        winner = np.zeros(len(p),bool)
        for (x,y),idx in cat.by_site.items():
            cat.observation(x,y)
            best = np.max(p["assigned_counts"][idx])
            winner[idx] = p["assigned_counts"][idx]==best
            assert winner[idx].sum()==1
        for method,mask in [("native",ok),("dominant",ok&winner)]:
            catalog(h.create_group(method),cat.xy,p["center_deg"],cat.native.astype(float),
                    mask,parent=np.arange(len(p)),branch=np.zeros(len(p),int))
        split(h,cat,ok)
    return parents


def run(out):
    if out.parent!=ROOT/"results":
        raise ValueError("Local output only")
    out.mkdir()
    for name,func in [("layers",layers),("projection",projection)]:
        parents = func(out)
        files = [name+".h5"]+(["decisions.csv"] if name=="projection" else [])
        save(out/(name+".json"),dict(**identity(),parents=parents,rules=RULES,
             code={p.name:digest(p) for p in (Path(__file__).resolve(),SRC/"populations.py")},
             outputs={k:digest(out/k) for k in files}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run(parser.parse_args().run.resolve())
