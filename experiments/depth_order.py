"""4B depth ordering within one measured sheet and its loss in projection."""
import argparse
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0,str(Path(__file__).resolve().parent))
from build_populations import ROOT,DATA,RUN4A,verify,identity,digest,save,table,store,records,read
from s05_ray_context import PCT,COORDS,FIT,PITCH,pull,sample,transform

LAYER = 45
COLUMN = 145
DEST = 163
ROW = 56


def intervals(mask):
    """Half-open runs, preserving intervening gaps."""
    return np.flatnonzero(np.diff(np.r_[False,mask,False].astype(int))).reshape(-1,2)


def counts(mask):
    return ((mask[:,1:] & ~mask[:,:-1]).sum(1)+mask[:,0]).astype(int)


def dice(a,b):
    return 2*np.sum(a&b)/max(1,a.sum()+b.sum())


def layer_section(h,info,fit,tomo,g,out):
    row,col = np.indices((201,501))
    points = np.stack([(col.ravel()+199-1.5)/4,(row.ravel()+549-1.5)/4],1)
    section = sample(tomo,pull(info,fit,points,np.full(len(points),LAYER),"C")).reshape(row.shape)
    peaks = h["peaks"][:]
    sites = h["sites"][:]
    groups = h["base"][:]
    use = (groups>=0)&(sites[:,2]==LAYER)
    mass = np.zeros((256,256))
    np.add.at(mass,(sites[use,0],sites[use,1]),peaks["assigned_counts"][use])
    cols,rows = np.mgrid[50:175,137:187]
    xy = np.stack([cols.ravel(),rows.ravel()],1)
    zs = np.full(len(xy),LAYER)
    rates = mass[cols,rows]
    valid = rates>0
    all_stats = []
    for name in ("C","wider","A"):
        coords = pull(info,fit,xy,zs,name)
        values = sample(tomo,coords).reshape(rows.shape)
        g[name] = values
        pitch = PITCH*np.linalg.norm(coords[1]-coords[0])
        for upper in (40,42,44):
            inside = (values>17.25)&(values<upper)
            total = inside.sum(1)
            active = (total>0)|(valid.sum(1)>0)
            central = (total>0)&(valid.sum(1)>0)
            # Compare against shifts at identical interior columns.
            near = valid[8:-8]
            all_stats.append(dict(model=name,cut=upper,pitch=pitch,n=int(active.sum()),
                  length_rho=spearmanr(valid.sum(1)[central],total[central]).statistic,
                  paired=int(central.sum()),dice=dice(near,inside[8:-8]),
                  left=dice(near,inside[:-16]),right=dice(near,inside[16:]),
                  hit=(valid&inside).sum()/valid.sum(),intersect=int((valid&inside).sum()),
                  run_rho=spearmanr(counts(valid)[central],counts(inside)[central]).statistic))
    table(out/"sheet-check.csv",all_stats)
    xidx = COLUMN-50
    # Fine PCT depth trace in native crop rows, with registered path distance.
    line = np.arange(201)
    xy = np.stack([np.full(201,COLUMN),(line+549-1.5)/4],1)
    layer = np.full(201,LAYER)
    coords = pull(info,fit,xy,layer,"C")
    depth = (line-100)*info["dy"]
    along = (line-100)*PITCH*np.linalg.norm(coords[1]-coords[0])
    projected = transform(xy,info["d"][LAYER],info["tf"]["registered"])
    trace = sample(tomo,coords)
    records1 = []
    for lo,hi in intervals((trace>17.25)&(trace<42)):
        records1.append(dict(start=lo,stop=hi,length=(hi-lo)*(along[1]-along[0]),
                             lo_um=along[lo],hi_um=along[hi-1]))
    table(out/"pct-runs.csv",records1)
    idx = np.flatnonzero(use&(sites[:,0]==COLUMN)&(sites[:,1]>=137)&(sites[:,1]<187))
    r = sites[idx,1]
    center = 4*r+1.5-549
    proj = transform(sites[idx,:2],info["d"][LAYER],info["tf"]["registered"])
    table(out/"sheet-peaks.csv",[dict(index=i,id=peaks["id"][i],population=groups[i],
           row=r[j],depth=(center[j]-100)*info["dy"],projected_row=proj[j,1],
           projected_col=proj[j,0],phi=peaks["center_deg"][i,0],mu=peaks["center_deg"][i,1],
           counts=peaks["assigned_counts"][i],pct=g["C"][xidx,r[j]-137]) for j,i in enumerate(idx)])
    store(g,image=section,signal=rates,depth=depth,along=along,trace=trace,projected=projected,
          column=COLUMN,layer=LAYER,dy=info["dy"],dx=info["dx"])


def superposition(h,out):
    with h5py.File(DATA/"tf57_slices/peaks.h5") as f,h5py.File(DATA/"tf57_slices/slices.h5") as s:
        pix = s["pixel_id"][:].ravel()
        z = f["layer_peaks"][:]
        obs = f["projection_peaks"][:]
        ft = f["footprints"][:]
        links = f["overlap"][:]
        dest = pix[ft["position"]]
        pick = dest==256*ROW+DEST
        layer = z["layer"][ft["layer_peak"]]
        rates = np.bincount(layer[pick],ft["rate"][pick],minlength=48)
        table(out/"ray-sheets.csv",[dict(layer=i,rate=v,share=v/rates.sum()) for i,v in enumerate(rates)])
        projected = []
        for i in np.flatnonzero(obs["pixel"]==256*ROW+DEST):
            sel = links["projection_peak"]==i
            indices = links["footprint"][sel]
            local = np.bincount(layer[indices],links["overlap_rate"][sel],minlength=48)
            projected.append(dict(id=obs["id"][i],label=obs["local_id"][i],
               phi=obs["center_deg"][i,0],mu=obs["center_deg"][i,1],support=obs["support"][i],
               edge=obs["edge"][i],**{f"L{k}":v for k,v in enumerate(local)}))
        table(out/"ray-peaks.csv",projected)
        # Preserve actual angular maps at the example and sheet-specific contributions.
        from dfxmproj2layer.secondary_support import read_csr
        pos = np.flatnonzero(pix==256*ROW+DEST).item()
        maps = read_csr(s["layer_angular"])[np.arange(48)*len(pix)+pos].toarray()
        np.testing.assert_allclose(maps.sum(1),rates,atol=1e-4,rtol=3e-5)
        store(h,grid=s["phi_mu"][:],measured=read_csr(s["measured"])[pos].toarray()[0],
              predicted=maps,rate=rates,column=DEST,row=ROW)


def chords(p,info,fit,tomo,g,out):
    idx = np.arange(48)
    d = np.array(info["d"])
    par = info["tf"]["registered"]
    # At this fit skew is zero, so the crop intercepts are common to every column.
    assert par[6:]==[0.,0.]
    ray = transform(np.array([125,100]),d,par,True)
    bounds = np.interp([0,200],4*ray[:,1]+1.5-549,idx)
    layer = np.linspace(*bounds,601)
    columns = np.arange(2,254)
    x,z = np.meshgrid(columns,layer,indexing="ij")
    points = np.stack([x.ravel(),np.full(x.size,100)],1)
    xy = transform(points,np.interp(z.ravel(),idx,d),par,True)
    np.testing.assert_allclose(transform(xy,np.interp(z.ravel(),idx,d),par),points,atol=1e-10,rtol=0)
    output = [dict(column=j) for j in columns]
    store(g,layer=layer,columns=columns)
    for name in ("C","wider"):
        coords = pull(info,fit,xy,z.ravel(),name)
        value = sample(tomo,coords).reshape(x.shape)
        length = PITCH*np.linalg.norm(np.diff(coords.reshape(*x.shape,3),axis=1),axis=2)
        mid = (value[:,1:]+value[:,:-1])/2
        store(g,**{name:value,name+"_step":length})
        for j,r in enumerate(output):
            runs = [(a,b) for a,b in intervals(mid[j]>17.25) if length[j,a:b].sum()>=4]
            if runs:
                a,b = runs[0][0],runs[-1][1]
                span = length[j,a:b].sum()
            else:
                span = 0.
            r[name+"_span"] = span
            r[name+"_coverage"] = np.isfinite(value[j]).mean()
            for cut in (40,42,44):
                sel = (mid[j]>17.25)&(mid[j]<cut)
                r[name+str(cut)] = length[j,sel].sum()
                r[name+str(cut)+"_runs"] = len(intervals(sel))
    for method in ("native","split"):
        a = p[method]
        bins = a["sites"][:][(a["base"][:]>=0)&(a["sites"][:,1]==100),0]
        for r in output:
            r[method] = int((bins==r["column"]).sum())
    table(out/"edge.csv",output)


def run(out):
    if out.parent!=ROOT/"results":
        raise ValueError("Local results only")
    for key in ("layers","projection","matches"):
        verify(out,key)
    parent = verify(RUN4A,"context")
    assert parent["fit"]==digest(FIT) and parent["geometry"]==digest(COORDS)
    import hashlib
    info,fit = read(COORDS),read(FIT)
    tomo = np.load(PCT/"v1/tomo3.npy",mmap_mode="r")
    sha = hashlib.sha256()
    for i in range(0,tomo.shape[2],16):
        sha.update(tomo[:,:,i:i+16].tobytes(order="F"))
    assert sha.hexdigest()==parent["tomo"]
    with h5py.File(out/"layers.h5") as l,h5py.File(out/"projection.h5") as p,h5py.File(out/"depth.h5","x") as h:
        layer_section(l,info,fit,tomo,h.create_group("sheet"),out)
        superposition(h.create_group("ray"),out)
        chords(p,info,fit,tomo,h.create_group("edge"),out)
    files = ("sheet-check.csv","sheet-peaks.csv","pct-runs.csv","ray-sheets.csv","ray-peaks.csv","edge.csv","depth.h5")
    save(out/"depth.json",dict(**identity(),parent=digest(out/"matches.json"),tomo=parent["tomo"],
         fit=digest(FIT),code=digest(Path(__file__).resolve()),outputs={k:digest(out/k) for k in files}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run(parser.parse_args().run.resolve(strict=True))
