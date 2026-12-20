"""4B conditional population correspondence on the S05 strip. Never fit to layer IDs."""
import argparse
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy import sparse

sys.path.insert(0,str(Path(__file__).resolve().parent))
from build_populations import (ROOT,DATA,SRC,RULES,METHODS,reserve,verify,read,read_csr,
                               legacy,records,store,pack,identity,save,digest,table,moments)
from dfxmproj2layer.populations import group_sites,window_edges

PITCH = 1.8390474762832727


def transfer(source,grid,tol=.001):
    """Historical TF57 interpolation, with actual mu samples per phi sweep."""
    phi,mu = source
    x,y = grid.reshape(2,-1)
    rows = np.median(phi,axis=1)
    assert np.all(np.diff(rows)>0) and np.all(np.diff(mu,axis=1)>0)
    i = np.interp(x,rows,np.arange(len(rows)))
    valid = (x>=rows[0]-tol)&(x<=rows[-1]+tol)
    lo = np.minimum(i.astype(int),len(rows)-2)
    cols,weights = [],[]
    for k,w in [(lo,1-(i-lo)),(lo+1,i-lo)]:
        valid &= ((y>=mu[k,0]-tol)&(y<=mu[k,-1]+tol))|(w==0)
        j = np.zeros(len(x))
        for r in np.unique(k):
            use = k==r
            j[use] = np.interp(y[use],mu[r],np.arange(mu.shape[1]))
        first = np.minimum(j.astype(int),mu.shape[1]-2)
        for col,f in [(first,1-(j-first)),(first+1,j-first)]:
            cols.append(k*mu.shape[1]+col)
            weights.append(w*f)
    return sparse.csr_matrix((np.stack(weights)[:,valid].ravel().astype("f").astype(float),
            (np.tile(np.flatnonzero(valid),4),np.stack(cols)[:,valid].ravel())),shape=(len(x),mu.size))


def forward(out,layers,proj):
    paths = [DATA/x for x in ("tf57_slices/peaks.h5","tf57_slices/slices.h5",
                              "tf57_match/full/metrics.json","tf57_match/full/layers.csv")]
    parents = legacy(paths)
    info = records(paths[3])
    grid,mask = proj["grid"][:],proj["common"][:]
    with h5py.File(paths[0]) as f,h5py.File(paths[1]) as s:
        np.testing.assert_array_equal(s["phi_mu"][:],grid)
        np.testing.assert_array_equal(f["mask"][:],mask)
        pixels = s["pixel_id"][:].ravel()
        dest = pixels[f["footprints"][:]["position"]]
        foot = f["footprints"][:]
        source = f["layer_peaks"][:]
        native = read_csr(f["layer_assignments"])
        motors = f["layer_motors"][:]
        # Rebuild all contributions landing on the saved band, including weak sources.
        chosen = (dest//256>=98)&(dest//256<=102)
        dest,foot = dest[chosen],foot[chosen]
        truth = read_csr(s["layer_angular"])
        cols = np.flatnonzero((pixels//256>=98)&(pixels//256<=102))
        truth = truth[(np.arange(48)[:,None]*len(pixels)+cols).ravel()]
    gain = read(paths[2])["registered"]["gain"]
    z = np.array([float(v["samz_um"]) for v in info])
    parts = []
    for k in range(48):
        t = transfer(motors[k],grid)
        assert np.allclose(t[mask].sum(1).A1,1)
        term = native[source["layer"]==k] @ t.T
        parts.append(term.multiply(mask[None,:])*np.gradient(z)[k]*gain/float(info[k]["exposure_s"]))
    assert np.all(np.diff(source["layer"])>=0)
    idx = foot["layer_peak"]
    mapped = sparse.vstack(parts,format="csr")[idx].multiply(foot["spatial_weight"][:,None]).tocsr()
    mapped.eliminate_zeros()
    np.testing.assert_allclose(mapped.sum(1).A1,foot["rate"],rtol=1e-6,atol=1e-8)
    pixel = (dest//256-98)*252+dest%256-2
    key = source["layer"][idx].astype(int)*1260+pixel
    combine = sparse.csr_matrix((np.ones(len(key)),(key,np.arange(len(key)))),shape=(48*1260,len(key)))
    err = abs(combine@mapped-truth).sum()/truth.sum()
    assert err < 1e-5
    keep = (source["layer"][idx]>=16)&(foot["rate"]>0)
    ids = layers["peaks"][:]["id"]
    rows = np.searchsorted(ids,source["id"][idx[keep]])
    np.testing.assert_array_equal(ids[rows],source["id"][idx[keep]])
    np.testing.assert_allclose(layers["peaks"][:]["center_deg"][rows],source["center_deg"][idx[keep]])
    low = foot["rate"][source["layer"][idx]<16].sum()/foot["rate"].sum()
    with h5py.File(out/"forward.h5","x") as h:
        store(h,layer_index=rows,pixel=pixel[keep],spatial_weight=foot["spatial_weight"][keep])
        pack(h.create_group("profiles"),mapped[keep])
    return rows,pixel[keep],mapped[keep],dict(parents=parents,relative_l1=err,low_index_fraction=low)


def stats(pop,pixel,center,weight):
    unique,group = np.unique(pop,return_inverse=True)
    equal,rms = moments(group,center,np.ones(len(center)))
    weighted,wrms = moments(group,center,weight)
    records = {}
    for k,uid in enumerate(unique):
        sel = group==k
        y,x = np.divmod(pixel[sel],252)
        assert len(np.unique(pixel[sel]))==len(x)
        area = len(x)*PITCH**2
        records[int(uid)] = dict(n=len(x),area_um2=area,diameter_um=2*np.sqrt(area/np.pi),
           perimeter_um=window_edges(y,x)*PITCH,clipped=bool(np.isin(y,[0,4]).any() or
           np.isin(x+2,[145,146,155,156]).any()),rate=weight[sel].sum(),phi=equal[k,0],mu=equal[k,1],
           rms=rms[k],wphi=weighted[k,0],wmu=weighted[k,1],wrms=wrms[k],
           shift=np.linalg.norm(equal[k]-weighted[k]))
    return records


def links(pop,pix,ctr,prof,ref,rpix,rctr,rprof):
    # Compare each measured observation to every projected population at its site.
    order = np.argsort(rpix)
    lo = np.searchsorted(rpix[order],pix)
    n = np.searchsorted(rpix[order],pix,"right")-lo
    a = np.repeat(np.arange(len(pix)),n)
    b = order[np.repeat(lo-np.cumsum(n)+n,n)+np.arange(len(a))]
    dist = np.linalg.norm(ctr[a]-rctr[b],axis=1)
    left,right = prof[a],rprof[b]
    norm = np.sqrt(left.multiply(left).sum(1).A1*right.multiply(right).sum(1).A1)
    cosine = left.multiply(right).sum(1).A1/np.maximum(norm,1e-20)
    ok = (dist<=.15)&(cosine>=.30)
    return a,b,dist,cosine,ok


def compare(g,rule,method,region,proj,base,refdata):
    ref,rpix,rctr,rprof = refdata
    group = proj[method]
    pixel = proj["peaks"][:]["pixel"][group["parent"][:]]
    pop = group[rule][:]
    keep = (pop>=0)&(reserve(pixel%252+2)==region)
    obs = np.flatnonzero(keep)
    pix,ids,ctr = pixel[keep],pop[keep],group["centers"][:][keep]
    full = read_csr(group["profiles"])[keep]/proj.attrs["exposure"]
    prof = full.multiply(proj["common"][:]).tocsr()
    rate = full.sum(1).A1
    summary = stats(ids,pix,ctr,rate)
    a,b,dist,cosine,ok = links(ids,pix,ctr,prof,ref,rpix,rctr,rprof)
    store(g,observation=obs[a],reference=b,distance=dist,cosine=cosine,compatible=ok)
    m = np.bincount(a[ok],minlength=len(obs))
    t = np.bincount(b[ok],minlength=len(ref))
    store(g,obs_index=obs,links_per_obs=m,links_per_reference=t)
    pairs,index = np.unique(np.stack([ids[a[ok]],ref[b[ok]]],axis=1),axis=0,return_inverse=True)
    rows = []
    for k,(i,j) in enumerate(pairs):
        measured,target = summary[i],base[j]
        ni,nj = measured["n"],target["n"]
        u = np.flatnonzero(ok)[index==k]
        count = len(u)
        score = 2*count/(ni+nj)
        assert score<=1
        def delta(one,two):
            return np.hypot(measured[one]-target[one],measured[two]-target[two])
        rows.append(dict(proj=i,layer=j,n=count,dice=score,selected=count>=3 and score>=.5,
                    cosine=cosine[u].mean(),local_deg=dist[u].mean(),equal_deg=delta("phi","mu"),
                    weighted_deg=delta("wphi","wmu"),rms_error=abs(measured["rms"]-target["rms"]),
                    wrms_error=abs(measured["wrms"]-target["wrms"]),
                    size_ratio=np.sqrt(ni/nj),rate_ratio=measured["rate"]/target["rate"]))
    good = [r for r in rows if r["selected"]]
    left = [r["proj"] for r in good]
    right = [r["layer"] for r in good]
    for r in rows:
        r["unique"] = r["selected"] and left.count(r["proj"])==right.count(r["layer"])==1
    total = dict(sites=len(np.unique(pix)),observations=len(ids),unmatched=int((m==0).sum()),
                 unmatched_rate=rate[m==0].sum()/rate.sum(),multiple=int((m>1).sum()),
                 ref_sites=len(ref),ref_seen=int((t>0).sum()),ref_multiple=int((t>1).sum()),
                 populations=len(summary),ref_pops=len(base),ref_ge3=sum(v["n"]>=3 for v in base.values()),
                 ge3=sum(v["n"]>=3 for v in summary.values()),pairs=len(good),unique=sum(r["unique"] for r in good),
                 linked=len(set(left)),ref_linked=len(set(right)))
    return summary,rows,total


def run(out):
    if out.parent!=ROOT/"results":
        raise ValueError("Project output only")
    for name in ("layers","projection"):
        verify(out,name)
    summaries,matrix,totals = [],[],[]
    with h5py.File(out/"layers.h5") as l,h5py.File(out/"projection.h5") as p:
        row,pix,profiles,meta = forward(out,l,p)
        print("Full S05 closure",meta["relative_l1"],"low fraction",meta["low_index_fraction"],flush=True)
        with h5py.File(out/"matches.h5","x") as h:
            for rule in RULES:
                pop = l[rule][:][row]
                for reserved in (False,True):
                    region = "reserve" if reserved else "development"
                    prefix = dict(rule=rule,region=region)
                    keep = (pop>=0)&(reserve(pix%252+2)==reserved)
                    key,refprofiles = group_sites(pop[keep],pix[keep],profiles[keep])
                    ref,rpix = key.T
                    mass = refprofiles.sum(1).A1
                    center = refprofiles@p["grid"][:].reshape(2,-1).T/mass[:,None]
                    base = stats(ref,rpix,center,mass)
                    target = h.create_group(rule+"/"+region)
                    store(target,pop=ref,pixel=rpix,center=center)
                    pack(target.create_group("profiles"),refprofiles)
                    summaries.extend(dict(**prefix,method="layer",id=k,**v) for k,v in base.items())
                    for method in METHODS:
                        pre = dict(**prefix,method=method)
                        summary,rows,total = compare(target.create_group(method),rule,method,reserved,p,base,
                                                     (ref,rpix,center,refprofiles))
                        summaries.extend(dict(**pre,id=k,**v) for k,v in summary.items())
                        matrix.extend(dict(**pre,**r) for r in rows)
                        totals.append(dict(**pre,**total))
    for name,rows in [("statistics",summaries),("matrix",matrix),("coverage",totals)]:
        table(out/(name+".csv"),rows)
    save(out/"matches.json",dict(**identity(),**meta,code=digest(Path(__file__).resolve()),
         inputs=[digest(out/(k+".json")) for k in ("layers","projection")],
         outputs={k:digest(out/k) for k in ("forward.h5","matches.h5","statistics.csv","matrix.csv","coverage.csv")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run(parser.parse_args().run.resolve(strict=True))
