"""Post-freeze comparison only. D21 measured-domain screen and source sensitivity."""
import argparse
from itertools import combinations
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy import sparse
from scipy.spatial.distance import cdist

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_panel import DATA, ROOT, read, records, digest, verify, legacy, identity, table, save
from dfxmproj2layer.secondary_support import read_csr, supports_peak

PCT = ROOT/"results/pct_registration"
COORDS = PCT/"stack-v1/coordinates.json"
FIT = PCT/"stack-noshear-v1/fit.json"
SHIFTS = np.array([[0.,0.],[.5,0.],[-.5,0.],[0.,.5],[0.,-.5]])


def transform(xy, d, params, inverse=False):
    cx,cy,sx,sy,dx,dy,tilt,skew = params
    mat = np.array([[sx,skew],[tilt,sy]])
    offset = np.array([cx,cy])+np.asarray(d)[...,None]*[dx,dy]
    if inverse:
        return (xy-offset) @ np.linalg.inv(mat)+127.5
    return (xy-127.5) @ mat + offset


def overlap_weights(dst, projected):
    return np.maximum(1-abs(projected[None]+SHIFTS[:,None]-dst),0).prod(2)


def cos(a,b):
    return (a @ b.T)/np.maximum(np.linalg.norm(a,axis=1)[:,None]*np.linalg.norm(b,axis=1),1e-15)


def data():
    info = read(COORDS)
    if read(FIT)["parents"][COORDS.relative_to(ROOT).as_posix()] != digest(COORDS):
        raise ValueError("Geometry changed")
    with h5py.File(DATA/"s05_raw/bin4.h5") as h:
        groups = [h[f"L{i}"] for i in range(24,37)]
        src = np.concatenate([g["peaks"][:] for g in groups])
        xy = np.vstack([np.stack([g["peaks"][:]["pixel"]%256,
                        g["peaks"][:]["pixel"]//256+g.attrs["row_start"]],1) for g in groups])
        projected = transform(xy,np.array(info["d"])[src["layer"]],info["tf"]["registered"])
        foot = sparse.vstack([read_csr(g["footprint"]) for g in groups]).tocsc()
        maps = sparse.vstack([read_csr(g["angular"]) for g in groups]).tocsr()
        valid = h["train"][:] | h["test"][:]
        np.testing.assert_allclose(h["samz_um"][:],info["z"][24:37])
        np.testing.assert_allclose((foot.T@maps-read_csr(h["prediction"])).data,0,atol=1e-7)
    return src,xy,projected,foot,maps,valid


def screen(w, a, src, domain, center):
    intensity = a[:,domain].sum(1)
    share = intensity/np.maximum(a.sum(1),1e-20)
    inside = domain[a.argmax(1)]
    delta = np.linalg.norm(src["center_deg"]-center,axis=1)
    near = (delta<=.15) & (src["support"]>=3) & ~src["edge"]
    def fraction(rate):
        layers = np.bincount(src["layer"],rate,minlength=48)
        return layers[src["layer"]]/max(layers.sum(),1e-20)
    full = fraction(w*intensity)
    close = fraction(w*intensity*near)
    return ((w*intensity>0) & supports_peak(near,inside,close,full,share))


def assign(centers, reference):
    dist = cdist(centers,reference)
    order = [0,1] if np.trace(dist)<=np.trace(dist[:,::-1]) else [1,0]
    return order,dist[np.arange(2),order]


def score(h,r,archive,expected,pair):
    uid = r["id"]
    x,y = int(r["x"]),int(r["y"])
    case = h["domain/"+uid]
    obs = h[f"observations/b4/{x}_{y}"]
    p = obs["peaks"][:]
    native = obs["assigned"][:]
    j = int(np.flatnonzero(p["id"]==int(uid)).item())
    domain = native[j]>0
    src,xy,projected,foot,maps,valid = archive
    w = overlap_weights(np.array([x,y]),projected)
    np.testing.assert_allclose(w[0],foot[:,p["pixel"][j]].toarray().ravel(),atol=1e-6,rtol=0)
    sub = w.max(0)>0
    src,xy,w,a = src[sub],xy[sub],w[:,sub],maps[sub].toarray()
    lut = {int(v):i for i,v in enumerate(src["id"])}
    native_center = p[j]["center_deg"]
    passed = screen(w[0],a,src,domain,native_center)
    if set(src[passed]["id"]) != expected.get(int(uid),set()):
        raise ValueError(f"Native D21 disagreement at {uid}")
    out = dict(id=uid,x=x,y=y,label=r["label"],state=r["state"],internal=r["internal"],
               native_sources=len(src[passed]),native_layers=" ".join(map(str,np.unique(src[passed]["layer"]))),
               source_a="",source_b="",group="",strict="",native_mean="",com_mean="",integral_mean="",
               height_mean="",fit_mean="",max_deg="",min_cos="",both_close="",both_pass="",stable="",
               same_layers="",fraction_error="",linked="",nearby_steps="",native_step="",fit_step="")
    details = []
    if "inference" not in case:
        return out,details
    g = case["inference"]
    selected = g["selected"][0]
    profiles = g["profiles"][:]
    centers = g["centers"][0,selected]
    keep = (profiles.sum(1)>0)
    profiles,centers = profiles[keep],centers[keep]
    if not len(profiles):
        return out,details
    cosines = cos(profiles[:,valid],a[:,valid])
    distance = cdist(centers,src["center_deg"])
    support = np.array([[screen(weight,a,src,domain,c) for c in centers] for weight in w])
    for k,c in enumerate(centers):
        for i in np.flatnonzero((a[:,domain].sum(1)>0) & ((distance[k]<=.3) | support[0,k])):
            details.append(dict(id=uid,component=k,source=src["id"][i],layer=src["layer"][i],
                    col=xy[i,0],row=xy[i,1],phi=src["center_deg"][i,0],mu=src["center_deg"][i,1],
                    distance=distance[k,i],cosine=cosines[k,i],weight=w[0,i],passed=support[0,k,i],
                    shifts="".join(map(str,support[:,k,i].astype(int)))))
    if not pair:
        return out,details
    ids = [int(pair[key]) for key in ("main_source","offset_source")]
    idx = np.array([lut[v] for v in ids])
    ref = src["center_deg"][idx]
    out.update(source_a=ids[0],source_b=ids[1],group="-".join(map(str,sorted(ids))),strict=pair["strict"])
    for name,center in [("native",native_center),("com",case["com"][:]),
                        ("integral",p["center_deg"][p["assigned_counts"].argmax()]),
                        ("height",p["center_deg"][p["sample_max"].argmax()])]:
        out[name+"_mean"] = np.linalg.norm(ref-center,axis=1).mean()
    eligible = (p["support"]>=3) & ~p["edge"]
    dist = cdist(p["center_deg"][eligible],ref)
    out["linked"] = any(i!=j for i in np.where(dist[:,0]<=.15)[0] for j in np.where(dist[:,1]<=.15)[0])
    if r["internal"]!="True":
        return out,details
    order,dist = assign(centers,ref)
    ii = idx[order]
    fixed = support[:,np.arange(2),ii].all(1)
    any_same = np.array([[mask[src["layer"]==src["layer"][i]].any()
                          for mask,i in zip(step,ii)] for step in support]).all(1)
    rates = a[ii][:,domain].sum(1)*w[0,ii]
    values = profiles[:,domain].sum(1)
    out.update(fit_mean=dist.mean(),max_deg=dist.max(),both_close=bool((dist<=.15).all()),
               min_cos=cosines[np.arange(2),ii].min(),both_pass=bool(fixed[0]),
               stable=int(fixed[1:].sum()),same_layers=int(any_same[1:].sum()),
               fraction_error=abs(rates[0]/rates.sum()-values[0]/values.sum()))
    return out,details


def continuity(panel,h):
    # Only adjacent independently fitted centers. Never bridge a missing decision.
    for row in panel:
        if row["internal"]!="True":
            continue
        steps = []
        def read_centers(r):
            g = h["domain/"+r["id"]+"/inference"]
            return g["centers"][0,g["selected"][0]]
        for other in panel:
            if other["internal"]!="True" or abs(row["x"]-other["x"])+abs(row["y"]-other["y"])!=1:
                continue
            _,d = assign(read_centers(row),read_centers(other))
            if d.max() <= .15:
                steps.append(d.mean())
        row["nearby_steps"] = len(steps)
        if steps:
            row["fit_step"] = np.mean(steps)


def run(out):
    if out.parent!=ROOT/"results":
        raise ValueError("Local panel required")
    for name in ("initial","development"):
        verify(out,name)
    files = [DATA/"s05_raw/bin4.h5",DATA/"s05_hidden/overlaps.csv",DATA/"s05_connect/pairs.csv"]
    parents = legacy(files)
    archive = data()
    expected = {}
    for row in records(files[1]):
        if row["match"]=="True":
            expected.setdefault(int(row["projection_id"]),set()).add(int(row["source_id"]))
    pairs = {r["projection_id"]:r for r in records(files[2])}
    outputs = {}
    for name in ("initial","development"):
        panel,links = [],[]
        with h5py.File(out/f"{name}.h5") as h:
            for r in records(out/f"{name}.csv"):
                if r["kind"]=="domain":
                    result,detail = score(h,r,archive,expected,pairs.get(r["id"]))
                    panel.append(result)
                    links.extend(detail)
            continuity(panel,h)
        for stem,rows in [(name+"-layers",panel),(name+"-links",links)]:
            table(out/(stem+".csv"),rows)
            outputs[stem+".csv"] = digest(out/(stem+".csv"))
        print(name,len(panel),len(links))
    save(out/"layers.json",dict(**identity(),parents=parents,geometry=digest(COORDS),
         code=digest(Path(__file__).resolve()),panels=[digest(out/f"{s}.json") for s in ("initial","development")],
         outputs=outputs))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run(parser.parse_args().run.resolve(strict=True))
