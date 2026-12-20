"""Stage 4A. Freeze limited projection-only panels before any layer scoring."""
import argparse
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from s05_noise import DATA, ROOT, RUNS, identity, digest, save, table
from build_grain_cube import SRC
from dfxmproj2layer.secondary_support import read_csr
from dfxmproj2layer.projection_panel import anchors, capture, fit, rebin, selected_profiles
from dfxmproj2layer.blind import nnls

INITIAL = [(125,100,13), (125,101,8), (121,98,10), (96,99,2), (132,100,3),
           (125,100,7), (125,100,8), (125,100,15), (125,101,3), (125,100,9), (125,100,14)]
BACKGROUND = RUNS/"3c-v1"


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def records(path):
    with path.open() as fp:
        return list(csv.DictReader(fp))


def store(g, **fields):
    for k, v in fields.items():
        a = np.asarray(v)
        g.create_dataset(k, data=a, compression="lzf" if a.size>512 else None)


def legacy(paths):
    log = ROOT/".dfxm/stage-0b4/run-v1/numerical-originals.sha256"
    expected = {k:v for v,k in (line.split(maxsplit=1) for line in log.read_text().splitlines() if line)}
    checked = {}
    for path in paths:
        key = path.relative_to(DATA).as_posix()
        checked[key] = digest(path)
        if checked[key] != expected[key]:
            raise ValueError(path)
    return checked


def verify(out, name):
    meta = read(out/f"{name}.json")
    for file, value in meta["outputs"].items():
        if digest(out/file) != value:
            raise ValueError(file)
    return meta


class Catalog:
    def __init__(self, k, noise):
        self.k = k
        self.factor = 4//k
        with h5py.File(DATA/f"s05_raw/bin{k}.h5") as f:
            g = f["measurement"]
            self.grid = f["phi_mu"][:]
            self.peaks = g["peaks"][:]
            self.native = read_csr(g["native"])
            self.train, self.test = f["train"][:], f["test"][:]
            self.sigma = g.attrs["sigma"]
            self.x0, self.y0 = g.attrs["column_start"], g.attrs["row_start"]
            self.width = g.attrs["width"]
            assert f.attrs["complete"] and g.attrs["threshold"] == 6*self.sigma
        self.xy = np.stack([self.peaks["pixel"]%self.width+self.x0,
                            self.peaks["pixel"]//self.width+self.y0], 1)
        self.bg = noise[f"scan-1/bin{k}"]
        assert self.sigma == self.bg.attrs["sigma"] and self.bg.attrs["lo"] == self.y0*k
        self.frame = self.bg["frame_median"][:]
        self.pixel = self.bg["pixel_median"][:]
        self.signed = self.bg["signed"]
        self.by_site = {}
        for i, pos in enumerate(self.xy):
            self.by_site.setdefault(tuple(pos), []).append(i)

    def observation(self, x, y):
        ids = np.array(self.by_site.get((x,y), []), int)
        signed = self.signed[:, y-self.y0, x].astype(float)
        native = self.native[ids].toarray()
        np.testing.assert_allclose(native.sum(0), np.where(signed>=6*self.sigma, signed, 0),
                                   rtol=0, atol=1e-9)
        return ids, signed, native

    def export(self, parent, x, y):
        ids, signed, native = self.observation(x,y)
        peaks = self.peaks[ids]
        node = parent.create_group(f"b{self.k}/{x}_{y}")
        node.attrs.update(x=x, y=y, sigma=self.sigma, threshold=6*self.sigma,
                          pixel_median=self.pixel[y-self.y0,x])
        store(node, peaks=peaks, signed=signed, assigned=native)
        return ids, signed, native


def fine(g, cats, x, y, design, roi, coarse, amplitude):
    """Fixed coarse hypotheses, assessed at each subsite with signed fine measurements."""
    c = cats[4]
    summaries = {}
    for k in (1, 2):
        cat = cats[k]
        pts = np.array([(x*cat.factor+i,y*cat.factor+j)
                        for j in range(cat.factor) for i in range(cat.factor)])
        signed, pixels, hits, nearby = [], [], [], []
        centers = design @ c.grid.reshape(2,-1).T
        for u,v in pts:
            ids, signal, _ = cat.observation(u,v)
            signed.append(signal)
            pixels.append(cat.pixel[v-cat.y0,u])
            p = cat.peaks[ids]
            distance = np.linalg.norm(p["center_deg"][:,None]-centers, axis=2)
            matched = ((distance < .10) & (p["support"][:,None]>=3) & ~p["edge"][:,None])
            hits.append(matched.any(0))
            nearby.extend((int(u),int(v),int(p["id"][a]),int(b)) for a,b in zip(*np.where(matched)))
        signed = np.array(signed)
        # Time-varying coarse minus fine background correction.
        offset = rebin(np.zeros_like(signed),cat.frame,np.array(pixels),c.frame,c.pixel[y-c.y0,x])
        np.testing.assert_allclose(signed.mean(0)+offset, coarse, rtol=0, atol=1e-8)
        w = nnls(signed[:,roi],design[:,roi][None])[0][:,0]
        predicted = w.mean(0) @ design + offset
        err = np.linalg.norm((predicted-coarse)[roi])/np.linalg.norm(coarse[roi])
        changed = abs(w.mean(0)-amplitude).sum()/max(amplitude.sum(),1e-12)
        store(g.create_group(f"b{k}"), xy=pts, weights=w, hits=hits, nearby=np.array(nearby,dtype="i8").reshape(-1,4),
              offset=offset, prediction=predicted, signed_mean=signed.mean(0))
        summaries.update({f"error{k}":err, f"change{k}":changed, f"hits{k}":" ".join(map(str,np.sum(hits,0)))})
    return summaries


def analyze(h, cats, xyz, exposure, restricted):
    x,y,label = xyz
    cat = cats[4]
    ids, signal, native = cat.observation(x,y)
    p = cat.peaks[ids]
    j = int(np.flatnonzero(p["local_id"]==label).item())
    target = p[j]
    uid = int(target["id"])
    grid = cat.grid.reshape(2,-1)
    center = target["center_deg"]
    roi = (np.linalg.norm(grid.T-center,axis=1)<=.36) | (native[j]>0)
    kind = "domain" if restricted else "patch"
    g = h.create_group(f"{kind}/{uid}")
    if restricted:
        roi &= (native[j]>0) | (native.sum(0)==0)
    g.attrs.update(x=x,y=y,label=label)
    def winner(field):
        top = p[p[field]==p[field].max()]
        return int(top["local_id"][0]) if len(top)==1 else -1
    com = grid @ native.sum(0)/native.sum()
    store(g, roi=roi, com=com, parent_ids=p["id"])
    rec = dict(kind=kind,x=x,y=y,label=label,id=uid,integral=winner("assigned_counts"),height=winner("sample_max"),
               support=int(target["support"]),state="unsupported",anchors=0,stable=0,gain="",model="",
               internal=False,signal_error="",center_spread="",phi_a="",mu_a="",phi_b="",mu_b="",
               rate_a="",rate_b="",error1="",change1="",hits1="",error2="",change2="",hits2="")
    groups = anchors([x,y],center,cat.peaks,cat.native,cat.xy,grid)
    if restricted:
        groups = [a for a in groups if a[1][native[j]>0].sum()>=.35]
    if not groups:
        return rec
    templates = np.array([row[1] for row in groups])
    for i, (a, _, sources) in enumerate(groups):
        store(g.create_group(f"anchors/{i}"), center=a, ids=sources)
    # Re-use the same library along an adjacent row and column. These are descriptive
    # tracks, with explicit template membership flags. Only index zero is held out.
    pts = [(x,y)]+[(x+d,y) for d in (-2,-1,1,2)]+[(x,y+d) for d in (-2,-1,1,2) if 98<=y+d<=102]
    values = np.stack([cat.observation(*point)[1] for point in pts])
    result = fit(values/cat.sigma,cat.grid,roi,templates)
    model = result["selected"][0]
    state = result["state"][0].decode()
    profiles = selected_profiles(result,0)*cat.sigma
    frac, apex = capture(profiles, native[j]>0)
    centers = result["centers"][0,model]
    fc = result["fold_centers"][0,:,model]
    weights = profiles.sum(1)
    keep = weights>0
    error = np.linalg.norm(result["residual"][0,model])*cat.sigma/np.linalg.norm(signal[roi])
    drift = np.linalg.norm(fc-centers,axis=2)
    internal = state=="pair" and (frac>=.5).all() and apex.all()
    store(g.create_group("inference"), xy=pts, profiles=profiles, capture=frac, apex=apex, **result)
    rec.update(state=state, anchors=len(groups), stable=int(result["stable"][0]), model=model,
               gain=result["gain"][0] if len(groups)>1 else "", internal=bool(internal),
               signal_error=error,center_spread=np.nanmax(drift) if np.isfinite(drift).any() else "")
    for i,code in enumerate("ab"):
        if keep[i]:
            rec.update({f"phi_{code}":centers[i,0], f"mu_{code}":centers[i,1], f"rate_{code}":weights[i]/exposure})
    if keep.any():
        design = np.zeros_like(profiles)
        design[keep] = profiles[keep]/weights[keep,None]
        rec.update(fine(g.create_group("fine"),cats,x,y,design,roi,signal,weights))
    return rec


def run(out, name):
    if out.parent != ROOT/"results":
        raise ValueError("Choose a new directory in results")
    files = [DATA/f"s05_raw/bin{k}.h5" for k in (1,2,4)]
    inventory = DATA/"tf57_match/inventory.csv"
    selection = DATA/"s05_hidden/blends.csv"
    if name == "initial":
        out.mkdir()
        cases = INITIAL
    else:
        verify(out,"initial")
        files.append(selection)
        cases = [(int(r["column"]),int(r["row"]),int(r["local_id"])) for r in records(selection)]
        assert len(cases)==len(set(cases))==37
    parents = legacy(files+[inventory,DATA/"s05/motor_points.csv"])
    info = records(inventory)[0]
    assert info["scan"]=="8.1"
    exposure = float(info["exposure_s"])
    bg = BACKGROUND/"noise.h5"
    parents["noise.h5"] = digest(bg)
    assert parents["noise.h5"] == read(BACKGROUND/"noise.json")["outputs"]["noise.h5"]
    with h5py.File(bg) as f, h5py.File(out/f"{name}.h5","x") as h:
        cats = {k:Catalog(k,f) for k in (1,2,4)}
        h.attrs.update(schema="s05-projection-1", exposure_s=exposure, scan="8.1",
                       ccmth_deg=float(info["ccmth"]), positions="zero-based column,row")
        store(h,phi_mu_deg=cats[4].grid,train=cats[4].train,test=cats[4].test)
        obs = h.create_group("observations")
        targets = set((x,y) for x,y,_ in cases)
        for k,c in cats.items():
            np.testing.assert_array_equal(c.grid,cats[4].grid)
            store(h.create_group(f"processing/b{k}"),frame_median=c.frame)
            if k==4:
                sites = {(x+i,y+j) for x,y in targets for i in range(-2,3) for j in range(-2,3)
                         if np.hypot(i,j)<=2.25 and 98<=y+j<=102}
            else:
                sites = {(x*c.factor+i,y*c.factor+j) for x,y in targets
                         for i in range(c.factor) for j in range(c.factor)}
            for x,y in sorted(sites):
                c.export(obs,x,y)
        results = [analyze(h,cats,z,exposure,limited) for z in cases for limited in (False,True)]
    table(out/f"{name}.csv",results)
    save(out/f"{name}.json",dict(**identity(),parents=parents,selection=cases,
         code={p.name:digest(p) for p in (Path(__file__).resolve(),SRC/"projection_panel.py",SRC/"blind.py")},
         outputs={k:digest(out/k) for k in (name+".csv",name+".h5")}))
    for row in results:
        print(*(row[k] for k in ("x","y","label","state","anchors","internal","gain","signal_error")))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("panel",choices=("initial","development"))
    args = parser.parse_args()
    run(args.run.resolve(),args.panel)
