"""4A projection-only check. Omit one complete adjacent site from each target's donors."""
import argparse
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.sparse import csr_matrix
from scipy.spatial.distance import cdist

sys.path.insert(0, str(Path(__file__).resolve().parent))
from s05_panel import ROOT, SRC, digest, verify, identity, save, table, store
from dfxmproj2layer.projection_panel import anchors, fit, capture, selected_profiles

DIRECTIONS = {"left":(-1,0), "right":(1,0), "up":(0,-1), "down":(0,1)}


def match(centers, test, limit=.10):
    """One-to-one links. Maximize count first, then minimize summed distance."""
    d = cdist(centers, test)
    penalty = (min(d.shape)+1)*limit
    a,b = linear_sum_assignment(np.where(d<limit,d,penalty))
    return {int(j):(int(i),float(d[i,j])) for i,j in zip(a,b) if d[i,j]<limit}


def library(xy, held, positions, peaks, profiles, grid, center, support):
    keep = ((positions != xy).any(1) & (positions != held).any(1)
            & (np.linalg.norm(positions-xy,axis=1)<=2.25))
    groups = anchors(xy,center,peaks[keep],profiles[keep],positions[keep],grid.reshape(2,-1))
    return [g for g in groups if g[1][support].sum()>=.35]


def eligible(p):
    return (p["support"]>=3) & ~p["edge"]


def evaluate(h, dest):
    grid = h["phi_mu_deg"][:]
    sites = h["observations/b4"]
    keys = list(sites)
    peaks = np.concatenate([sites[k]["peaks"][:] for k in keys])
    profiles = np.vstack([sites[k]["assigned"][:] for k in keys])
    order = np.argsort(peaks["id"])
    peaks,profiles = peaks[order],csr_matrix(profiles[order])
    pos = np.stack([peaks["pixel"]%252+2,peaks["pixel"]//252+98],1)
    records,links = [],[]
    with h5py.File(dest/"folds.h5","x") as result:
        result.attrs.update(schema="s05-spatial-1",parent="development.h5")
        for uid,c in h["domain"].items():
            x,y = int(c.attrs["x"]),int(c.attrs["y"])
            xy = np.array([x,y])
            target = sites[f"{x}_{y}"]
            p = target["peaks"][:]
            j = np.flatnonzero(p["id"]==int(uid)).item()
            assert eligible(p)[j]
            native = p[j]["center_deg"]
            support = target["assigned"][j]>0
            signal = target["signed"][:]/target.attrs["sigma"]
            roi = c["roi"][:]
            base = c["inference"]
            original = (base["state"][0]==b"pair" and base["apex"][:].all()
                        and base["capture"][:].min()>=.5)
            for direction,offset in DIRECTIONS.items():
                held = xy+offset
                if not 98<=held[1]<=102:
                    continue
                neighbor = sites[f"{held[0]}_{held[1]}"]
                obs = neighbor["peaks"][:]
                test = obs[eligible(obs)]
                groups = library(xy,held,pos,peaks,profiles,grid,native,support)
                node = result.create_group(f"{uid}/{direction}")
                store(node, xy=xy, held=held, held_ids=obs["id"], parent_ids=p["id"])
                internal = False
                state = "unsupported"
                pair = np.empty((0,2))
                for k,(_,_,ids) in enumerate(groups):
                    assert not np.intersect1d(ids,np.r_[obs["id"],p["id"]]).size
                    node[f"donors/{k}"] = ids
                if groups:
                    model = fit(signal[None],grid,roi,np.stack([a[1] for a in groups]))
                    state = model["state"][0].decode()
                    proposed = selected_profiles(model,0)
                    frac,apex = capture(proposed,support)
                    store(node.create_group("model"), capture=frac, apex=apex, **model)
                    internal = state=="pair" and frac.min()>=.5 and apex.all()
                    if internal:
                        pair = model["centers"][0,model["selected"][0]]
                # Score after selection. The primary comparison replaces only this domain.
                other = p["center_deg"][eligible(p)&(p["id"]!=int(uid))]
                before = np.vstack([other,native])
                after = np.vstack([other,pair]) if internal else before
                centers = test["center_deg"]
                old,new = match(before,centers),match(after,centers)
                shared = old.keys() & new.keys()
                for i in sorted(old.keys() | new.keys()):
                    links.append(dict(id=uid,direction=direction,neighbor_id=test["id"][i],
                                      native_index=old.get(i,(-1,""))[0],native_deg=old.get(i,(-1,""))[1],
                                      trial_index=new.get(i,(-1,""))[0],trial_deg=new.get(i,(-1,""))[1]))
                node["native_ids"] = np.r_[p["id"][eligible(p)&(p["id"]!=int(uid))],int(uid)]
                node["trial_centers"] = after
                similar = False
                if original and internal:
                    frozen = base["centers"][0,base["selected"][0]]
                    similar = len(match(pair,frozen))==2
                records.append(dict(id=uid,x=x,y=y,direction=direction,held_x=held[0],held_y=held[1],
                       original=bool(original),state=state,internal=bool(internal),same_pair=similar,
                       eligible=len(test),native=len(old),trial=len(new),common=len(shared),
                       added=len(new)-len(shared),lost=len(old)-len(shared),
                       pair_links=sum(i>=len(other) for i,_ in new.values()) if internal else 0,
                       native_error=sum(old[i][1] for i in shared),trial_error=sum(new[i][1] for i in shared)))
    table(dest/"edges.csv",records)
    table(dest/"links.csv",links)
    return records


def run(out):
    if out.parent!=ROOT/"results":
        raise ValueError("Expected project panel")
    parent = verify(out,"development")
    for path in (Path(__file__).with_name("s05_panel.py").resolve(),SRC/"blind.py",SRC/"projection_panel.py"):
        if digest(path)!=parent["code"][path.name]:
            raise ValueError("Changed projection estimator")
    dest = out/"continuity-v1"
    dest.mkdir()
    with h5py.File(out/"development.h5") as h:
        records = evaluate(h,dest)
    summary = {k:int(sum(r[k] for r in records)) for k in
               ("original","internal","same_pair","eligible","native","trial","common","added","lost","pair_links")}
    print(len(records),summary)
    save(dest/"summary.json",dict(**identity(),schema="s05-spatial-1",summary=summary,
         code=digest(Path(__file__).resolve()),parent=digest(out/"development.json"),
         outputs={k:digest(dest/k) for k in ("folds.h5","edges.csv","links.csv")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run(parser.parse_args().run.resolve(strict=True))
