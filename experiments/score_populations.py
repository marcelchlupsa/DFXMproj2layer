"""4B statistics on common and added support, and diagnostic checks on frozen splits."""
import argparse
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0,str(Path(__file__).resolve().parent))
from build_populations import (ROOT,DATA,legacy,verify,identity,digest,save,table,records,read_csr,
                               moments,RULES,METHODS,reserve)
from s05_continuity import match


def layer_statistics(out,h):
    p = h["peaks"][:]
    spacing = h["samz_um"][:]
    rows = []
    for name in RULES:
        group = h[name][:]
        idx = np.flatnonzero(group>=0)
        g = group[idx]
        center = p["center_deg"][idx]
        weights = p["assigned_counts"][idx]
        avg,rms = moments(g,center,np.ones(len(g)))
        wavg,wrms = moments(g,center,weights)
        order = idx[np.argsort(g)]
        for k,part in enumerate(np.split(order,np.cumsum(np.bincount(g))[:-1])):
            xyz = p[part]
            layers = xyz["layer"]
            xy = xyz["pixel"]
            rows.append(dict(rule=name,id=k,sites=len(part),layers=len(np.unique(layers)),
              first=layers.min(),last=layers.max(),sampled_span_um=np.ptp(spacing[layers]),
              edge_section=bool(layers.min()==16 or layers.max()==47),counts=xyz["assigned_counts"].sum(),
              distinct_columns=len(np.unique(xy%256)),distinct_rows=len(np.unique(xy//256)),
              phi=avg[k,0],mu=avg[k,1],rms=rms[k],wphi=wavg[k,0],wmu=wavg[k,1],wrms=wrms[k]))
    table(out/"layer-statistics.csv",rows)


def fine_check(out,p,m):
    files = [DATA/f"s05_raw/bin{k}.h5" for k in (1,2)]
    parents = legacy(files)
    libraries = {}
    for k,path in enumerate(files,1):
        with h5py.File(path) as h:
            g = h["measurement"]
            q = g["peaks"][:]
            q = q[(q["support"]>=3)&~q["edge"]]
            x = (q["pixel"]%g.attrs["width"]+g.attrs["column_start"])//(4//k)
            y = (q["pixel"]//g.attrs["width"]+g.attrs["row_start"])//(4//k)
            libraries[k] = (q,x,y)
    s = p["split"]
    peaks = p["peaks"][:]
    rows = []
    for i in np.flatnonzero(s["branch"][:]==1):
        parent = s["parent"][i]
        x,y = s["sites"][i]
        assert s["parent"][i+1]==parent and s["branch"][i+1]==2
        centers = s["centers"][i:i+2]
        region = "reserve" if reserve(x) else "development"
        node = m["base/"+region]
        record = dict(region=region,x=x,y=y,id=peaks["id"][parent])
        for k,(q,u,v) in libraries.items():
            pool = q[(u==x)&(v==y)]
            links = match(centers,pool["center_deg"])
            record[f"fine{k}"] = len(links)
            for j in range(2):
                record[f"fine{k}_{j}"] = next((pool["id"][a] for a,(b,d) in links.items() if b==j),"")
        for j in (0,1):
            label = s["base"][i+j]
            record[f"pop{j}"] = label
            record[f"sites{j}"] = np.count_nonzero(s["base"][:]==label)
            b = node["split"]
            links = b["reference"][:][(b["observation"][:]==i+j)&b["compatible"][:]]
            record[f"layer{j}"] = " ".join(str(t) for t in node["pop"][:][links])
        rows.append(record)
    table(out/"splits.csv",rows)
    return parents


def agreement(out,p,m):
    associations = records(out/"matrix.csv")
    shared,coverage,controls = [],[],[]
    all_peaks = p["peaks"][:]
    for rule in RULES:
        for region in ("development","reserve"):
            ids = [r for r in associations if r["region"]==region and r["rule"]==rule and r["unique"]=="True"]
            pairs = {meth:{int(r["layer"]):r for r in ids if r["method"]==meth} for meth in METHODS}
            for ref in sorted(set(pairs["native"])|set(pairs["split"])):
                state = ("common" if ref in pairs["native"] and ref in pairs["split"] else
                         "added" if ref in pairs["split"] else "lost")
                for method in METHODS:
                    if ref in pairs[method]:
                        shared.append(dict(**pairs[method][ref],support=state))
            node = m[f"{rule}/{region}"]
            sets = {}
            for meth in METHODS:
                g = node[meth]
                sites = g["links_per_reference"][:]>0
                sets[meth] = sites
                ok = g["links_per_obs"][:]>0
                indices = g["obs_index"][:]
                parent = p[meth]["parent"][:][indices]
                rates = read_csr(p[meth]["profiles"])[indices].sum(1).A1
                assert len(np.unique(indices))==len(indices)
                for status,subset in [("observed",ok),("unmatched",~ok)]:
                    controls.append(dict(rule=rule,region=region,method=meth,status=status,
                        n=subset.sum(),counts=rates[subset].sum(),parents=len(np.unique(parent[subset])),
                        outside=int(np.sum(all_peaks["edge"][parent[subset]]))))
            a,b = sets["native"],sets["split"]
            coverage.append(dict(rule=rule,region=region,common=(a&b).sum(),added=(b&~a).sum(),
                                 lost=(a&~b).sum(),neither=(~a&~b).sum()))
    table(out/"paired.csv",shared)
    table(out/"site-support.csv",coverage)
    table(out/"unmatched.csv",controls)


def edge_test(out):
    rows = records(out/"edge.csv")
    def field(k):
        return np.array([float(r[k]) for r in rows])
    result = []
    for model in ("C","wider"):
        selected = (field(model+"_span")>0)&(field(model+"_coverage")==1)
        for key in ("_span","40","42","44","42_runs"):
            x = field(model+key)[selected]
            low,high = np.percentile(x,[25,75])
            for method in ("native","split"):
                y = field(method)[selected]
                result.append(dict(model=model,key=key,method=method,n=len(x),q25=low,q75=high,
                    low_median=np.median(y[x<=low]),high_median=np.median(y[x>=high]),
                    rho=spearmanr(x,y).statistic))
    table(out/"edge-test.csv",result)


def run(out):
    if out.parent!=ROOT/"results":
        raise ValueError("Local results only")
    for key in ("layers","projection","matches","depth"):
        verify(out,key)
    with h5py.File(out/"layers.h5") as h:
        layer_statistics(out,h)
    with h5py.File(out/"projection.h5") as p,h5py.File(out/"matches.h5") as m:
        parents = fine_check(out,p,m)
        agreement(out,p,m)
    edge_test(out)
    files = ("layer-statistics","splits","paired","site-support","unmatched","edge-test")
    save(out/"score.json",dict(**identity(),parents=parents,code=digest(Path(__file__).resolve()),
         inputs={k:digest(out/(k+".json")) for k in ("projection","layers","matches","depth")},
         outputs={k+".csv":digest(out/(k+".csv")) for k in files}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run(parser.parse_args().run.resolve(strict=True))
