"""Replay the 16 saved pixels in S05 P05 and run three 1x1 intensity sweeps."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
from importlib.metadata import version
from datetime import datetime, timezone

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from s05_mixture import (ROOT, DATA, X, W, INPUTS, verify, digest, table, experiment,
                         layer_profile, domains, local_max_label, read_csr)
from dfxmproj2layer.secondary_support import supports_peak
from dfxmproj2layer.mixture import moments, winner

PIXELS = [(x,y) for y in range(400,404) for x in range(500,504)]
INDEX = np.array([(y-392)*1008+x-8 for x,y in PIXELS])
ONE = DATA/"s05_raw/bin1.h5"
OLD = ROOT/"results/synthetic/3a-v1"


def sources(h):
    # Keep all sources with a footprint in P05, including weak and edge cases.
    peaks, weights, rates = [], [], []
    for layer in h["layers"][:]:
        g = h[f"L{layer}"]
        w = read_csr(g["footprint"])[:,INDEX].toarray()
        mask = w.max(1)>0
        peaks.append(g["peaks"][:][mask])
        weights.append(w[mask])
        rates.append(read_csr(g["angular"])[mask].toarray())
    return np.concatenate(peaks),np.vstack(weights),np.vstack(rates)


def screen(h,base,arrays):
    g = h["measurement"]
    p = g["peaks"][:]
    native = read_csr(g["native"])
    measured = read_csr(h["measured"])[INDEX].toarray()
    pred = read_csr(h["prediction"])[INDEX].toarray()
    s,w,a = sources(h)
    np.testing.assert_allclose(w.T@a,pred,rtol=1e-7,atol=1e-10)
    phi_mu = h["phi_mu"][:]
    np.testing.assert_array_equal(phi_mu,base["phi_mu_deg"])
    common = h["train"][:] | h["test"][:]
    np.testing.assert_array_equal(common,base["common"])
    arrays.update(phi_mu_deg=phi_mu, common=common, pixels=np.array(PIXELS), rate=measured)
    valid = (s["support"]>=3)&~s["edge"]&(a.sum(1)>0)
    refs = moments(base["projection_domains_counts"],phi_mu)[[6,7]]
    near30 = np.zeros(len(s),bool)
    for k in (30,31):
        center = moments(base[f"L{k}_native_counts"].reshape(1,-1),base[f"L{k}_motors_deg"])[0]
        near30 |= (s["layer"]==k)&(np.linalg.norm(s["center_deg"]-center,axis=1)<=.15)
    records, controls, close = [],[],[]
    exposure = float(table(INPUTS[3])[0]["exposure_s"])
    for j,pixel in enumerate(INDEX):
        x,y = PIXELS[j]
        keep = p["pixel"]==pixel
        peaks = p[keep]
        rows = native[keep].toarray()
        np.testing.assert_allclose(rows.sum(0)/exposure,measured[j],rtol=1e-9)
        _,_,actual,c = domains(rows.sum(0),phi_mu,local_max_label)
        np.testing.assert_array_equal(actual,rows)
        np.testing.assert_allclose(c,peaks["center_deg"],rtol=0,atol=1e-10)
        arrays[f"measured_{x}_{y}"] = rows
        height = rows.max(1)
        integral = rows.sum(1)
        pair = [[],[]]
        for i,(m,row) in enumerate(zip(peaks,rows)):
            cells = row>0
            eligible = bool(m["support"]>=3 and not m["edge"] and common[row.argmax()]
                            and row[common].sum()>0)
            captured = a[:,cells].sum(1)
            rate = w[:,j]*captured
            np.testing.assert_allclose(rate.sum(),pred[j,cells].sum(),rtol=1e-7,atol=1e-10)
            near = valid & eligible & (np.linalg.norm(s["center_deg"]-c[i],axis=1)<=.15)
            def share(power):
                return np.bincount(s["layer"],weights=power,minlength=37)[s["layer"]]/max(power.sum(),1e-20)
            good = (rate>0)&supports_peak(near,cells[a.argmax(1)],share(rate*near),
                                         share(rate),captured/np.maximum(a.sum(1),1e-20))
            records.append(dict(x=x,y=y,id=int(m["id"]),local=int(m["local_id"]),
                                phi=c[i,0],mu=c[i,1],cells=int(cells.sum()),edge=bool(m["edge"]),
                                eligible=eligible, supported=bool(good.any()),
                                strongest_id=int(s["id"][np.argmax(rate*good)]) if good.any() else None,
                                layers=" ".join(map(str,np.unique(s["layer"][good]))),
                                sample_max=height[i],integral=integral[i],
                                tallest=bool(height[i]==height.max()),largest=bool(integral[i]==integral.max())))
            for index,k in enumerate((27,28)):
                if eligible and np.linalg.norm(c[i]-refs[index])<=.15:
                    match = good & (s["layer"]==k)
                    pool = valid & (s["layer"]==k) & (rate>0) & near
                    if pool.any():
                        best = np.argmax(rate*(match if match.any() else pool))
                        pair[index].append((i,int(best),bool(match.any()),float(rate[best])))
        for l in pair[0]:
            for r in pair[1]:
                if l[0]!=r[0]:
                    controls.append((int(l[2])+int(r[2]),min(l[3],r[3]),j,l,r))
        power = a.sum(1)*w[:,j]
        candidates = [np.flatnonzero(valid&near30&(s["layer"]==k)&(power>0)) for k in (30,31)]
        if all(len(v) for v in candidates):
            u,v = [idx[np.argmax(power[idx])] for idx in candidates]
            close.append((float(min(power[u],power[v])),j,int(u),int(v)))
    return records,controls,close,s


def write_csv(path,records):
    with path.open("x",newline="") as fp:
        writer=csv.DictWriter(fp,fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def run(out):
    hashes=verify()
    hashes["s05_raw/bin1.h5"]=digest(ONE)
    if hashes["s05_raw/bin1.h5"]!="9025295fcbeee8c622ab61740cc4a3e45bca0c5417e9875fcf454fc131dd479d":
        raise ValueError("Changed bin1")
    digest(OLD/"summary.json")
    meta=json.loads((OLD/"summary.json").read_text())
    if digest(OLD/"profiles.npz")!=meta["outputs_sha256"]["profiles.npz"]:
        raise ValueError("Changed 4x4 parent")
    arrays=dict(x_um=X,fraction_b=W)
    inventory=table(INPUTS[3])
    with h5py.File(ONE,"r") as h, np.load(OLD/"profiles.npz") as base, np.load(DATA/INPUTS[4]) as motors:
        g=h["measurement"]
        if not h.attrs["complete"] or not np.array_equal(h["layers"][:],np.arange(24,37)):
            raise ValueError("Incomplete strip")
        np.testing.assert_array_equal([g.attrs[k] for k in ("row_start","column_start","width")],[392,8,1008])
        records,controls,close,s=screen(h,base,arrays)
        hits,_,j,l,r=max(controls)
        _,jc,u,v=max(close)
        x,y=PIXELS[j]
        local=[row for row in records if (row["x"],row["y"])==(x,y)]
        wide,=[row for row in local if row["layers"]=="29"]
        ids=[(29,wide["strongest_id"],j),(27,int(s[l[1]]["id"]),j),
             (28,int(s[r[1]]["id"]),j),(30,int(s[u]["id"]),jc),(31,int(s[v]["id"]),jc)]
        if local[l[0]]["strongest_id"]!=ids[1][1]:
            raise ValueError("Wide control requires two independent matches")
        grid=arrays["phi_mu_deg"]
        sources_info=[]
        for layer,uid,index in ids:
            _,info=layer_profile(h,motors,inventory,uid,layer,arrays["common"],grid,arrays,
                                 pixel=int(INDEX[index]))
            info["detector_xy"]=PIXELS[index]
            sources_info.append(info)
        projection=arrays[f"measured_{x}_{y}"][[l[0],r[0]]]
        threshold=float(g.attrs["threshold"])
    pairs=dict(projection=projection,resolved=np.array([arrays["L27_mapped"],arrays["L28_mapped"]]),
               blend=np.array([arrays["L30_mapped"],arrays["L31_mapped"]]))
    catalog=[]
    cases={name:experiment(name,pair,grid,arrays,catalog) for name,pair in pairs.items()}
    tallest=[r for r in records if r["tallest"]]
    summary=dict(schema="s05-single-1",scan=inventory[0]["scan"],ccmth=float(inventory[0]["ccmth"]),
                 projection_cut=threshold,sources=sources_info,analogues=[local[l[0]],local[r[0]]],
                 match_count=hits,sites_with_joint_footprint=[PIXELS[z[1]] for z in close],
                 domains=len(records),support_counts=np.bincount([r["cells"] for r in records]).tolist(),
                 eligible=sum(r["eligible"] for r in records),supported=sum(r["supported"] for r in records),
                 eligible_secondary=sum(r["eligible"] and not r["tallest"] for r in records),
                 supported_secondary=sum(r["supported"] and not r["tallest"] for r in records),
                 tallest_without_integral=sum(not r["largest"] for r in tallest),
                 synthetic=cases,versions={k:version(k) for k in meta["versions"]},python=sys.version,
                 created=datetime.now(timezone.utc).isoformat(),
                 base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                 inputs=hashes,old_profiles=digest(OLD/"profiles.npz"),
                 code={str(p.relative_to(ROOT)):digest(p) for p in
                       [Path(__file__),ROOT/"experiments/s05_mixture.py",ROOT/"src/dfxmproj2layer/mixture.py",
                        ROOT/"src/dfxmproj2layer/secondary_support.py"]})
    out.mkdir()
    write_csv(out/"observations.csv",records)
    with (out/"domains.csv").open("x",newline="") as fp:
        writer=csv.writer(fp)
        writer.writerow(["case","site","x_um","fraction_b","label","phi_deg","mu_deg",
                         "integral","maximum","cells","wins_integral","wins_height"])
        writer.writerows(catalog)
    with (out/"profiles.npz").open("xb") as fp:
        np.savez_compressed(fp,**arrays)
    summary["outputs"]={k:digest(out/k) for k in ("profiles.npz","observations.csv","domains.csv")}
    with (out/"summary.json").open("x") as fp:
        json.dump(summary,fp,indent=2,allow_nan=False)
    print({k:summary[k] for k in ("domains","support_counts","eligible","supported","eligible_secondary",
                                  "supported_secondary","tallest_without_integral")})
    for name,rec in cases.items():
        print(name,{k:v for k,v in rec.items() if k!="two_domain_fractions"})
    print([(r["layer"],r["support"],r["id"]) for r in sources_info])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    out=parser.parse_args().out.resolve()
    if out.parent!=ROOT/"results/synthetic" or out.exists():
        parser.error("Choose a fresh run under results/synthetic")
    run(out)
