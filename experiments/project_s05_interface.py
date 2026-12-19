"""Stages 3B.1 and 3B.2 only. Uniform slab, continuous parallel-ray projection."""
import argparse
import json
import sys
from datetime import datetime,timezone
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_mixture import ROOT, digest, domains, local_max_label, moments, normalize, winner, W
from dfxmproj2layer.interface import chords,project


def evaluate(images,grid,group):
    # Label every positive cell. Keep the full domains and both ranking rules.
    labels=[]
    trace=[]
    for v in images:
        lab,ids,rows,centers=domains(v,grid,local_max_label)
        np.testing.assert_array_equal(rows.sum(0),v)
        labels.append(lab)
        record=[len(ids)]
        for scores in (rows.sum(1),rows.max(1)):
            idx=winner(scores)
            record.extend([np.nan,np.nan] if idx is None else centers[idx])
        trace.append(record)
    group.create_dataset("labels",data=np.array(labels),compression="gzip")
    group["detections"]=np.asarray(trace)
    group["detections"].attrs["columns"]="count,integral_phi,integral_mu,height_phi,height_mu"
    return np.array(trace)


def run(parent,out):
    header=parent/"summary.json"
    parent_hash=digest(header)
    meta=json.loads(header.read_text())
    if digest(parent/"profiles.npz")!=meta["outputs"]["profiles.npz"]:
        raise ValueError("Changed parent")
    x=np.arange(-15,15.25,.5)
    thickness=100.
    slopes=[.2,-.2,0.,.1,.3]
    ratios=[.5,1.,2.]
    with np.load(parent/"profiles.npz") as d:
        grid=d["phi_mu_deg"]
        common=d["common"]
        close=d["blend_templates"]
        shifted=close.copy()
        # Translate along mu by seven cells with zero padding, preserving the sampled shape.
        plane=close[1].reshape(grid.shape[1:])
        moved=np.zeros_like(plane)
        moved[:,:-7]=plane[:,7:]
        shifted[1]=moved.ravel()
        np.testing.assert_array_equal(shifted[1][shifted[1]>0],close[1][close[1]>0])
        pairs=dict(wide=normalize(np.stack([d["L29_mapped"],d["L27_mapped"]])),
                   close=close,shifted=shifted,resolved=d["resolved_templates"])
        replay=dict(close=d["blend_mixtures"],resolved=d["resolved_mixtures"])
    result=dict(schema="s05-slab-1",parent_sha256=parent_hash,versions=meta["versions"],
                created=datetime.now(timezone.utc).isoformat(),code_sha256={p.name:digest(p)
                    for p in [Path(__file__),ROOT/"src/dfxmproj2layer/interface.py",
                              ROOT/"src/dfxmproj2layer/mixture.py"]},
                T_um=thickness,slopes=slopes,ratios=ratios,profiles={},geometry=[])
    out.mkdir()
    with h5py.File(out/"projection.h5","x") as f:
        f.attrs.update(schema=result["schema"],T_um=thickness,x0_um=0.,parent_sha256=parent_hash,
                       signal="relative intensity, unit integrated A scattering per micrometre")
        f["phi_mu_deg"]=grid
        f["common"]=common
        f["x_um"]=x
        for name,pair in pairs.items():
            if np.any(pair[:,~common]):
                raise ValueError("Unshared angular setting")
            f[f"profiles/{name}"]=pair
            centers=moments(pair,grid)
            result["profiles"][name]=dict(gap_deg=float(np.linalg.norm(centers[1]-centers[0])),
                                          center_deg=centers.tolist(),
                                          shared_positive_cells=int(np.sum((pair>0).all(0))))
        for k,s in enumerate(slopes):
            lengths=chords(x,thickness,s)
            width=abs(s)*thickness
            frac=np.clip(.5+x/width,0,1) if s else (x>=0).astype(float)
            np.testing.assert_allclose(lengths.sum(1),thickness,atol=1e-12,rtol=0)
            np.testing.assert_allclose(lengths[:,1],frac*thickness,atol=1e-12,rtol=0)
            # Independent midpoint quadrature of the continuous indicator. No measured sheets.
            z=(np.arange(12000)+.5)*thickness/12000
            estimate=(x[:,None]>=s*(z-thickness/2)).mean(1)*thickness
            discrepancy=float(np.max(abs(lengths[:,1]-estimate)))
            if discrepancy>thickness/12000:
                raise ValueError("Chord verification failed")
            geom=f.create_group(f"g{k}")
            geom.attrs.update(slope=s,width_um=width)
            geom["chords_um"]=lengths
            result["geometry"].append(dict(slope=s,width_um=width,max_quadrature_error_um=discrepancy))
            for j,r in enumerate(ratios):
                scan=geom.create_group(f"r{j}")
                scan.attrs["ratio"]=r
                b=r*frac/(1-frac+r*frac)
                scan["fraction_b"]=b
                total=thickness*(1-frac+r*frac)
                scan["total"]=total
                for name,pair in pairs.items():
                    gr=scan.create_group(name)
                    data=project(lengths,pair,r)
                    np.testing.assert_allclose(data.sum(1),total,atol=1e-10,rtol=0)
                    com=moments(data,grid)
                    truth=np.column_stack([1-b,b])@moments(pair,grid)
                    np.testing.assert_allclose(com,truth,atol=1e-11,rtol=0)
                    gr.create_dataset("intensity",data=data,compression="gzip")
                    gr["com_phi_mu"]=com
                    if s<0:
                        np.testing.assert_allclose(data,f[f"g0/r{j}/{name}/intensity"][:],
                                                   atol=1e-11,rtol=0)
                    if k!=0:
                        continue
                    mixed=(frac>0)&(frac<1)
                    trace=evaluate(data,grid,gr)
                    if r==1 and name in replay:
                        np.testing.assert_allclose(data[10:51]/thickness,replay[name],atol=1e-12,rtol=0)
                        np.testing.assert_allclose(b[10:51],W,atol=1e-12,rtol=0)
                    detail=dict(equal_signal_x_um=width*(1/(1+r)-.5),
                                mixed_count=int(mixed.sum()),two_domains=int((mixed&(trace[:,0]==2)).sum()),
                                one_domain_x=x[mixed&(trace[:,0]==1)].tolist())
                    for label,cols in (("integral",slice(1,3)),("height",slice(3,5))):
                        a=trace[:,cols]
                        ids=np.flatnonzero(np.isfinite(a).all(axis=1))
                        steps=np.linalg.norm(np.diff(a[ids],axis=0),axis=1)
                        i=steps.argmax()
                        detail[label]=dict(step_deg=steps[i],bracket_x=x[ids[i:i+2]].tolist(),
                                           ties_x=x[~np.isfinite(a[:,0])].tolist())
                    result["profiles"][name][str(r)]=detail
    result["projection_sha256"]=digest(out/"projection.h5")
    with (out/"summary.json").open("x") as fp:
        json.dump(result,fp,indent=2,allow_nan=False)
    for name,row in result["profiles"].items():
        print(name,row["gap_deg"],row["shared_positive_cells"],
              [(row[str(r)]["two_domains"],row[str(r)]["integral"]["bracket_x"]) for r in ratios])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    parent=args.parent.resolve(strict=True)
    out=args.output.resolve()
    if out.exists() or parent.parent!=ROOT/"results/synthetic" or out.parent!=parent.parent:
        parser.error("Use a 1x1 input run and a fresh output under results/synthetic")
    run(parent,out)
