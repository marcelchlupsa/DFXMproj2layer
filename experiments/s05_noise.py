"""Reconstruct D20 signed strips and retain projection background traces for 3C."""
import argparse
import csv
from datetime import datetime, timezone
from importlib.metadata import version
import json
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_grain_cube import ROOT, RUNS, digest

DATA = ROOT/"data/legacy-stage-0b4"


def save(path, obj):
    with path.open("x", encoding="utf-8") as fp:
        json.dump(obj, fp, indent=2, allow_nan=False, default=lambda x: np.asarray(x).tolist())


def table(path, records):
    with path.open("x", newline="", encoding="utf-8") as fp:
        writer = csv.DictWriter(fp, list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def identity():
    return dict(created=datetime.now(timezone.utc).isoformat(),
                base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                python=sys.version,packages={p:version(p) for p in ("numpy","scipy","h5py","darling-pypi","matplotlib")})


def process(raw, k):
    n,h,w = raw.shape
    signal = raw.reshape(n,h//k,k,w//k,k).mean((2,4),dtype="f")
    def sides(a):
        return np.concatenate([a[:,:,32//k:160//k],a[:,:,864//k:992//k]],axis=2)
    frame = np.median(sides(signal),axis=(1,2))
    signal -= frame[:,None,None]
    pixel = np.median(signal[::7],axis=0)
    signal -= pixel
    return signal,sides(signal),frame,pixel


def run(out):
    if out.parent!=RUNS or out.exists():
        raise ValueError("Choose a new run under results/synthetic")
    archive = ROOT/".dfxm/stage-0b4/run-v1/numerical-originals.sha256"
    expected = {k:v for v,k in (line.split(maxsplit=1) for line in archive.read_text().splitlines() if line)}
    hashes = {}
    def check(name):
        path = DATA/name
        hashes[name] = digest(path)
        if hashes[name]!=expected[name]:
            raise ValueError(name)
        return path
    baseline = {}
    for k in (1,2,4):
        with check(f"s05_raw/noise{k}.csv").open() as fp:
            for r in csv.DictReader(fp):
                baseline[int(r["layer"]),k] = float(r["noise"])
    for name in ["thresholds","noise","ranking"]:
        check(f"s05_review/{name}.csv")
    out.mkdir()
    records = []
    with h5py.File(out/"noise.h5","x") as f:
        f.attrs.update(schema="s05-background-1",units="counts per saved pixel, spatial mean")
        for layer in [-1,*range(24,37)]:
            folder = "s05_raw" if layer in (24,25,35,36) else "s05"
            with h5py.File(check(f"{folder}/raw{layer}.h5")) as src:
                if not src.attrs["complete"]:
                    raise ValueError(layer)
                raw = src["raw"][:]
                lo = int(src.attrs["lo"])
            for k in (1,2,4):
                signal,side,frame,pixel = process(raw,k)
                sigma = side.std(dtype="d")
                np.testing.assert_allclose(sigma,baseline[layer,k],rtol=0,atol=1e-10)
                g = f.create_group(f"scan{layer}/bin{k}")
                g.attrs.update(lo=lo,sigma=sigma)
                g["frame_median"] = frame
                g["pixel_median"] = pixel
                # These medians plus the immutable raw strips recover every signed cell.
                if layer==-1:
                    g.create_dataset("signed",data=signal,compression="lzf")
                    if k==4:
                        f["background"] = side.reshape(1640,-1).T.reshape(-1,41,40)
                z = side.ravel()/sigma
                r = dict(layer=layer,bin=k,sigma=sigma,n=z.size,median=np.median(side),
                         mad_sigma=1.4826*np.median(abs(side-np.median(side))),
                         min_sigma=z.min(),max_sigma=z.max(),
                         rms_without_largest=np.sqrt((np.sum(side.astype(float)**2)-float(abs(side).max())**2)/(z.size-1)))
                for cut in (3,4,6):
                    r[f"positive_{cut}"] = np.count_nonzero(side>=cut*sigma)
                    r[f"negative_{cut}"] = np.count_nonzero(side<=-cut*sigma)
                records.append(r)
                del signal,side,z
            print(layer,"verified",flush=True)
    table(out/"noise.csv",records)
    save(out/"noise.json",dict(**identity(),parents=hashes,code=digest(Path(__file__)),
         outputs={k:digest(out/k) for k in ("noise.h5","noise.csv")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run(parser.parse_args().run.resolve())
