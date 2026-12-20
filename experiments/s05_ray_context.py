"""Read-only post-fit PCT context at three projection sites."""
import argparse
import hashlib
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.ndimage import map_coordinates

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_s05_panel import COORDS, FIT, PCT, ROOT, digest, read, records, verify, identity, save, table, transform
from dfxmproj2layer.stack_geometry import grid

SITES = [(125,100),(125,101),(96,99)]
PITCH = .65


def pull(info, fit, xy, layer, name):
    idx = np.arange(48)
    z = np.array(info["z"])
    if name=="wider":
        points = grid(np.concatenate((xy,layer[...,None]),axis=-1))
        matrix = info["mats"]["wider"]
    else:
        shifts,tilt = fit["models"][name]
        assert tilt==0
        col,row = (4*xy+1.5).T
        native = np.stack([(col-199-250)*info["dx"], (row-549-100)*info["dy"],
                           np.interp(layer,idx,z)-z.mean()],1)
        for j in range(2):
            native[:,j] += np.interp(layer,idx,np.array(shifts)[:,j])
        points = native/info["dx"]+[251,325,261.5]
        matrix = fit["fits"][name]
    pos = np.column_stack([points,np.ones(len(points))]) @ np.linalg.inv(matrix)
    return pos[:,[1,0,2]] + [-1,-1,348]


def sample(tomo, coords):
    return map_coordinates(tomo, coords.T, output=float, order=1, cval=np.nan, prefilter=False)


def section(info,fit,tomo,x,y):
    # Ray expressed in fractional DFXM layer indices, within measured stack extent.
    heights = np.arange(48)
    d = np.array(info["d"])
    ray = transform(np.array([x,y]),d,info["tf"]["registered"],True)
    row = 4*ray[:,1]+1.5-549
    bounds = np.interp([0,200],row,heights)
    assert np.all(np.diff(row)>0) and 0<bounds[0]<bounds[1]<47
    layer = np.linspace(*bounds,601)
    xy = transform(np.array([x,y]),np.interp(layer,heights,d),info["tf"]["registered"],True)
    native_row = 4*xy[:,1]+1.5-549
    height = np.interp(layer,heights,info["z"])-np.mean(info["z"])
    cross = np.linspace(bounds[0],bounds[1],201)
    plane = transform(np.array([x,y]),np.interp(cross,heights,d),info["tf"]["registered"],True)
    points = np.stack([np.repeat(plane[:,0],201),np.tile((np.arange(201)+549-1.5)/4,201)],1)
    image = sample(tomo,pull(info,fit,points,np.repeat(cross,201),"C")).reshape(201,201)
    bundle = dict(layer=layer,xy=xy,row=native_row,height=height,image=image,cross=cross)
    stats = []
    for name in ("C","wider","A"):
        coords = pull(info,fit,xy,layer,name)
        values = sample(tomo,coords)
        length = np.linalg.norm(np.diff(coords,axis=0),axis=1)*PITCH
        s = np.r_[0,np.cumsum(length)]
        mid = (values[1:]+values[:-1])/2
        # Historical grayscale window, not a segmentation.
        stats.append(dict(x=x,y=y,model=name,length_um=s[-1],inside=np.isfinite(values).mean(),
                          **{f"window{cut}":length[(mid>17.25)&(mid<cut)].sum() for cut in (40,42,44)}))
        bundle.update({name:values,name+"_coords":coords,name+"_s":s})
    # Compare C at native grid locations against the saved 2D.2 reserved reslices below.
    return bundle,stats


def run(out):
    if out.parent!=ROOT/"results":
        raise ValueError("Expected local output")
    verify(out,"layers")
    fit,info = read(FIT),read(COORDS)
    arrays = PCT/"v1/arrays.json"
    for file in (COORDS,arrays):
        assert digest(file)==fit["parents"][file.relative_to(ROOT).as_posix()]
    tomo = np.load(PCT/"v1/tomo3.npy",mmap_mode="r")
    sha = hashlib.sha256()
    for i in range(0,tomo.shape[2],16):
        sha.update(tomo[:,:,i:i+16].tobytes(order="F"))
    assert sha.hexdigest()==read(arrays)["tomo3"]
    residuals = []
    with h5py.File(FIT.parent/"reslices.h5") as h:
        for j,section_id in enumerate(fit["reserved"]):
            rr,cc = np.mgrid[20:201:40,20:501:53]
            xy = (np.stack([cc.ravel()+199,rr.ravel()+549],1)-1.5)/4
            for name,reference in [("C","C"),("wider","wider_affine"),("A","A")]:
                coords = pull(info,fit,xy,np.full(len(xy),section_id-1),name)
                delta = sample(tomo,coords)-h[reference][j][rr,cc].ravel()
                residuals.append(np.nanmax(abs(delta)))
    print("reslice maximum error",max(residuals))
    assert max(residuals)<1e-4
    all_stats = []
    with h5py.File(out/"context.h5","x") as h:
        for x,y in SITES:
            g = h.create_group(f"{x}_{y}")
            bundle,stats = section(info,fit,tomo,x,y)
            for k,v in bundle.items():
                g[k] = v
            all_stats.extend(stats)
    table(out/"context.csv",all_stats)
    save(out/"context.json",dict(**identity(),tomo=sha.hexdigest(),fit=digest(FIT),geometry=digest(COORDS),
         code=digest(Path(__file__).resolve()),layers=digest(out/"layers.json"),max_error=max(residuals),
         outputs={k:digest(out/k) for k in ("context.csv","context.h5")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run(parser.parse_args().run.resolve(strict=True))
