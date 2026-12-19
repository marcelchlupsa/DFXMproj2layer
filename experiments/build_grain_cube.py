"""Build an analytic first shell and its volume-filling continuation for 3B.5."""
import argparse
from datetime import datetime, timezone
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT/"results/synthetic"
SRC = ROOT/"src/dfxmproj2layer"
sys.path.insert(0,str(ROOT/"src"))
from dfxmproj2layer.grain_cube import build, contacts, raster, trace

PITCH, SIDE, STEP, BETA = 30., 100., .5, 18.01727


def digest(path):
    if path.resolve(strict=True) != path or not path.is_relative_to(ROOT):
        raise ValueError("Use a local unlinked file")
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def validate(cluster,cube):
    initial,_ = contacts(cluster)
    adj,walls = contacts(cube)
    np.testing.assert_array_equal(initial>0,adj>0)
    np.testing.assert_allclose(initial[0],adj[0],atol=1e-9,rtol=0)
    np.testing.assert_array_equal(cluster[0].vertices,cube[0].vertices)
    np.testing.assert_array_equal(np.count_nonzero(adj,axis=1),[14]+[5]*6+[7]*8)
    for axis in np.vstack([np.eye(3),-np.eye(3)]):
        area = sum(a for _,a,n in walls.values() if np.allclose(n,axis))
        np.testing.assert_allclose(area,SIDE**2,atol=1e-8,rtol=0)
    for points in walls:
        if not np.any(np.all(np.asarray(points)==SIDE/2,axis=0) |
                      np.all(np.asarray(points)==-SIDE/2,axis=0)):
            raise ValueError("Unpaired face inside cube")
    seeds = np.stack([cell.seed for cell in cube])
    for idx,(start,end) in enumerate(zip(cluster,cube)):
        if sorted(map(len,start.faces)) != [4]*6+[6]*8 or len(start.vertices)!=24:
            raise ValueError("Unexpected starting polyhedron")
        for facet in start.faces:
            poly = start.vertices[facet]
            np.testing.assert_allclose(np.linalg.norm(np.roll(poly,-1,axis=0)-poly,axis=1),
                                       PITCH/np.sqrt(8),atol=1e-9,rtol=0)
        np.testing.assert_allclose(start.volume,PITCH**3/2,atol=1e-8,rtol=0)
        # Check containment on all vertices. Convexity extends the test to the solids.
        if (start.vertices@end.equations[:,:3].T+end.equations[:,3]).max()>1e-9:
            raise ValueError("A starting cell was trimmed")
        if abs(end.vertices).max() > SIDE/2+1e-9:
            raise ValueError("Cell extends beyond cube")
        dist = np.linalg.norm(end.vertices[:,None,:]-seeds,axis=2)
        if (dist[:,idx]-dist.min(1)).max()>1e-9:
            raise ValueError("Cell crosses another site's bisector")
    total = sum(cell.volume for cell in cube)
    np.testing.assert_allclose(total,SIDE**3,atol=1e-7,rtol=0)
    return dict(total_um3=total,volume_error_um3=abs(total-SIDE**3),
                contacts=int(np.count_nonzero(adj)//2),exterior_polygons=len(walls),
                center_neighbors=np.flatnonzero(adj[0]).tolist(),
                final_faces=[len(cell.faces) for cell in cube],
                final_volumes_um3=[cell.volume for cell in cube])


def write_cells(group,cells):
    group["shared_area_um2"] = contacts(cells)[0]
    for i,cell in enumerate(cells):
        g = group.create_group(str(i))
        g.attrs["volume_um3"] = cell.volume
        g["vertices_um"] = cell.vertices
        g["planes"] = cell.equations
        g["face_offsets"] = np.cumsum([0]+list(map(len,cell.faces)))
        g["vertex_ids"] = np.concatenate(cell.faces)


def run(out):
    cluster,cube = build(PITCH,SIDE)
    record = validate(cluster,cube)
    record.update(schema="grain-cube-1",created=datetime.now(timezone.utc).isoformat(),
                  base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                  python=sys.version,versions={k:version(k) for k in ("numpy","scipy","h5py")},
                  code={p.name:digest(p) for p in [Path(__file__).resolve(),SRC/"grain_cube.py"]},
                  lattice_um=PITCH,side_um=SIDE,voxel_um=STEP,beta_deg=BETA)
    seeds = np.stack([cell.seed for cell in cube])
    x,labels = raster(seeds,SIDE,STEP)
    record["voxel_counts"] = np.bincount(labels.ravel(),minlength=15).tolist()
    record["rays"] = []
    # At v=0 these rays enter and exit through the D faces of the cube.
    for u in (0.,3.,8.):
        pieces = trace(cube,u,0,BETA)
        np.testing.assert_allclose(sum(hi-lo for _,lo,hi in pieces),
                                   SIDE/np.cos(np.deg2rad(BETA)),atol=1e-9,rtol=0)
        record["rays"].append(dict(u_um=u,v_um=0.,segments=pieces))
    out.mkdir()
    with h5py.File(out/"grains.h5","x") as f:
        f.attrs.update(schema=record["schema"],index_base=0,xyz="D,U,H",side_um=SIDE,
                       lattice_um=PITCH,voxel_um=STEP,tie="lowest seed ID",
                       interior="planes[:,:3] @ xyz + planes[:,3] <= 0")
        f["seeds_um"] = seeds
        f["centers_um"] = x
        f.create_dataset("labels",data=labels,compression="gzip").attrs["axes"] = "H,U,D"
        write_cells(f.create_group("initial"),cluster)
        write_cells(f.create_group("extended"),cube)
    record["sha256"] = digest(out/"grains.h5")
    with (out/"geometry.json").open("x") as fp:
        json.dump(record,fp,indent=2,allow_nan=False)
    print("Volume, contacts, ID counts",record["total_um3"],record["contacts"],record["voxel_counts"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    path = parser.parse_args().output.resolve()
    if path.parent!=RUNS or path.exists():
        parser.error("Use a fresh output directory under results/synthetic")
    run(path)
