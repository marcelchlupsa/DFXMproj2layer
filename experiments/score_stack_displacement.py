"""Score frozen Stage 2D coordinate shifts on the original angular and section splits."""
from pathlib import Path
import sys
import argparse
import numpy as np
from scipy import sparse
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import minimize
import h5py

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from stack_displacement import (RUN,PARENT,TF,LEG,N,read,save,table,digest,grid,
                                ANCHOR,internal,reslice,physical)


def transfer(source,dest):
    """Interpolate on the saved common grid only, clamping sub-millidegree endpoints."""
    p,m = source
    axis = np.median(p,axis=1)
    phi,mu = dest
    u = np.interp(phi,axis,np.arange(len(axis)))
    i = np.minimum(u.astype(int),len(axis)-2)
    link = []
    for r,w in [(i,1-u+i),(i+1,u-i)]:
        v = np.array([np.interp(x,m[y],np.arange(m.shape[1])) for x,y in zip(mu,r)])
        j = np.minimum(v.astype(int),m.shape[1]-2)
        link.extend([(r*40+j,w*(1-v+j)),(r*40+j+1,w*(v-j))])
    mat = sparse.csr_matrix((np.concatenate([v for _,v in link]).astype('f'),
          (np.tile(np.arange(len(i)),4),np.concatenate([k for k,_ in link]))),shape=(len(i),m.size))
    np.testing.assert_allclose(mat@source.reshape(2,-1).T,dest.T,atol=.00101,rtol=0)
    return mat


def masked(path):
    s = sparse.load_npz(path).tocoo()
    y,x = np.divmod(s.col,256)
    use = (x>1)&(x<254)&(y>1)&(y<254)
    return sparse.csr_matrix((s.data[use],(s.row[use],s.col[use])),shape=s.shape)


def angular(out,h,shifts):
    import csv
    with (out/"motors.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    with h5py.File(TF/"full/comparison.h5") as f:
        test = f["test"][:].ravel().astype(bool)
        train = f["train"][:].ravel().astype(bool)
        dest = f["phi_mu"][:].reshape(2,-1)[:,test]
    assert train.sum()==1091 and test.sum()==352 and not np.any(train&test)
    obs = masked(LEG/"tf57/scan08.npz")[test].tocsr()
    layers = []
    with np.load(TF/"motors.npz") as m:
        for i,r in enumerate(rows[:-1]):
            layer = masked(TF/f"layers/L{i:02d}.npz")
            t = (transfer(m[r["folder"]],dest)@layer).tocoo()
            t.eliminate_zeros()
            layers.append((t.row,t.col%256,t.col//256,t.data*np.gradient(h["z"])[i]/float(r["exposure_s"])))
    use = N[N%4!=1]
    axis = np.arange(-140,141)
    maps = [RectBivariateSpline(axis,axis,np.load(TF/f"correlation/{i:02d}.npy")[0]) for i in use]
    geom,reg = (np.array(h["tf"][k]) for k in ("geometry","registered"))
    results = {}
    for name,s in shifts.items():
        motion = np.outer(h["d"],geom[4:6])+s/h["pitch"]*geom[2:4]
        def loss(center):
            return -1000*np.mean([sp.ev(y,x) for sp,(x,y) in zip(maps,motion[use]+center-127.5)])
        opts = [minimize(loss,g[:2],method="Nelder-Mead",options={"xatol":1e-5}) for g in (geom,reg)]
        center = min(opts,key=lambda r:r.fun).x
        # Exact anchor replays for the two archived geometries.
        if name=="A":
            center = geom[:2]
        if name=="C":
            center = reg[:2]+reg[4:6]*np.mean(h["d"])-geom[4:6]*np.mean(h["d"])
        pred = sparse.csr_matrix(obs.shape)
        for (r,x,y,w),offset in zip(layers,motion+center):
            xx,yy = (x-127.5)*geom[2]+offset[0],(y-127.5)*geom[3]+offset[1]
            j,i = np.floor(xx).astype(int),np.floor(yy).astype(int)
            for a in (j,j+1):
                for b in (i,i+1):
                    good = (a>=0)&(a<256)&(b>=0)&(b<256)
                    values = w*(1-abs(xx-a))*(1-abs(yy-b))
                    pred += sparse.csr_matrix((values[good],(r[good],(256*b+a)[good])),shape=obs.shape)
        den = np.sqrt(obs.multiply(obs).sum(0).A1.astype(float)*pred.multiply(pred).sum(0).A1)
        local = obs.multiply(pred).sum(0).A1/np.maximum(den,1e-18)
        score = np.average(local,weights=obs.sum(0).A1)
        results[name] = dict(center=center,train_score=-loss(center)/1000,local=score,
                             joint=obs.multiply(pred).sum()/np.sqrt(obs.multiply(obs).sum()*pred.multiply(pred).sum()))
    old = read(TF/"full/metrics.json")
    for k,g in [("A","geometry"),("C","registered")]:
        np.testing.assert_allclose(results[k]["local"],old[g]["test"]["local_angular_cosine"],atol=2e-6,rtol=0)
    save(out/"angular.json",results)


def compare(out,h,shifts,fits):
    dx,dy = h["dx"],h["dy"]
    z = np.array(h["z"])
    train = np.array(h["train"])-1
    with h5py.File(RUN/"contrast.h5") as f:
        log,core = f["log_zsum"][:],f["core"][:].astype(bool)
        variants = {"wider":f["wider"][:],"legacy":f["rigid"][:]}
    tomo = np.load(PARENT/"tomo3.npy",mmap_mode="r")
    rows,cols = np.indices(log.shape[1:])
    xy = np.stack([(cols-250)*dx,(rows-100)*dy],-1)
    with np.load(PARENT/"points.npz") as f:
        left,right = f["left"],f["right"]
    idx = grid(left,True)[:,2]
    errors = {}
    for name,T in fits.items():
        s = shifts[name]
        pred = np.empty_like(log)
        for i in N:
            points = np.empty((*log.shape[1:],3))
            points[...,:2] = xy+s[i]
            points[...,2] = z[i]-z.mean()
            pred[i] = reslice(tomo,points/dx+ANCHOR,T)
        variants[name] = pred
        lp = (left-ANCHOR)*dx*h["ratio"]
        lp[:,2] = np.interp(idx,N,z-z.mean())
        lp[:,:2] += np.stack([np.interp(idx,N,a) for a in s.T],1)
        errors[name] = ((right@T[:3,:3]+T[3,:3]-ANCHOR)*dx-lp)
    save(out/"landmark_errors_um.json",errors)
    # Keep the 2C interior fixed except where a new trial lacks coverage.
    mask = core.copy()
    for arr in variants.values():
        mask &= np.isfinite(arr)
    records = []
    for name,arr in variants.items():
        for i in N:
            records.append(dict(model=name,section=i+1,coverage=np.isfinite(arr[i]).mean(),
                           core_n=mask[i].sum(),old_n=core[i].sum(),
                           internal=internal(log[i],arr[i],mask[i],[dy,dx])))
    table(out/"sections.csv",records)
    # Quantile spans and centers of visible signal, with no new phase threshold.
    centers,widths,shape = [],[],[]
    for a in log:
        pts = xy[a>0]
        lo,hi = np.percentile(pts,[1,99],axis=0)
        centers.append((hi+lo)/2)
        widths.append(hi-lo)
        shape.append(np.sqrt(np.linalg.eigvalsh(np.cov(pts.T))))
    centers = np.array(centers)
    # Adjacent internal contrast in the same corrected frame, no extrapolation.
    def filt(a):
        return gaussian_filter(a,(0,1/dy,1/dx))-gaussian_filter(a,(0,6/dy,6/dx))
    bands = filt(log)
    inner = gaussian_filter((log>0).astype(float),(0,9/dy,9/dx))>.7
    pair = {k:[] for k in shifts}
    for i in N[:-1]:
        common = inner[i].copy()
        aligned = {}
        for k,s in shifts.items():
            coord = np.array([rows,cols])+(s[i]-s[i+1])[::-1,None,None]/np.array([dy,dx])[:,None,None]
            common &= map_coordinates(inner[i+1],coord,order=0)
            aligned[k] = map_coordinates(bands[i+1],coord,order=1)
        for k,x in aligned.items():
            pair[k].append([int(common.sum()),float(np.corrcoef(bands[i][common],x[common])[0,1])])
    slopes = {k:np.polyfit(z[train],(centers+s)[train],1)[0] for k,s in shifts.items()}
    save(out/"morphology.json",dict(centers=centers,widths=widths,principal_sd=shape,
                                     train_slopes=slopes,pair=pair))
    with h5py.File(out/"diagnostics.h5","x") as f:
        f.create_dataset("common",data=mask,compression="gzip")
        for k in ["A","C","D","wider"]:
            f.create_dataset(k,data=variants[k],compression="lzf")
        f["log"] = log


def main(out):
    if out.parent!=RUN.parent or (out/"scores.json").exists():
        raise ValueError("Expected a fresh fit")
    h = read(out/"coordinates.json")
    for k,v in h["hashes"].items():
        path = HERE.parent/k
        if path.resolve()!=path or digest(path)!=v:
            raise ValueError(k)
    shifts = {k:np.array(v) for k,v in h["shifts"].items()}
    fits = {k:np.array(v) for k,v in read(out/"rigid.json")["fits"].items()}
    angular(out,h,shifts)
    print("Angular benchmarks passed",flush=True)
    compare(out,h,shifts,fits)
    files = {p.name:digest(p) for p in out.iterdir() if p.is_file()}
    save(out/"scores.json",dict(code=digest(Path(__file__)),files=files))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    main(parser.parse_args().run.resolve(strict=True))
