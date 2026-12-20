"""Independent checks on frozen 4B products, including reversal of PCT cut order."""
import argparse
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

sys.path.insert(0,str(Path(__file__).resolve().parent))
from build_populations import ROOT,RULES,METHODS,verify,identity,digest,read_csr,save,table,reserve
from depth_order import dice


def check_graph(g,positions):
    e = g["edges"]
    a,b = e["left"][:],e["right"][:]
    assert np.all(abs(positions[a]-positions[b]).sum(1)==1)
    for name in RULES:
        pop = g[name][:]
        use = e[name][:]>0
        ok = g["eligible"][:]
        n = len(ok)
        graph = sparse.coo_matrix((np.ones(use.sum()),(a[use],b[use])),shape=(n,n))
        _,c = connected_components(graph,directed=False)
        assert np.all(pop[~ok]==-1) and np.all(pop[ok]>=0)
        ids = np.unique(np.stack([c[ok],pop[ok]],1),axis=0)
        assert len(ids)==len(np.unique(c[ok]))==len(np.unique(pop[ok]))
        assert len(np.unique(np.column_stack([pop[ok],positions[ok]]),axis=0))==ok.sum()
        if positions.shape[1]==2:
            assert np.all(reserve(positions[a[use],0])==reserve(positions[b[use],0]))


def run(out):
    if out.parent!=ROOT/"results":
        raise ValueError("Local results only")
    for key in ("layers","projection","matches","depth","score"):
        verify(out,key)
    with h5py.File(out/"layers.h5") as h,h5py.File(out/"projection.h5") as p:
        check_graph(h,h["sites"][:])
        for name in METHODS:
            check_graph(p[name],p[name+"/sites"][:])
        parent = p["split/parent"][:]
        native = read_csr(p["native/profiles"])
        combine = sparse.csr_matrix((np.ones(len(parent)),(parent,np.arange(len(parent)))),
                                    shape=(native.shape[0],len(parent)))
        error = abs(combine@read_csr(p["split/profiles"])-native)
        err = float(error.max())
        assert err<1e-9
        donors = 0
        target = p["peaks"][:]
        for uid,node in p["fits"].items():
            ids = np.concatenate([v[:] for v in node["donors"].values()])
            pos = np.searchsorted(target["id"],ids)
            assert np.array_equal(target["id"][pos],ids)
            pixel = target["pixel"][np.searchsorted(target["id"],int(uid))]
            assert np.all(target["pixel"][pos]!=pixel)
            assert np.all(reserve(target["pixel"][pos]%252+2)==reserve(pixel%252+2))
            donors += len(ids)
    comparison = []
    with h5py.File(out/"depth.h5") as h:
        signal = h["sheet/signal"][:]>0
        for name in ("C","wider","A"):
            intensity = h["sheet/"+name][:]
            for upper in (40,42,44):
                window = (intensity>17.25)&(intensity<upper)
                reverse = np.zeros_like(window)
                for i,r in enumerate(intensity):
                    span = np.flatnonzero(r>17.25)
                    if len(span):
                        sl = slice(span[0],span[-1]+1)
                        reverse[i,sl] = window[i,sl][::-1]
                comparison.append(dict(model=name,cut=upper,forward=dice(signal,window),
                                       reversed=dice(signal,reverse)))
    table(out/"order-check.csv",comparison)
    print("12 graphs, donor links",donors,"max cell error",err,"ordering",comparison[1])
    save(out/"verification.json",dict(**identity(),parent=digest(out/"score.json"),
         code=digest(Path(__file__).resolve()),graphs=12,max_cell_error=err,donor_links=donors,
         outputs={"order-check.csv":digest(out/"order-check.csv")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    run(parser.parse_args().run.resolve(strict=True))
