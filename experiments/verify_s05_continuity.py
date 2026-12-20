"""Check donor exclusion and recount held-neighbor coverage by bipartite matching."""
import argparse
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.spatial.distance import cdist

sys.path.insert(0, str(Path(__file__).resolve().parent))
from s05_panel import ROOT, digest, verify, records, save, identity


def check(out):
    dest = out/"continuity-v1"
    if out.parent!=ROOT/"results" or dest.resolve()!=dest:
        raise ValueError("Expected project panel")
    verify(out,"development")
    meta = verify(dest,"summary")
    assert meta["parent"] == digest(out/"development.json")
    edges = records(dest/"edges.csv")
    thresholds = [.075,.10,.125,.15]
    links = np.zeros((len(thresholds),2),int)
    offered = np.zeros(2,int)
    unique = [set(),set()]
    with h5py.File(dest/"folds.h5") as f,h5py.File(out/"development.h5") as h:
        def native(xy):
            p = h["observations/b4/%d_%d"%tuple(xy)]["peaks"][:]
            return p[(p["support"]>=3)&~p["edge"]]
        for v in edges:
            g = f[v["id"]][v["direction"]]
            xy,pt = g["xy"][:],g["held"][:]
            assert abs(xy-pt).sum()==1 and not 146<=pt[0]<=155
            for ids in g.get("donors",{}).values():
                assert not np.intersect1d(ids[:],np.r_[g["held_ids"][:],g["parent_ids"][:]]).size
            test = native(pt)
            for k,a in enumerate([native(xy)["center_deg"],g["trial_centers"][:]]):
                offered[k] += len(a)
                dist = cdist(a,test["center_deg"])
                for i,t in enumerate(thresholds):
                    match = maximum_bipartite_matching(csr_matrix(dist<t),perm_type="column")
                    count = (match>=0).sum()
                    if t==.10:
                        assert count==int(v[["native","trial"][k]])
                    links[i,k] += count
    for row in records(dest/"links.csv"):
        for k,name in enumerate(["native_index","trial_index"]):
            if int(row[name])>=0:
                unique[k].add(row["neighbor_id"])
    summary = dict(comparisons=len(edges),thresholds_deg=thresholds,methods=["native","trial"],
                   matched=links.tolist(),offered=offered.tolist(),unique=[len(v) for v in unique],
                   new_ids=len(unique[1]-unique[0]),lost_ids=len(unique[0]-unique[1]))
    print(summary)
    save(dest/"verification.json",dict(**identity(),parent=digest(dest/"summary.json"),
         code=digest(Path(__file__).resolve()),**summary))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    check(parser.parse_args().run.resolve(strict=True))
