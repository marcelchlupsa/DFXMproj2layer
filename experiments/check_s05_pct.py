"""Compare internal PCT support against the frozen S05 envelope benchmark."""
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_sudoku import (RESULTS, Strip, PRIOR_LAYERS, POLICY, RULES, agreement, local,
                        checked, save, digest, identity, table, store)


def compare(out):
    base = Strip()
    base.load_reference()
    base.prepare()
    archived = RESULTS/"s05-lines-v2/sweep.h5"
    sha,meta = checked(archived)
    assert base.sources==meta["parents"]
    out.mkdir()
    runs = []
    with h5py.File(archived) as old,h5py.File(out/"paths.h5","x") as h:
        h.attrs["schema"] = "s05-pct-support-1"
        store(h,envelope=base.s.beta,edge_score=base.edge_score,gray=base.intensity,uid=base.ids,
              held=base.eval,layer_uid=base.ref["uid"])
        for level in (0.,-1.,.3,.5,.7):
            t = base.constrained(level)
            s = t.s
            g = h.create_group(str(level))
            store(g,material=s.material,skipped=s.skip,offset=s.offset,amount_length=s.lengths)
            assert np.array_equal(t.eval,base.eval)
            for k,layers in [(0,()),(5,PRIOR_LAYERS)]:
                rep,owner,cost = t.comparison(layers,8.)
                assert not np.any((owner>=0)&~s.material)
                prior = old[f"{k}/owner"][:]
                if not level:
                    np.testing.assert_array_equal(owner,prior)
                    np.testing.assert_allclose(cost,old[f"{k}/cost"][:],atol=1e-9,rtol=0)
                err,ref = t.errors(owner),base.errors(prior)
                joint = base.eval & np.isfinite(err)&np.isfinite(ref)
                gained = base.eval & (err<=.1)&(ref>.1)
                lost = base.eval & (ref<=.1)&(err>.1)
                p = t.p05(owner,cost)
                p05 = base.eval & (t.r==3147)
                row = dict(mode="envelope" if not level else "weighted" if level==-1 else f"edge-{level}",
                           sheets=len(layers),available=int(s.material.sum()),
                           assigned=rep["filled"],excluded=rep["masked_test"],
                           excluded_peaks=int(s.skip[s.ray].sum()),**rep["held"],
                           shared=int(joint.sum()),shared_base=agreement(ref,joint)["hits"],
                           shared_mode=agreement(err,joint)["hits"],gained=int(gained.sum()),lost=int(lost.sum()),
                           p05_bins=int(s.material[3147].sum()),p05_filled=p["filled"],
                           p05_hits=agreement(err,p05)["hits"])
                runs.append(row)
                store(g.create_group(str(len(layers))),owner=owner,cost=cost,held_errors=err[t.eval],
                      retained=cost<=RULES.margin+1e-9)
                print(row["mode"],len(layers),row["hits"],row["agree"],flush=True)
            del t,s
    table(out/"comparison.csv",runs)
    src = RESULTS.parent/"src/dfxmproj2layer"
    paths = [Path(__file__),Path(__file__).with_name("s05_sudoku.py"),*src.glob("sudoku*.py")]
    save(out/"paths.json",dict(**identity(),parents=base.sources,reference=sha,
         code={p.name:digest(p) for p in paths},policy=vars(POLICY),rules=vars(RULES),prior_ids=PRIOR_LAYERS,
         strength=8.,weight_floor=.1,measurements=runs,
         outputs={k:digest(out/k) for k in ("paths.h5","comparison.csv")}))


if __name__=="__main__":
    out = local(RESULTS/sys.argv[1])
    if out.parent!=RESULTS:
        raise ValueError("Use a fresh output name")
    compare(out)
