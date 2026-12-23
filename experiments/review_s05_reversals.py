"""Count exact reverse pairs on archived S05 solutions and check final local support."""
from pathlib import Path
import sys
import numpy as np
import h5py

sys.path.insert(0,str(Path(__file__).resolve().parent))
from s05_sudoku import RESULTS, Strip, checked, save, local, digest, identity, table
from s05_views import Explorer, count_by_ray, reversal_counts


def local_support(s,reverse,cost):
    """Diagnostic only. No re-solving, no deletion of observations."""
    live = cost<=s.rules.margin+1e-9
    strict = live.copy()
    connected = np.zeros(s.n,bool)
    for arcs in s.arcs:
        for r,t,i,j in arcs:
            if not len(i):
                continue
            connected[t] = True
            source = live[s.offset[r]+i]
            dest = slice(s.offset[t],s.offset[t+1])
            strict[dest] &= np.bincount(j[source],minlength=dest.stop-dest.start)>0
    pair = live & live[reverse] & (s.count[s.owner]>1)
    return dict(disconnected=int(((count_by_ray(s,pair)>0)&~connected).sum()),
                both_supported=int(((count_by_ray(s,strict & strict[reverse])>0)&connected&(s.count>1)).sum()))


def review(folder):
    strip = Strip()
    strip.load_reference()
    strip.prepare()
    view = Explorer(strip)
    s = strip.s
    base = RESULTS/"s05-lines-v2"
    sha,manifest = checked(base/"sweep.h5")
    if manifest["parents"]!=strip.sources:
        raise ValueError("Archived inputs changed")
    results,trace = [],[]
    with h5py.File(base/"sweep.h5") as f:
        for k,trial in enumerate(manifest["tests"][:6]):
            costs = f[str(k)+"/cost"][:]
            mask = f[str(k)+"/retained"][:]
            np.testing.assert_array_equal(mask,costs<=s.rules.margin+1e-9)
            _,pairs,summary = reversal_counts(s,view.reverse,costs)
            # Count distinct complete sequences independently of the lookup.
            for r in s.active:
                if s.count[r]==1:
                    continue
                chosen = mask[s.offset[r]:s.offset[r+1]]
                orders = {tuple(o) for o in s.permutations(r)[chosen]}
                assert pairs[r]*2==sum(o[::-1] in orders for o in orders)
            summary.update(local_support(s,view.reverse,costs))
            ix = np.arange(s.offset[3147],s.offset[3148])
            best = ix[costs[ix].argmin()]
            results.append(dict(layers=trial["layers"],p05_best_reverse=costs[view.reverse[best]],
                                p05_pairs=pairs[3147],**summary))
            if k in (0,5):
                owner,replay = view.replay(trial["layers"],trial["strength"])
                np.testing.assert_allclose(replay,costs,rtol=0,atol=1e-9)
                np.testing.assert_array_equal(owner,f[str(k)+"/owner"][:])
                trace.extend(dict(supplied=len(trial["layers"]),**row) for row in view.log)
    folder.mkdir()
    table(folder/"passes.csv",trace)
    save(folder/"reversal.json",dict(**identity(),archive=sha,
         code=digest(Path(__file__)),views=digest(Path(__file__).with_name("s05_views.py")),
         results=results,passes=digest(folder/"passes.csv")))
    for i in (0,5):
        print(results[i])


if __name__=="__main__":
    out = local(RESULTS/sys.argv[1])
    if out.parent!=RESULTS:
        raise ValueError("Use a fresh output name")
    review(out)
