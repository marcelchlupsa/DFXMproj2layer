"""Score the selected cylinder ray only after projection-only order sweeps."""
import json
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from sudoku_scene import Scene, RUNS, local, verify


def evaluate(scene, slack):
    scene.configure(dict(continuation="orders", drift_um=slack, cycles=24))
    s = scene.solver
    r = int(np.argmin(abs(scene.v-13.79))*len(scene.u)+np.argmin(abs(scene.u+2.76)))
    trace = []
    while not s.done:
        s.advance()
        trace.append(dict(step=len(s.history), orders=int(s.totals[r]),
                          conflicts=int(s.blocked.sum()), **s.history[-1]))
    summary = s.describe(r,scene.ids)
    # Truth is only consulted after all elimination decisions.
    ids = np.array(summary["ids"])
    distance = np.linalg.norm(scene.obs.angle[ids,None]-scene.centers,axis=2)
    assert (distance.min(1) <= .10).all()
    parent = dict(zip(ids, distance.argmin(1).tolist()))
    paths = scene.paths[r]
    truth = [int(j) for j in paths[:,0].argsort() if paths[j,1] > paths[j,0]+1e-8]
    lengths = dict(zip(parent.values(),summary["lengths"]))
    candidates = [[parent[i] for i in order] for order in summary["examples"]]
    actual = [(paths[j,1]-paths[j,0])/scene.c for j in truth]
    estimate = [lengths[j] for j in truth]
    return dict(slack_um=slack, ray=r, history=trace, truth=truth, retained=truth in candidates,
                survivors=candidates, observed_ids=summary["ids"], parents=list(parent.values()),
                true_um=actual, estimated_um=estimate, mae_um=float(np.mean(np.abs(np.subtract(actual,estimate)))),
                conflict=bool(s.blocked[r]), skipped=int(s.skip.sum()), **{"settings":scene.policy})


if __name__ == "__main__":
    sha = verify()
    scene = Scene(dict(scene="cylinder"))
    scores = [evaluate(scene,x) for x in (2,0)]
    out = local(RUNS/sys.argv[1])
    if out.parent != RUNS:
        raise ValueError("Use a fresh results/synthetic subdirectory")
    out.mkdir()
    with (out/"pixel.json").open("x") as f:
        json.dump(dict(source=sha,config=scene.cfg,scores=scores),f,indent=2)
    for q in scores:
        print(q["slack_um"], ascii(q["history"][-1]), q["retained"], q["mae_um"], q["skipped"])
        print(q["truth"],q["survivors"][:2])
        print(q["estimated_um"],[i["orders"] for i in q["history"][5::4]])
