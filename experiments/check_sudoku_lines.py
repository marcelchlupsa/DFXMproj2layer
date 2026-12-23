"""Evaluate baseline, row inference and tuning on the archived development cylinder."""
from pathlib import Path
import sys
import json
import csv
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from sudoku_scene import Scene, local, RUNS, verify
from sudoku_tuning import tune, split_rows
from dfxmproj2layer.sudoku_quality import metrics, score_rows, unique_owner


def audit(scene, name, log):
    s = scene.solver
    owner = unique_owner(s)
    row = score_rows(owner,s.angle,scene.labels,scene.centers,scene.shape)
    _,test = split_rows(scene.shape[0])
    record = dict(name=name,step=len(s.history),full=metrics(row),withheld=metrics(row[test]),
                  row7=metrics(row[7:8]),policy=scene.policy)
    for r in [429,2521]:
        pixel = score_rows(owner[[r]],s.angle,scene.labels[[r]],scene.centers,(1,1))
        record[str(r)] = dict(**metrics(pixel),orders=s.describe(r,scene.ids))
    log.append(record)
    print(name,record["full"],record["withheld"],record["429"]["correct"],flush=True)


def run(out, centers=False):
    sha = verify()
    out.mkdir()
    log = []
    scene = Scene(dict(scene="cylinder"))
    for drift in ([] if centers else [2,0]):
        scene.configure(dict(continuation="orders",cycles=24,drift_um=drift))
        scene.solver.seek(98)
        audit(scene,"hard "+str(drift),log)
    scene.configure(dict(continuation="lines",sample_centers=centers))
    for step in (4,6,10,14):
        scene.solver.seek(step)
        audit(scene,f"line step {step}",log)
    report = tune(scene.solver,scene.labels,scene.centers)
    scene.configure(dict(continuation="lines",**report["winner"]["settings"]))
    scene.solver.seek(14)
    audit(scene,"optimized",log)
    assert log[-1]["full"] == report["full"]
    print(report["winner"])
    dense = max(report["trials"],key=lambda t:(t["calibration"]["filled"],t["calibration"]["correct"]))
    scene.configure(dict(continuation="lines",**dense["settings"]))
    scene.solver.seek(14)
    audit(scene,"coverage only",log)
    s = scene.solver
    n = np.zeros_like(s.beta,dtype=int)
    np.add.at(n,s.ray,s.live.astype(int))
    gaps = dict(uncovered=int(((n==0)&s.beta).sum()),
                one_order_overlap=int((n[s.totals==1]>1).sum()),
                multi_order_overlap=int((n[s.totals>1]>1).sum()))
    assert sum(gaps.values()) == int(s.beta.sum())-log[-1]["full"]["filled"]
    log[-1]["unfilled"] = gaps
    if centers:
        from dataclasses import replace
        center_owner = unique_owner(s)
        s.rules = replace(s.rules,sample_centers=False)
        s._index_cells()
        conservative = unique_owner(s,s.support_for(s.allowed))
        existing = conservative>=0
        np.testing.assert_array_equal(center_owner[existing],conservative[existing])
        added = np.where(existing,-1,center_owner)
        log[-1]["added"] = metrics(score_rows(added,s.angle,scene.labels,scene.centers,scene.shape))
        print("Unfilled",gaps,"added",log[-1]["added"])
        s.rules = replace(s.rules,sample_centers=True)
        s._index_cells()
    scene.configure(dict(continuation="lines",**report["winner"]["settings"]))
    scene.solver.seek(14)
    with (out/"study.json").open("x") as f:
        json.dump(dict(source=sha,config=scene.cfg,search=report,checks=log),f,indent=2)
    s = scene.solver
    owner = unique_owner(s)
    with (out/"row7.csv").open("x",newline="") as f:
        data = csv.writer(f)
        data.writerow(["column","U_um","eligible_ids","surviving_orders","truth_parents",
                       "filled","correct","total"])
        for r in range(406,464):
            truth = [int(i) for i in scene.paths[r,:,0].argsort()
                     if scene.paths[r,i,1]-scene.paths[r,i,0] > 1e-8]
            p = metrics(score_rows(owner[[r]],s.angle,scene.labels[[r]],scene.centers,(1,1)))
            order = s.describe(r,scene.ids)
            data.writerow([r%58,scene.u[r%58],order.get("ids",[]),order["examples"],truth,
                           p["filled"],p["correct"],p["total"]])


if __name__=="__main__":
    out = local(RUNS/sys.argv[1])
    if out.parent != RUNS:
        raise ValueError("Expected direct child of results/synthetic")
    run(out, "--centers" in sys.argv[2:])
