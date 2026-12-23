"""Experimental S05 transfer of the frozen synthetic row and column rule."""
import argparse
from pathlib import Path
from copy import copy
import json
import sys

import h5py
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from sudoku_scene import ROOT, local
from check_s05_panel import COORDS, transform, digest, read
from s05_panel import store, identity, save, table
from dfxmproj2layer.ray_assignment import occupancy
from dfxmproj2layer.sudoku_lines import LineRules, LineSudoku
from dfxmproj2layer.sudoku_steps import Policy
from dfxmproj2layer.sudoku_quality import unique_owner
from dfxmproj2layer.sudoku_expand import expand
from dfxmproj2layer.sudoku_priors import layer_costs, solve_with_cost

RESULTS = ROOT/"results"
RAYS = RESULTS/"s05-4c-v2/rays.h5"
STEPS = RESULTS/"s05-4c4c-v3/comparison.h5"
LAYERS = RESULTS/"s05-4b-v1/layers.h5"
SHAPE = (25,252)
DEPTH = 101
RULES = LineRules(vertical=1.,feedback=.25,margin=2.)
POLICY = Policy(continuation="lines",cycles=3,drift_um=2.)


def checked(path):
    manifest = read(local(path.with_suffix(".json")))
    sha = digest(local(path))
    if manifest["outputs"][path.name] != sha:
        raise ValueError("Unexpected product digest")
    return sha,manifest


def span_mask(env):
    return np.maximum.accumulate(env,1)&np.maximum.accumulate(env[:,::-1],1)[:,::-1]


def project_sheet(sites,info):
    xy = transform(sites[:,:2],np.asarray(info["d"])[sites[:,2]],info["tf"]["registered"])
    x,y = np.floor(xy+.5).astype(int).T
    native = 4*sites[:,1]+1.5-549
    depth = np.floor(native/2+.5).astype(int)
    keep = (x>=2)&(x<=253)&(y>=88)&(y<=112)&(native>=0)&(native<=200)
    return xy,(y-88)*252+x-2,depth,keep


def agreement(error, subset):
    valid = subset & np.isfinite(error)
    count,filled = int(subset.sum()),int(valid.sum())
    hits = int(np.count_nonzero(valid & (error<=.10)))
    return dict(total=count,filled=filled,hits=hits,coverage=filled/count if count else None,
                agree=hits/filled if filled else None,recovery=hits/count if count else None,
                loose=int(np.count_nonzero(valid & (error<=.15)))/filled if filled else None)


def reverse_depth(mask,depth,ray):
    """Reverse within ordered material bins while preserving physical gaps."""
    count = mask.sum(1)
    rows,bins = np.nonzero(mask)
    flipped = np.full(mask.shape,-1,int)
    idx = np.arange(len(bins))
    start = (count.cumsum()-count)[rows]
    flipped[rows,bins] = bins[2*start+count[rows]-1-idx]
    return flipped[ray,depth]


PCT_LEVELS = (0.,-1.,.3,.4,.5,.6,.7)  # 0 outer only, -1 weighted chord


PRIOR_LAYERS = tuple(range(23,40,2))
PRESETS = ((),(31,),(29,33),(27,31,35),(23,27,31,35,39),PRIOR_LAYERS)


def validate_selection(layers,strength):
    if (type(layers) not in (list,tuple) or any(type(i)!=int or i not in PRIOR_LAYERS for i in layers)
            or len(set(layers))!=len(layers) or type(strength) not in (int,float) or not 0<=strength<=32):
        raise ValueError("Use distinct odd layer IDs 23–39 and a strength from 0 to 32")
    return tuple(sorted(layers))


class Strip:
    def __init__(self,width=128):
        sha,m = checked(RAYS)
        ds,ms = checked(STEPS)
        coord = digest(local(COORDS))
        if coord != m["parents"]["coordinates"] or ms["parents"]["rays"] != digest(RAYS.with_suffix(".json")):
            raise ValueError("Registration or ray lineage changed")
        self.sources = dict(rays=sha,steps=ds,coordinates=coord)
        with h5py.File(RAYS) as h:
            p = h["projection"]
            ok = p["eligible"][:].astype(bool)
            idx = np.flatnonzero(ok)
            self.index = idx
            self.ids = p["uid"][:][ok]
            self.ranks = p["local_rank"][:][ok]
            r,ang,area = (p[k][:][ok] for k in ("ray","angle_deg","area"))
            arc = p["links"]
            use = arc["status"][:]==1
            edges = tuple(np.searchsorted(idx,arc[k][:][use]) for k in ("left","right"))
            for k,j in zip(("left","right"),edges):
                np.testing.assert_array_equal(idx[j],arc[k][:][use])
            c = h["C/cell"][:]
            def count(cells):
                return np.bincount(cells,minlength=np.prod(SHAPE)*DEPTH).reshape(-1,DEPTH)
            contrast = h["C/contrast"][:]
            total = count(c)
            envelope = span_mask(occupancy(total,count(c[contrast>17.25])))
            self.intensity = np.bincount(c,weights=contrast,minlength=total.size).reshape(total.shape)/np.maximum(total,1)
            np.testing.assert_array_equal(envelope.sum(1),h["C/42/span"][:])
            np.testing.assert_array_equal(p["pixel"][:],(np.arange(88,113)[:,None]*256+np.arange(2,254)).ravel())
        with h5py.File(STEPS) as f:
            pitches = f["ray_step_um"][:][envelope]
            self.edge_score = f["rays/edge/corrected/score"][:]
            np.testing.assert_array_equal(self.edge_score>=.5,f["rays/edge/corrected/0.5/reselected/window"][:])
        self.edges = edges
        self.cut = 0.
        pitch = float(np.median(pitches))
        np.testing.assert_allclose(pitches,pitch,rtol=0,atol=1e-6)
        self.s = LineSudoku(SHAPE,envelope,envelope,pitch,r,ang,area,edges,POLICY,line_rules=RULES)
        self.s.seek(14)
        self.width = width
        self.shell = np.zeros(len(envelope),dtype=int)
        self.small = unique_owner(self.s)
        if width:
            proposals,self.shell = expand(self.s,edges,width)
            del self.s
            self.s = LineSudoku(SHAPE,envelope,envelope,pitch,r,ang,area,edges,POLICY,
                                line_rules=RULES,proposals=proposals)
            self.s.seek(14)
        self.baseline = unique_owner(self.s)
        self.original = self.s.cost.copy()
        self.original_keep = self.s.allowed.copy()

    def constrained(self,cut):
        """Reuse the exact projection-only proposals. Keep validation sites fixed."""
        if self.cut or type(cut) not in (int,float) or cut not in PCT_LEVELS:
            raise ValueError("Expected the outer-envelope strip and an audited PCT level")
        if not cut:
            return self
        study = copy(self)
        s = self.s
        material = s.beta & (self.edge_score>=cut)
        weights = (.10+.90*self.edge_score.astype(float))*s.beta if cut==-1 else None
        bank = {r:q for r,q in s.proposals.items() if material[r].any()}
        study.s = LineSudoku(SHAPE,s.beta,s.beta,s.step_um,s.ray,s.angle,s.amount,self.edges,
                             POLICY,line_rules=RULES,proposals=bank,
                             material=material if cut>0 else None,weights=weights)
        study.cut = cut
        study.s.seek(14)
        study.baseline = unique_owner(study.s)
        study.original = study.s.cost.copy()
        study.original_keep = study.s.allowed.copy()
        study.baseline_error = study.errors(study.baseline)
        study.prepare()
        return study

    def load_reference(self):
        # Load layer observations only after freezing the baseline.
        sha,_ = checked(LAYERS)
        self.sources["layers"] = sha
        info = read(COORDS)
        with h5py.File(LAYERS) as h:
            np.testing.assert_allclose(info["z"],h["samz_um"][:],atol=1e-8,rtol=0)
            sites = h["sites"][:]
            xy,r,d,keep = project_sheet(sites,info)
            k = np.flatnonzero(keep & h["eligible"][:].astype(bool))
            p = h["peaks"][:]
            self.ref = dict(uid=p["id"][k],angle=h["centers"][:][k],area=p["assigned_counts"][k],
                            site=sites[k],xy=xy[k],ray=r[k],depth=d[k],index=k)
        self.layer = self.ref["site"][:,2]
        self.r,self.d = r[k],d[k]
        self.inside = self.s.beta[self.r,self.d]
        self.eval = self.inside & (self.layer%2==0)
        self.dom = np.full(self.s.n,-1,int)
        for ray in np.flatnonzero(self.s.count):
            a,b = self.s.start[ray:ray+2]
            self.dom[ray] = a+self.s.amount[a:b].argmax()
        self.best = np.full(len(k),np.inf)
        for i in range(self.s.count.max()):
            ix = np.flatnonzero(self.s.count[self.r]>i)
            j = self.s.start[self.r[ix]]+i
            dist = np.linalg.norm(self.s.angle[j]-self.ref["angle"][ix],axis=1)
            self.best[ix] = np.minimum(self.best[ix],dist)
        self.baseline_error = self.errors(self.baseline)

    def errors(self,owner,reverse=False,dominant=False):
        d = reverse_depth(self.s.material,self.d,self.r) if reverse else self.d
        j = self.dom[self.r] if dominant else owner[self.r,d.clip(0,DEPTH-1)]
        error = np.full(len(j),np.inf)
        use = self.inside & (d>=0) & (j>=0)
        error[use] = np.linalg.norm(self.s.angle[j[use]]-self.ref["angle"][use],axis=1)
        return error

    def summarize(self,owner):
        s = self.s
        err = self.errors(owner)
        joint = self.eval & np.isfinite(err) & np.isfinite(self.baseline_error)
        return dict(filled=int((owner>=0).sum()),total=int(s.beta.sum()),
                    cut=self.cut,material=int(s.material.sum()),
                    masked_test=int((self.eval & ~s.material[self.r,self.d]).sum()),
                    fill=float((owner>=0).sum()/s.beta.sum()),
                    crowded=agreement(err,self.eval & (s.count[self.r]>6)),
                    core=agreement(err,self.eval & (self.r//252>=10)&(self.r//252<=14)),
                    held=agreement(err,self.eval),paired=agreement(err,joint),
                    base_paired=agreement(self.baseline_error,joint),
                    sheets={str(j):agreement(err,self.eval & (self.layer==j)) for j in range(22,40,2)})

    def prepare(self):
        # No evaluation labels are supplied to the cost builder.
        self.priors = {}
        for j in PRIOR_LAYERS:
            pick = self.inside & (self.layer==j)
            self.priors[j] = layer_costs(self.s,self.r[pick],self.d[pick],self.ref["angle"][pick])
        self.controls_cache = self.controls()

    def solve(self,layers,strength):
        layers = validate_selection(layers,strength)
        s = self.s
        if not layers or strength==0:
            return self.baseline,self.original
        unary = strength*sum(self.priors[k] for k in layers)
        cost = solve_with_cost(s,unary)
        return unique_owner(s,s.support_for(cost<=RULES.margin+1e-9)),cost

    def comparison(self,layers,strength,*,solution=None):
        owner,cost = self.solve(layers,strength) if solution is None else solution
        report = self.summarize(owner)
        pred = self.errors(owner)
        rev = self.errors(owner,reverse=True)
        dom = self.errors(owner,dominant=True)
        common = self.eval & np.isfinite(pred)&np.isfinite(rev)&np.isfinite(self.baseline_error)
        report.update(layers=list(layers),strength=strength,
                      supplied=int(np.count_nonzero(self.inside & np.isin(self.layer,layers))),
                      controls={k:agreement(e,common) for k,e in
                                (("prior",pred),("baseline",self.baseline_error),
                                 ("reverse",rev),("dominant",dom),("any_peak",self.best))})
        return report,owner,cost

    def p05(self,owner,cost):
        r = (100-88)*252+125-2
        s = self.s
        ranks = self.ranks[s.ray==r]
        if r not in s.bounds:
            return dict(skipped=True)
        scores = cost[s.offset[r]:s.offset[r+1]]
        bank = s.permutations(r)
        idx = np.flatnonzero(scores<=RULES.margin+1e-9)
        options = ranks[bank[idx[scores[idx].argsort(kind="stable")[:3]]]]
        evidence = []
        pred = self.errors(owner)
        for i in np.flatnonzero(self.r==r):
            k = owner[r,self.d[i]]
            evidence.append(dict(sheet=int(self.layer[i]),depth=int(self.d[i]),
                                 rank=int(self.ranks[k]) if k>=0 else None,
                                 error=float(pred[i]) if k>=0 else None,best=float(self.best[i])))
        return dict(orders=len(idx),examples=options.tolist(),evidence=evidence,
                    filled=int((owner[r]>=0).sum()),total=int(s.beta[r].sum()))

    def controls(self):
        pred = self.baseline_error
        rev = self.errors(self.baseline,reverse=True)
        dom = self.errors(self.baseline,dominant=True)
        return {name:dict(baseline=agreement(pred,x),reverse=agreement(rev,x),
                          dominant=agreement(dom,x),any_peak=agreement(self.best,x))
                for name,x in [("all",self.inside),("even",self.eval),
                               ("common",self.eval & np.isfinite(pred)&np.isfinite(rev)),
                               ("core",self.eval & (self.r//252>=10)&(self.r//252<=14)),
                               ("multiple",self.eval & (self.s.count[self.r]>1)&
                                np.isfinite(pred)&np.isfinite(rev))]}


def freeze(out,width):
    trial = Strip(width)
    s = trial.s
    print("envelope",s.beta.sum(),"filled",(trial.baseline>=0).sum(),"pitch",s.step_um,flush=True)
    with h5py.File(out/"baseline.h5","x") as f:
        f.attrs.update(schema="s05-lines-1",pitch_um=s.step_um,shape=SHAPE,
                       sources=json.dumps(trial.sources),step=len(s.history))
        proposed = f.create_group("proposals")
        for r,bank in s.proposals.items():
            store(proposed,**{str(r):bank})
        store(f,shell=trial.shell,six_peak_owner=trial.small,eligible_index=trial.index,uid=trial.ids,ray=s.ray,angle=s.angle,area=s.amount,
              envelope=s.beta,owner=trial.baseline,order_offset=s.offset,order_cost=s.cost,
              retained=s.allowed,live=s.live,skipped=s.skip)
    trial.load_reference()
    with h5py.File(out/"reference.h5","x") as f:
        store(f,**trial.ref,inside=trial.inside,held=trial.eval,best_deg=trial.best,
              predicted_deg=trial.baseline_error,reversed_deg=trial.errors(trial.baseline,reverse=True),
              dominant_deg=trial.errors(trial.baseline,dominant=True))
    controls = trial.controls()
    summary = trial.summarize(trial.baseline)
    print("reference",len(trial.r),trial.inside.sum(),"held",summary["held"],flush=True)
    save(out/"baseline.json",dict(**identity(),parents=trial.sources,policy=vars(POLICY),
         rules=vars(RULES),width=width,controls=controls,summary=summary,history=s.history,
         outputs={k:digest(out/k) for k in ("baseline.h5","reference.h5")}))
    return trial


def sweep(trial,out):
    trial.prepare()
    s = trial.s
    np.testing.assert_allclose(solve_with_cost(s,np.zeros_like(s.cost)),trial.original,
                               rtol=0,atol=1e-9)
    rows,details = [],[]
    with h5py.File(out/"sweep.h5","x") as h:
        h.attrs.update(schema="s05-priors-1",baseline=digest(out/"baseline.h5"))
        store(h.create_group("unit_costs"),**{str(k):v for k,v in trial.priors.items()})
        for layers,strength in [(l,8) for l in PRESETS]+[(PRIOR_LAYERS,x) for x in (2,4,16)]:
            report,owner,cost = trial.comparison(layers,strength)
            group = h.create_group(str(len(details)))
            store(group,owner=owner,cost=cost,retained=cost<=RULES.margin+1e-9)
            group.attrs.update(layers=json.dumps(layers),strength=strength)
            details.append(report)
            row = dict(layers=" ".join(map(str,layers)),n=len(layers),strength=strength,
                       supplied=report["supplied"],envelope_fill=report["fill"],**report["held"],
                       paired=report["paired"]["agree"],paired_base=report["base_paired"]["agree"],
                       core_agree=report["core"]["agree"],core_recovery=report["core"]["recovery"])
            rows.append(row)
            print(layers,strength,report["held"]["hits"],report["held"]["agree"],flush=True)
    table(out/"sweep.csv",rows)
    save(out/"sweep.json",dict(**identity(),parents=trial.sources,tests=details,
         code={p.name:digest(p) for p in [Path(__file__),*(ROOT/"src/dfxmproj2layer").glob("sudoku*.py")]},
         outputs={k:digest(out/k) for k in ("baseline.json","sweep.h5","sweep.csv")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    parser.add_argument("--width",type=int,choices=(0,128,256),default=128)
    parser.add_argument("--sweep",action="store_true")
    args = parser.parse_args()
    folder = local(RESULTS/args.output)
    if folder.parent!=RESULTS:
        raise ValueError("Expected fresh results directory")
    folder.mkdir()
    strip = freeze(folder,args.width)
    if args.sweep:
        sweep(strip,folder)
