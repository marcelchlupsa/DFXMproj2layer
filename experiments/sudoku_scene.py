"""Synthetic scene adapter for the loopback Sudoku workbench."""
import base64
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from dataclasses import dataclass
from functools import lru_cache

import h5py
import numpy as np
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"src"))
from dfxmproj2layer.benchmark_geometry import (parent_paths, boundary_paths, beta_lengths,
                                               plate_intervals, centers)
from dfxmproj2layer.benchmark_observations import catalogs, extend_integrals
from dfxmproj2layer.grain_cube import build
from dfxmproj2layer.projected_tracks import Projection, Rule, infer
from dfxmproj2layer.sudoku_steps import Policy, Sudoku
from dfxmproj2layer.sudoku_orders import OrderSudoku
from dfxmproj2layer.sudoku_lines import LineSudoku, LineRules
from dfxmproj2layer.sudoku_quality import metrics, score_rows, unique_owner

RUNS = ROOT/"results/synthetic"
BASE = RUNS/"work-b-v3"
DEFAULT = dict(scene="plates", bin=4, cut=6, noise="empirical", width=6.25, spacing=6.25,
               tilt=30., azimuth=0., length=50.7, stagger=1., offset=0., separation=.2611,
               slope=1.65, reverse=False, angles=[])
RULES = dict(seed_um=20., continuation="gradual", drift_um=2., length=True,
             tolerance=.12, cycles=3, gap=.10, cosine=.30, vertical=1., feedback=.25, margin=.5, sample_centers=False)
NAMES = dict(scene=("plates","cylinder","slab","weak"), bin=(1,4), cut=(3,6),
             noise=("empirical","clean"), continuation=("fixed","overlap","gradual","relaxed","orders","lines"))
LIMITS = dict(width=(1,20),spacing=(1,25),tilt=(-85,85),azimuth=(-90,90),length=(5,100),
              stagger=(0,1),offset=(-25,25),separation=(.02,1.3),slope=(-3,3),
              seed_um=(1,100),drift_um=(0,15),tolerance=(0,.45),cycles=(1,40),vertical=(0,2),feedback=(0,1),margin=(0,10),
              gap=(.02,.25),cosine=(0,1))


def local(path):
    if path.resolve() != path.absolute() or not path.resolve().is_relative_to(ROOT):
        raise ValueError("Use a local unlinked path")
    return path


def config(values, defaults):
    if not isinstance(values, dict) or values.keys()-defaults.keys():
        raise ValueError("Unknown controls")
    result = defaults | values
    for k,x in result.items():
        if k == "angles":
            a = np.array(x, dtype=float)
            if a.size and (a.shape != (15,2) or not np.isfinite(a).all()
                           or np.any(a < [1.51,10.46]) or np.any(a > [5.49,14.34])):
                raise ValueError("Orientations must lie on the angular grid")
        elif k in NAMES:
            if x not in NAMES[k] or isinstance(x,bool):
                raise ValueError(k)
        elif isinstance(defaults[k],bool):
            if type(x) is not bool:
                raise ValueError(k)
        elif type(x) not in (int,float) or not LIMITS[k][0] <= x <= LIMITS[k][1]:
            raise ValueError(k)
    if "cycles" in result and type(result["cycles"]) is not int:
        raise ValueError("Expected integer round limit")
    return result


def verify():
    manifest = json.loads(local(BASE/"review-v1/suite.json").read_text())
    with local(BASE/"study.h5").open("rb") as f:
        digest = hashlib.file_digest(f,"sha256").hexdigest()
    if digest != manifest["cases"][0]["sha256"]:
        raise ValueError("Work B source digest changed")
    return digest


def packed(a):
    return base64.b64encode(np.ascontiguousarray(a)).decode("ascii")


@lru_cache(maxsize=1)
def key():
    py = local(ROOT/".venv-darfix/Scripts/python.exe")
    script = ("import sys,numpy as np; from colorstamps import get_cmap; "
              "sys.stdout.buffer.write(np.rint(255*get_cmap('hsv',l=256,sat=40)).astype('u1').tobytes())")
    raw = subprocess.check_output([str(py),"-I","-B","-c",script],cwd=ROOT)
    return np.frombuffer(raw,"u1").reshape(256,256,3)


@dataclass
class Plates:
    settings: dict

    @property
    def axes(self):
        a,b = np.deg2rad([self.settings["tilt"],self.settings["azimuth"]])
        c,s,p,q = np.cos(a),np.sin(a),np.cos(b),np.sin(b)
        return np.array([[c*p,c*q,s],[-q,p,0],[-s*p,-s*q,c]])

    def intervals(self):
        x = self.settings
        period = x["width"]+x["spacing"]
        for j in range(-int(100/period)-2,int(100/period)+3):
            lo = j*period+x["offset"]
            left = -50+(100-x["length"])*x["stagger"]*(j%2)
            yield lo,lo+x["width"],left,left+x["length"],-100,100


@lru_cache(maxsize=1)
def cells():
    return build()[1]


def load_obs(group):
    p = group["profiles"]
    prof = sparse.csr_matrix(tuple(p[k][:] for k in ("data","indices","indptr")),shape=p.attrs["shape"])
    return dict(profiles=prof, **{k:group[k][:] for k in ("ray","angle","integral","eligible")})


class Scene:
    def __init__(self, options):
        self.cfg = x = config(options,DEFAULT)
        self.slab = x["scene"] in ("slab","weak")
        self.plates = Plates(x) if x["scene"] == "plates" else None
        if self.slab and x["bin"] != 4:
            raise ValueError("Boundary controls use the archived 4×4 grid")
        base = {"slab":"inclined","weak":"weak","cylinder":"cylinder","plates":"tiltAlt"}[x["scene"]]
        path = base+f"/{int(x['bin'])}x"
        with h5py.File(local(BASE/"study.h5")) as h:
            src = h["inputs/"+path]
            self.u,self.v,self.d,self.grid = [src[k][:] for k in ("U","V","D","grid")]
            self.shape = len(self.v),len(self.u)
            self.pitch = float(src.attrs["pitch_um"])
            self.beta = float(src.attrs["beta_deg"])
            self.c,self.s = np.cos(np.deg2rad(self.beta)),np.sin(np.deg2rad(self.beta))
            self.gain = float(h.attrs["calibration_counts_per_um"])
            self.centers = h["truth/cylinder/4x/angular_centers"][:]
            if x["angles"]:
                self.centers[:] = x["angles"]
            else:
                self.centers[9,1] = self.centers[0,1]+x["separation"]
            if self.slab:
                self.centers = self.centers[[0,13]]
            axes = self.grid.reshape(2,-1).T
            diff = self.centers[:,None]-axes
            profile = np.exp(-4*np.log(2)*(diff**2).sum(2)/.34**2)
            self.templates = (profile/profile.sum(1)[:,None]).astype("f4")
            geom_keys = (["slope"] if self.slab else
                         ["width","spacing","tilt","azimuth","length","stagger","offset"]
                         if self.plates else [])
            fixed = all(x[k]==DEFAULT[k] for k in geom_keys)
            self.frozen = fixed and not x["angles"] and (self.slab or x["separation"]==DEFAULT["separation"])
            chosen = src[x["noise"]]
            self.sigma = float(chosen.attrs["sigma_counts"])
            u,v = [a.ravel() for a in np.meshgrid(self.u,self.v)]
            self.paths = self.path(u,v)
            if fixed:
                t = h["truth/"+path]
                self.labels = t["truth"][:].astype("i1")
                use = self.labels>=0
                self.labels[use] = t["piece_parent"][:][self.labels[use]]
                self.envelope = src["envelope"][:]
                if self.slab and x["reverse"]:
                    self.labels = self.labels[:,::-1].copy()
            else:
                self.labels, self.envelope = self.sampled(u,v)
            self.support = self.labels>=0
            if self.frozen:
                self.signal = chosen["signed_counts"][:]
                obs = load_obs(chosen[f"cut{x['cut']}"])
                self.extended = (chosen["integrals/integral_6discovery_lower"][:] if x["cut"]==6
                                 else obs["integral"])
            else:
                if fixed:
                    length = t["footprint_length"][:]
                else:
                    length = np.zeros((len(u),len(self.centers)))
                    # Interactive preview uses four exact subrays per detector pixel.
                    for dx in [-.25,.25]:
                        for dy in [-.25,.25]:
                            xx,yy = u+dx*self.pitch,v+dy*self.pitch
                            length += self.lengths(self.path(xx,yy),xx,yy)/4
                self.signal = self.forward(length)
                if x["noise"]=="empirical":
                    # Extract the paired perturbations in blocks to bound memory.
                    for i in range(0,len(u),1024):
                        part = slice(i,i+1024)
                        self.signal[part] += (src["empirical/signed_counts"][part]-
                                              src["clean/signed_counts"][part])
                cuts = catalogs(self.signal,self.grid,self.sigma)
                obs = cuts[x["cut"]]
                self.extended = (extend_integrals(obs,cuts[3])[0] if x["cut"]==6 else obs["integral"])
                obs.pop("sigma_integral")
        self.obs = Projection(self.shape,grid=self.grid,**obs)
        self.graph = self.obs.graph()
        self.policy = None
        self._sheet = None

    def path(self,u,v):
        if self.slab:
            return boundary_paths(u,self.cfg["slope"],self.cfg["reverse"])
        return parent_paths(cells(),u,v,self.beta)

    def gaps(self,u,v):
        return plate_intervals(u,v,self.c,self.plates) if self.plates else ()

    def lengths(self,path,u,v):
        return beta_lengths(path,self.gaps(u,v),self.c)

    def forward(self,length):
        return (length.astype("f4")@self.templates)*np.float32(self.gain)

    def sampled(self,u,v):
        labels = np.full((len(u),len(self.d)),-1,"i1")
        for k,(lo,hi) in enumerate(self.paths.transpose(1,2,0)):
            labels[(self.d>=lo[:,None]) & (self.d<hi[:,None])] = k
        envelope = labels >= 0
        if self.plates:
            for lo,hi in self.gaps(u,v):
                labels[(self.d>=lo[:,None]) & (self.d<hi[:,None])] = -1
        return labels,envelope

    def sheet(self,height,thickness):
        """Ideal horizontal top-hat illumination, averaged over 2x2 detector subrays."""
        if self._sheet and self._sheet[:2] == (height,thickness):
            return self._sheet[2]
        u,v = [a.ravel() for a in np.meshgrid(self.u,self.v)]
        pick = np.flatnonzero(abs(v-height*self.c)<=50*self.s+thickness*self.c/2+self.pitch/2)
        length = np.zeros((len(pick),len(self.centers)))
        for dx in [-.25,.25]:
            for dy in [-.25,.25]:
                x,y = u[pick]+dx*self.pitch,v[pick]+dy*self.pitch
                p = self.path(x,y)
                lo = ((height-thickness/2)*self.c-y)/self.s
                hi = ((height+thickness/2)*self.c-y)/self.s
                p[:,:,0] = np.maximum(p[:,:,0],lo[:,None])
                p[:,:,1] = np.maximum(p[:,:,0],np.minimum(p[:,:,1],hi[:,None]))
                length += self.lengths(p,x,y)/4
        # Ideal scan with separately specified exposure. No experimental layer noise.
        signal = self.forward(length)
        exposure = 20*self.s/thickness
        domains = catalogs(signal*exposure,self.grid,self.sigma)[self.cfg["cut"]]
        obs = Projection(self.shape,grid=self.grid,**{k:domains[k] for k in
                         ("angle","profiles","integral","ray","eligible")})
        ids = obs.dominant()
        angle = np.zeros((len(u),2),"f4")
        angle[pick[obs.ray[ids]]] = obs.angle[ids]
        intensity = np.zeros(len(u),"f4")
        intensity[pick] = signal.sum(1)
        count = np.zeros(len(u),"u1")
        count[pick] = np.bincount(obs.ray[obs.eligible],minlength=len(pick))
        result = dict(mosaic=packed(angle),intensity=packed(intensity),count=packed(count),
                      exposure=exposure)
        self._sheet = height,thickness,result
        return result

    def configure(self,rules):
        p = config(rules,RULES)
        if p == self.policy:
            return
        obs = self.obs
        group,status = infer(obs,self.graph,Rule(p["gap"],p["cosine"]))
        self.group,self.status = group,status
        self.ids = np.flatnonzero(obs.eligible)
        self.index = np.full(len(group),-1)
        self.index[self.ids] = np.arange(len(self.ids))
        links = [self.index[self.graph[k][status==1]] for k in ("left","right")]
        inputs = (self.shape,self.support,self.envelope,.625/self.c,
                  obs.ray[self.ids],obs.angle[self.ids],self.extended[self.ids],
                  links,Policy(**{k:p[k] for k in Policy.__annotations__}))
        if p["continuation"] in ("orders","lines"):
            if self.cfg["scene"] != "cylinder" or self.cfg["bin"] != 4:
                raise ValueError("Contiguous orders require the 4×4 beta-only cylinder")
            if p["continuation"] == "lines":
                settings = LineRules(p["vertical"],p["feedback"],p["margin"],p["sample_centers"])
                self.solver = LineSudoku(*inputs,line_rules=settings)
            else:
                self.solver = OrderSudoku(*inputs)
        else:
            self.solver = Sudoku(*inputs,self.slab)
        self.policy = p
        self.dominant = obs.dominant()

    def overview(self):
        obs = self.obs
        n = len(self.paths)
        angle = np.zeros((n,2),"f4")
        angle[obs.ray[self.dominant]] = obs.angle[self.dominant]
        intensity = np.bincount(obs.ray,weights=obs.integral,minlength=n)
        co = np.zeros_like(angle)
        for ax in range(2):
            co[:,ax] = np.bincount(obs.ray,weights=obs.angle[:,ax]*obs.integral,
                                    minlength=n)/np.maximum(intensity,1e-10)
        return dict(shape=self.shape, pitch=self.pitch, u=self.u.tolist(),v=self.v.tolist(),
                    d=self.d.tolist(), beta=self.beta, frozen=self.frozen, sigma=self.sigma,
                    grid=packed(self.grid.astype("f4")), mosaic=packed(angle), com=packed(co),
                    intensity=packed(intensity.astype("f4")), count=packed(self.solver.count.astype("u1")),
                    centers=self.centers.tolist(), total=len(self.ids), tracks=int(self.group.max(initial=-1)+1),
                    axes=self.plates.axes.tolist() if self.plates else [],
                    plates=list(self.plates.intervals()) if self.plates else [])

    def inspect(self,ray,truth):
        obs,s = self.obs,self.solver
        y,x = divmod(ray,len(self.u))
        sl = slice(y*len(self.u),(y+1)*len(self.u))
        # Synthetic inclined section. Alpha and exterior have separate codes.
        row = np.where(self.envelope[sl],self.labels[sl],-2).astype("i1")
        cut = np.arange(x,len(self.labels),len(self.u))
        section = np.where(self.envelope[cut],self.labels[cut] if truth else 0,-2).astype("i1")
        section[self.envelope[cut] & ~self.support[cut]] = -1
        peaks = []
        for j in np.flatnonzero(obs.ray==ray):
            k = self.index[j]
            peaks.append(dict(id=int(j), track=int(self.group[j]), center=obs.angle[j].tolist(),
                integral=float(obs.integral[j]), lower=float(self.extended[j]),
                size=int(obs.profiles.indptr[j+1]-obs.profiles.indptr[j]),
                support=obs.profiles.indices[obs.profiles.indptr[j]:obs.profiles.indptr[j+1]].tolist(),
                live=s.live[k].astype(int).tolist() if k>=0 else [],
                reached=bool(k>=0 and s.reached[k]), seed=bool(k>=0 and s.seed[k]),
                provenance=int(s.provenance[k]) if k>=0 else 0))
        for p in peaks:
            if p["track"] >= 0:
                p["members"] = packed(obs.ray[self.group == p["track"]].astype("<u4"))
        # Inference colors are derived only from measured peak IDs and support.
        # Never use parent angular centers to color provisional assignments.
        candidates = np.zeros(row.shape,"u2")
        owner = np.full(row.shape,-1,int)
        for k in range(s.start[sl.start],s.start[sl.stop]):
            xk = s.ray[k]-sl.start
            candidates[xk] += s.live[k]
            if s.reached[k] and not s.blocked[s.ray[k]]:
                owner[xk,s.live[k]] = self.ids[k]
        unique = (owner >= 0) & (candidates == 1)
        assigned = np.zeros((*row.shape,2),"f4")
        assigned[unique] = obs.angle[owner[unique]]
        return dict(order=s.describe(ray,self.ids) if isinstance(s,OrderSudoku) else None,
                    peaks=peaks, inclined=packed(row),section=packed(section),
                    assigned=packed(assigned),multiplicity=packed(candidates),
                    signal=packed(self.signal[ray].astype("f4")),conflict=bool(s.blocked[ray]))

    def state(self,depth):
        s = self.solver
        maps = s.maps(depth)
        quality = metrics(score_rows(unique_owner(s),s.angle,self.labels,self.centers,self.shape))
        assert quality["filled"] == int(maps["provisional"].sum())
        return dict(quality=quality,history=s.history,done=s.done,remaining=int(maps["placements"].sum()),
                    provisional=int(maps["provisional"].sum()), material=int(self.support.sum()),
                    seeded=int((s.seed & s.reached).sum()), reached=int(s.reached.sum()),
                    conflicts=int(s.blocked.sum()),
                    maps={k:packed(x.astype("<u2")) for k,x in maps.items()})
