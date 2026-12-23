"""Read-only S05 views. Replay the same line messages without changing proposals."""
import numpy as np
import h5py

from s05_sudoku import (RAYS, LAYERS, COORDS, read, project_sheet, agreement,
                        validate_selection, unique_owner)
from sudoku_scene import packed, key


def reversed_indices(bank):
    """Exact reversal of a complete permutation, using the same local peak IDs."""
    index = {tuple(order):i for i,order in enumerate(bank)}
    if len(index)!=len(bank):
        raise ValueError("Duplicate order in proposal set")
    return np.array([index[tuple(order[::-1])] for order in bank],dtype=int)


def reverse_lookup(s):
    result = np.empty(len(s.owner),int)
    small = {}
    for r in s.active:
        n = s.count[r]
        if n not in small:
            rev = reversed_indices(s.permutations(r))
            if n<=6:
                small[n] = rev
        else:
            rev = small[n]
        lo,hi = s.offset[r:r+2]
        result[lo:hi] = lo+rev
    np.testing.assert_array_equal(result[result],np.arange(len(result)))
    return result


def count_by_ray(s,mask):
    return np.bincount(s.owner[mask],minlength=s.n)


def reversal_counts(s,reverse,cost):
    live = cost<=s.rules.margin+1e-9
    multi = s.count>1
    pairs = live & live[reverse] & multi[s.owner]
    best = cost<=1e-9
    counts = count_by_ray(s,live)
    together = count_by_ray(s,pairs)//2
    report = dict(multi=int(multi.sum()),ambiguous=int((counts>1).sum()),
                  orders=int(counts[multi].sum()),pairs=int(together.sum()),
                  paired=int((together>0).sum()),
                  crowded=int(((together>0)&(s.count>6)).sum()),
                  bestReverse=int((count_by_ray(s,best & pairs)>0).sum()),
                  tied=int((count_by_ray(s,best & best[reverse] & pairs)>0).sum()))
    return counts,together,report


def supported_pairs(s,reverse,cost):
    """Local diagnostic, independent support on each usable face, no pruning."""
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
    return strict & strict[reverse] & connected[s.owner] & (s.count[s.owner]>1)


class Explorer:
    def __init__(self,strip):
        self.strip = strip
        self.s = strip.s
        self.reverse = reverse_lookup(self.s)
        self.signature = None
        self.frame = None
        self.zero = np.zeros(len(self.s.owner))
        self.geometry = read(COORDS)
        with h5py.File(RAYS) as h:
            p = h["projection"]
            self.catalog = {k:p[k][:] for k in ("uid","ray","local_rank","edge","eligible",
                                                  "area","angle_deg","population","motors_deg")}
            self.profiles = {k:p["profiles"][k][:] for k in ("data","indices","indptr")}
        self.arcs = {(int(r),int(t)):(i,j) for group in self.s.arcs for r,t,i,j in group}
        self.links = {}
        for _,groups in self.s.directions:
            for left,right in groups:
                for i,j in zip(left,right):
                    pair = int(self.s.ray[i]),int(self.s.ray[j])
                    self.links.setdefault(pair,[]).append([int(strip.ranks[i]),int(strip.ranks[j])])
        self.layers = {}
        self.overview = None

    def replay(self,layers,strength):
        layers = validate_selection(layers,strength)
        signature = (layers,strength)
        if self.signature==signature:
            return self.solution
        s = self.s
        penalty = strength*sum(self.strip.priors[k] for k in layers) if layers else self.zero
        messages = np.zeros_like(s.messages)
        costs = [self.zero]
        incoming = []
        for cycle in range(s.policy.cycles):
            before = messages.copy()
            for direction in range(4):
                costs.append(s.pass_cost(messages,direction,s.rules,penalty))
                incoming.append(messages[direction].copy())
            if np.allclose(before,messages,rtol=0,atol=1e-7):
                break
        log = []
        for step,cost in enumerate(costs):
            keep = cost<=s.rules.margin+1e-9
            _,_,report = reversal_counts(s,self.reverse,cost)
            prior = costs[max(0,step-1)]<=s.rules.margin+1e-9
            label = "Initial proposals" if not step else s.directions[(step-1)%4][0]
            log.append(dict(step=step,label=label,dropped=int((prior & ~keep).sum()),
                            reopened=int((keep & ~prior).sum()),**report))
        owner = unique_owner(s,s.support_for(keep))
        if not layers or not strength:
            np.testing.assert_allclose(costs[-1],self.strip.original,rtol=0,atol=1e-9)
            np.testing.assert_array_equal(owner,self.strip.baseline)
        self.solution = owner,costs[-1]
        self.signature,self.costs,self.incoming,self.penalty = signature,costs,incoming,penalty
        self.log,self.frame = log,None
        return self.solution

    def overview_data(self):
        if self.overview is None:
            t,s,p = self.strip,self.s,self.catalog
            rays,area = p["ray"],p["area"]
            total = np.bincount(rays,area,minlength=s.n)
            com = np.stack([np.bincount(rays,area*a,minlength=s.n)/np.maximum(total,1.)
                            for a in p["angle_deg"].T],axis=1)
            self.overview = dict(key=packed(key()),pitch=s.step_um,margin=s.rules.margin,
                gray=packed(t.intensity[s.beta].astype("<f4")),edge=packed(t.edge_score[s.beta].astype("<f4")),
                size=list(s.shape),cc=self.geometry["tf"]["registered"],dx=self.geometry["dx"],
                dy=self.geometry["dy"],z=self.geometry["z"],heights=self.geometry["d"],
                grid=packed(p["motors_deg"].astype("<f4")),angle=packed(s.angle.astype("<f4")),
                start=packed(s.start.astype("<i4")),track=packed(p["population"][t.index].astype("<i4")),
                dominant=packed(t.dom.astype("<i4")),total=packed(total.astype("<f4")),
                com=packed(com.astype("<f4")),first=packed(s.beta.argmax(1).astype("u1")),
                length=packed(s.beta.sum(1).astype("u1")))
        return self.overview

    def sheet(self,k):
        if k not in self.layers:
            # Native 4x4 layer sites in the registered crop, including sites
            # beyond the strip. Their projected coordinates determine linkage.
            with h5py.File(LAYERS) as f:
                sites = f["sites"][:]
                select = (sites[:,2]==k)&f["eligible"][:]
                _,ray,d,in_strip = project_sheet(sites,self.geometry)
                select &= (sites[:,0]>=50)&(sites[:,0]<=174)&(sites[:,1]>=137)&(sites[:,1]<=186)
                idx = np.flatnonzero(select)
                data = np.column_stack([sites[idx,:2],f["centers"][:][idx],f["peaks"][:]["assigned_counts"][idx],
                                        np.where(in_strip[idx],ray[idx],-1),d[idx]])
                self.layers[k] = data.tolist()
        return self.layers[k]

    def set_frame(self,step):
        if self.frame==step:
            return
        s,t = self.s,self.strip
        cost = self.costs[step]
        counts,pairs,_ = reversal_counts(s,self.reverse,cost)
        live = s.support_for(cost<=s.rules.margin+1e-9)
        owner = unique_owner(s,live)
        multi = np.zeros_like(s.beta,dtype="u1")
        np.add.at(multi,s.ray,live.astype("u1"))
        assert np.array_equal(multi==1,owner>=0)
        self.supported = supported_pairs(s,self.reverse,cost)
        support = count_by_ray(s,self.supported)//2
        self.summary = dict(supported=packed(support.astype("<u2")),held=agreement(t.errors(owner),t.eval),
                            filled=int((owner>=0).sum()),total=int(s.beta.sum()),
                            available=packed(s.material[s.beta].astype("u1")),
                            masked=int((t.eval & ~s.material[t.r,t.d]).sum()),
                            placements=int(multi.sum()),counts=packed(counts.astype("<u2")),
                            pairs=packed(pairs.astype("<u2")),owner=packed(owner[s.beta].astype("<i4")),
                            multi=packed(multi[s.beta]))
        self.frame,self.owner,self.live = step,owner,live

    def adjacent(self,r):
        """Compatible retained source orders for each target, before soft breaks."""
        s = self.s
        result = []
        for k,delta in enumerate((1,-1,s.shape[1],-s.shape[1])):
            src = r-delta
            if not 0<=src<s.n or (k<2 and src//s.shape[1]!=r//s.shape[1]):
                continue
            keep = self.costs[self.frame][s.offset[src]:s.offset[src+1]]<=s.rules.margin+1e-9
            arc = self.arcs.get((src,r))
            compatible = None
            if arc is not None and len(arc[0]):
                i,j = arc
                compatible = np.bincount(j[keep[i]],minlength=s.offset[r+1]-s.offset[r]).tolist()
            result.append(dict(source=src,direction=s.directions[k][0],total=int(keep.sum()),
                               links=self.links.get((src,r),[]),compatible=compatible))
        return result

    def inspect(self,r):
        s,t,p = self.s,self.strip,self.catalog
        lo,hi = s.offset[r:r+2]
        part = slice(lo,hi)
        a,b = s.start[r:r+2]
        step = self.frame
        cost = self.costs[step][part]
        idx = cost.argsort(kind="stable")
        retained = idx[cost[idx]<=s.rules.margin+1e-9]
        reverse = self.reverse[part]-lo
        peaks = []
        for i in np.flatnonzero(p["ray"]==r):
            start,stop = self.profiles["indptr"][i:i+2]
            j = int(np.searchsorted(t.index,i)) if p["eligible"][i] else -1
            peaks.append(dict(id=int(p["local_rank"][i]),uid=str(p["uid"][i]),index=j,
                angle=p["angle_deg"][i].tolist(),area=float(p["area"][i]),edge=bool(p["edge"][i]),
                track=int(p["population"][i]),length=float(s.lengths[j]) if j>=0 else 0.,
                support=self.profiles["indices"][start:stop].tolist(),
                values=self.profiles["data"][start:stop].tolist(),
                live=np.flatnonzero(self.live[j]).tolist() if j>=0 else []))
        observations = []
        for i in np.flatnonzero(t.r==r):
            d = int(t.d[i])
            j = self.owner[r,d]
            err = float(np.linalg.norm(s.angle[j]-t.ref["angle"][i])) if j>=0 else None
            observations.append(dict(sheet=int(t.layer[i]),depth=d,angle=t.ref["angle"][i].tolist(),
                rank=int(t.ranks[j]) if j>=0 else None,error=err,inside=bool(t.inside[i]),
                score=float(t.edge_score[r,d]),available=bool(s.material[r,d]),
                best=float(t.best[i]) if np.isfinite(t.best[i]) else None))
        terms = [self.penalty[part] if step else self.zero[part]]
        for k in range(4):
            last = step-1-((step-1-k)%4)
            terms.append(self.incoming[last][part] if last>=0 else self.zero[part])
        spans = []
        if r in s.bounds:
            spans = (np.stack(s.bounds[r],axis=-1)/s.step_um).round(6).tolist()
        return dict(ray=r,peaks=peaks,observations=observations,shell=int(t.shell[r]),
                    spans=spans,ranks=t.ranks[a:b].tolist(),
                    neighbors=self.adjacent(r),supported=self.supported[part].tolist(),
                    orders=t.ranks[a:b][s.permutations(r)].tolist() if hi>lo else [],
                    costs=cost.tolist(),reverse=reverse.tolist(),retained=retained.tolist(),
                    terms=np.array(terms).T.tolist(),
                    trace=[int((c[part]<=s.rules.margin+1e-9).sum()) for c in self.costs])

    def view(self,data):
        self.replay(data["layers"],data["strength"])
        r,k,step = data["ray"],data["sheet"],data["step"]
        if any(type(x)!=int for x in (r,k,step)) or not (0<=r<self.s.n and 22<=k<=39 and 0<=step<=12):
            raise ValueError("Invalid S05 selection")
        self.set_frame(min(step,len(self.log)-1))
        result = dict(step=self.frame,log=self.log,detail=self.inspect(r))
        if data.get("overview"):
            result["overview"] = self.overview_data()
        if data.get("frame"):
            result["frame"] = self.summary
        if data.get("scan"):
            result["sheet"] = self.sheet(k)
        return result
