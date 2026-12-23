"""Ordered contiguous segments on single-interval beta rays, independent of truth."""
from functools import lru_cache
from itertools import permutations
import numpy as np

from .sudoku_steps import Sudoku
from .sudoku_material import physical_bounds, overlap_length


@lru_cache(maxsize=7)
def orders(n):
    return np.array(list(permutations(range(n))), dtype=np.int8)


def segments(lengths, start, perm=None):
    """Return [order, local peak] endpoints in physical distance along the ray."""
    if perm is None:
        perm = orders(len(lengths))
    end = np.cumsum(lengths[perm],axis=1) + start
    hi = np.take_along_axis(end, perm.argsort(axis=1), axis=1)
    return hi-lengths, hi


def compatible(left, right, a, b, slack):
    """Pairs conserving relative order and overlap of every shared observation."""
    lo,hi = left
    other,top = right
    # Rank codes for the shared subsequence, ignoring births and losses.
    if len(a)>15:
        raise ValueError("Shared sequence exceeds the 60-bit rank code")
    powers = 16**np.arange(len(a),dtype=np.int64)
    x = lo[:,a].argsort(axis=1) @ powers
    y = other[:,b].argsort(axis=1) @ powers
    order = y.argsort()
    first = np.searchsorted(y[order],x)
    count = np.searchsorted(y[order],x,side="right")-first
    i = np.repeat(np.arange(len(x)),count)
    j = order[np.repeat(first+count-count.cumsum(),count)+np.arange(len(i))]
    ok = ((lo[i][:,a] < top[j][:,b]+slack-1e-9) &
          (other[j][:,b] < hi[i][:,a]+slack-1e-9)).all(1)
    return i[ok],j[ok]


class OrderSudoku(Sudoku):
    """Arc consistency over complete local permutations. No global order tie break."""
    def __init__(self, shape, beta, envelope, step_um, ray, angle, amount, edges, policy, proposals=None, material=None, weights=None):
        super().__init__(shape,beta,envelope,step_um,ray,angle,amount,edges,policy)
        if not np.array_equal(beta,envelope) or np.any(np.diff(beta.astype(int),axis=1).clip(0).sum(1)
                                                       + beta[:,0] > 1):
            raise ValueError("Permutation mode requires one continuous beta interval")
        if not np.isfinite(amount).all() or np.any(amount <= 0):
            raise ValueError("Positive finite peak amounts required")
        self.masked = material is not None
        self.material = beta if material is None else material
        if self.material.shape!=beta.shape or self.material.dtype!=bool or np.any(self.material & ~beta):
            raise ValueError("Candidate material must lie inside the envelope")
        if weights is not None:
            if (self.masked or weights.shape!=beta.shape or not np.isfinite(weights).all()
                    or np.any(weights[beta]<=0) or np.any(weights[~beta]!=0)):
                raise ValueError("Positive weights are required exactly on the outer interval")
        self.bounds = {}
        self.proposals = {} if proposals is None else proposals
        self.lengths = np.zeros(len(ray))
        self.skip = (self.count > 6) | ((self.count > 0) & ~self.material.any(1))
        for r,bank in self.proposals.items():
            n = self.count[r]
            if (not 6<n<=15 or not self.material[r].any() or not len(bank) or bank.ndim!=2
                    or bank.shape[1]!=n or bank.dtype.kind not in "iu"
                    or not np.all(np.sort(bank,axis=1)==np.arange(n))):
                raise ValueError("Invalid proposed orders")
            self.skip[r] = False
        for r in np.flatnonzero((self.count > 0) & ~self.skip):
            sl = slice(self.start[r],self.start[r+1])
            self.lengths[sl] = amount[sl]/amount[sl].sum()*self.material[r].sum()*step_um
            start = 0. if self.masked else beta[r].argmax()*step_um
            bounds = segments(self.lengths[sl],start,self.proposals.get(r))
            if weights is not None:
                bins = np.flatnonzero(beta[r])
                cumulative = np.r_[0.,np.cumsum(weights[r,bins])]
                self.lengths[sl] = amount[sl]/amount[sl].sum()*cumulative[-1]*step_um
                bounds = segments(self.lengths[sl],0.,self.proposals.get(r))
                edges_um = (bins[0]+np.arange(len(cumulative)))*step_um
                bounds = tuple(np.interp(q,cumulative*step_um,edges_um) for q in bounds)
            self.bounds[r] = physical_bounds(bounds,self.material[r],step_um) if self.masked else bounds
        shared = {}
        for i,j in zip(*edges):
            r,t = ray[i],ray[j]
            if r in self.bounds and t in self.bounds:
                shared.setdefault((r,t),[]).append((i-self.start[r],j-self.start[t]))
        self.arcs = [[] for _ in range(4)]
        for (r,t),pairs in shared.items():
            a,b = np.array(pairs).T
            if len(set(a)) != len(a) or len(set(b)) != len(b):
                continue
            i,j = compatible(self.bounds[r],self.bounds[t],a,b,policy.drift_um)
            if self.masked and len(i):
                lo,hi = self.bounds[r]
                low,high = self.bounds[t]
                delta = overlap_length(np.maximum(lo[i][:,a],low[j][:,b]),
                                       np.minimum(hi[i][:,a],high[j][:,b]),
                                       self.material[r],self.material[t],step_um,policy.drift_um)
                valid = (delta>1e-9).all(1)
                i,j = i[valid],j[valid]
            k = 0 if t-r == 1 else 2
            self.arcs[k].append((r,t,i,j))
            self.arcs[k+1].append((t,r,j,i))
        for k,arcs in enumerate(self.arcs):
            arcs.sort(key=lambda arc:arc[1],reverse=bool(k%2))
        self.seed[:] = (self.count[ray] == 1) & ~self.skip[ray]
        self.reset()

    def reset(self):
        super().reset()
        if hasattr(self,"bounds"):
            self.keep = {r:np.ones(len(lo),bool) for r,(lo,hi) in self.bounds.items()}
            if self.masked:
                self.live &= self.material[self.ray]
            self.totals = np.zeros(self.n,int)
            for r,mask in self.keep.items():
                self.totals[r] = len(mask)

    def project(self,r):
        """Union all surviving segment footprints, including partial end cells."""
        lo,hi = self.bounds[r]
        ids = self.keep[r]
        a = np.floor(lo[ids]/self.step_um+1e-9).astype(int)
        b = np.ceil(hi[ids]/self.step_um-1e-9).astype(int)
        diff = np.zeros((a.shape[1],self.beta.shape[1]+1),int)
        peak = np.arange(len(diff))
        np.add.at(diff,(peak,a),1)
        np.add.at(diff,(peak,b),-1)
        sl = slice(self.start[r],self.start[r+1])
        self.live[sl] = diff[:,:-1].cumsum(1)>0
        self.live[sl] &= self.material[r]
        self.reached[sl] = True

    def advance(self):
        if self.done:
            return
        k = len(self.history)
        prev = int(self.totals.sum())
        flags = self.blocked.sum()
        if k == 0:
            label = "Enumerate contiguous orders"
            self.reached[:] = self.seed
        elif k == 1:
            label = "Normalize segment lengths"
            for r in self.bounds:
                self.project(r)
        else:
            cycle,direction = divmod(k-2,4)
            label = f"Round {cycle+1} · {self.directions[direction][0]} order sweep"
            for r,t,i,j in self.arcs[direction]:
                if self.blocked[r] or self.blocked[t]:
                    continue
                allowed = np.zeros_like(self.keep[t])
                allowed[j[self.keep[r][i]]] = True
                keep = allowed & self.keep[t]
                if not keep.any():
                    self.blocked[t] = True
                elif keep.sum() < self.totals[t]:
                    self.keep[t] = keep
                    self.totals[t] = keep.sum()
                    self.provenance[self.start[t]:self.start[t+1]] |= 1 << direction
                    self.project(t)
                    self.changed = True
            if self.blocked.sum() > flags:
                # Reopen all orders: previous eliminations may depend on a now
                # excluded neighbor. Subsequent sweeps rebuild from scratch.
                self.provenance.fill(0)
                for t,mask in self.keep.items():
                    if not mask.all():
                        mask[:] = True
                        self.totals[t] = len(mask)
                        self.project(t)
                self.changed = True
                label += " · restart without conflicts"
            if direction==3:
                self.done = not self.changed or cycle+1>=self.policy.cycles
                if self.done:
                    label += " · stable" if not self.changed else " · round limit"
                self.changed = False
        self.history.append(dict(label=label,removed=prev-int(self.totals.sum()),
                                 added=0,rollback=int(self.blocked.sum()-flags)))

    def maps(self,depth):
        return dict(super().maps(depth),orders=self.totals)

    def permutations(self,r):
        return self.proposals[r] if r in self.proposals else orders(self.count[r])

    def describe(self,r,ids):
        if r not in self.bounds:
            return dict(count=0,skipped=bool(self.skip[r]),examples=[],lengths=[])
        sl = slice(self.start[r],self.start[r+1])
        perm = self.permutations(r)[self.keep[r]]
        return dict(count=len(perm),skipped=False,examples=ids[sl][perm].tolist(),
                    lengths=self.lengths[sl].tolist(),ids=ids[sl].tolist())
