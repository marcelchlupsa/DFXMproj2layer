"""Projection-only directional min-sum over contiguous beta segment orders."""
from dataclasses import dataclass
import numpy as np

from .sudoku_orders import OrderSudoku
from .sudoku_material import overlap_length


@dataclass(frozen=True)
class LineRules:
    vertical: float = 1.
    feedback: float = .25
    margin: float = .5
    sample_centers: bool = False


def directional(batches, prior, weight, cap=8.):
    """Exact forward minimum costs on independent chains, normalized per site.

    Each batch contains one coordinate across all parallel lines. A broken link
    costs cap above an optimal local continuation, including order reversals.
    """
    message = np.zeros_like(prior)
    if not weight:
        return message
    for i,j,cost,src,dst,offset,repeat in batches:
        incoming = prior[src]+message[src]
        best = np.minimum.reduceat(incoming, offset[0])
        score = np.repeat(best,repeat)+cap*weight
        np.minimum.at(score,j,prior[i]+message[i]+cost*weight)
        score -= np.repeat(np.minimum.reduceat(score, offset[1]),repeat)
        message[dst] = score
    return message


class LineSudoku(OrderSudoku):
    """Re-score ALL orders at every pass. A retained set is not an elimination."""
    def __init__(self, *args, line_rules=LineRules(), proposals=None, material=None, weights=None):
        super().__init__(*args,proposals=proposals,material=material,weights=weights)
        self.rules = line_rules
        self.offset = np.r_[0,self.totals.cumsum()]
        self.active = np.flatnonzero(self.totals)
        self.starts = self.offset[self.active]
        self.owner = np.repeat(np.arange(self.n),self.totals)
        self.batches = self._compile()
        self._index_cells()
        self.reset()

    def _compile(self):
        shared = {}
        for _,groups in (self.directions[0],self.directions[2]):
            for left,right in groups:
                for i,j in zip(left,right):
                    r,t = self.ray[i],self.ray[j]
                    shared.setdefault((r,t),[]).append((i-self.start[r],j-self.start[t]))
        banks = []
        for k,arcs in enumerate(self.arcs):
            levels = {}
            for r,t,i,j in arcs:
                if not len(i):
                    continue
                a,b = np.array(shared[(r,t) if k%2==0 else (t,r)]).T
                if k%2:
                    a,b = b,a
                lo,hi = self.bounds[r]
                low,high = self.bounds[t]
                lower = np.maximum(lo[i][:,a],low[j][:,b])
                upper = np.minimum(hi[i][:,a],high[j][:,b])
                overlap = (overlap_length(lower,upper,self.material[r],self.material[t],self.step_um)
                           if self.masked else np.maximum(0,upper-lower)).sum(1)
                cost = overlap.max()-overlap
                level = t%self.shape[1] if k<2 else t//self.shape[1]
                levels.setdefault(level,[]).append((r,t,i,j,cost))
            batches = []
            for level in sorted(levels,reverse=bool(k%2)):
                r,t,i,j,c = zip(*levels[level])
                def flatten(rays):
                    n = self.totals[list(rays)]
                    start = n.cumsum()-n
                    idx = np.arange(n.sum())+np.repeat(self.offset[list(rays)]-start,n)
                    return idx,start,n
                src,si,_ = flatten(r)
                dst,di,n = flatten(t)
                batches.append((np.concatenate([p+self.offset[q] for p,q in zip(i,r)]),
                                np.concatenate([p+d for p,d in zip(j,di)]),
                                np.concatenate(c),src,dst,(si,di),n))
            banks.append(batches)
        return banks

    def _index_cells(self):
        # Flatten order/peak endpoint lists once for cheap uncertainty sweeps.
        parts = []
        for r,(lo,hi) in self.bounds.items():
            index = self.start[r]+np.arange(lo.shape[1])
            a = np.floor(lo/self.step_um+1e-9)
            b = np.ceil(hi/self.step_um-1e-9)
            if self.rules.sample_centers:
                # Sample [lo,hi) at cell centers. Preserve a sub-cell segment
                # with no center using its original outward-rounded footprint.
                ia = np.ceil(lo/self.step_um-.5-1e-9)
                ib = np.ceil(hi/self.step_um-.5-1e-9)
                a,b = np.where(ia<ib,ia,a),np.where(ia<ib,ib,b)
            parts.append(np.stack([np.broadcast_to(index,lo.shape),a,b],axis=-1).reshape(-1,3))
        self.intervals = np.concatenate(parts).astype(int) if parts else np.empty((0,3),int)
        self.by_order = np.repeat(np.arange(len(self.owner)),self.count[self.owner])

    def support_for(self, allowed):
        peak,a,b = self.intervals[allowed[self.by_order]].T
        diff = np.zeros((len(self.ray),self.beta.shape[1]+1),np.int32)
        np.add.at(diff,(peak,a),1)
        np.add.at(diff,(peak,b),-1)
        result = diff[:,:-1].cumsum(axis=1,dtype=np.int32)>0
        # Keep observations outside the permutation model as unreached.
        result[self.skip[self.ray]] = self.initial[self.skip[self.ray]]
        if self.masked:
            result &= self.material[self.ray]
        return result

    def reset(self):
        super().reset()
        if hasattr(self,"owner"):
            self.messages = np.zeros((4,len(self.owner)))
            self.cost = np.zeros(len(self.owner))
            self.previous = self.messages.copy()
            self.trace = []
            self.allowed = np.ones(len(self.owner),bool)
            for r in self.active:
                self.keep[r] = self.allowed[self.offset[r]:self.offset[r+1]]

    def pass_cost(self, messages, direction, rules, unary=0.):
        begin = 2 if direction<2 else 0
        prior = unary + rules.feedback*(messages[begin]+messages[begin+1])
        messages[direction] = directional(self.batches[direction],prior,
                                          1. if direction<2 else rules.vertical)
        return self.relative(messages.sum(0)+unary)

    def relative(self, cost):
        if not len(cost):
            return cost
        best = np.minimum.reduceat(cost,self.starts)
        return cost-np.repeat(best,np.diff(self.offset)[self.active])

    def advance(self):
        k = len(self.history)
        if self.done:
            return
        if k < 2:
            super().advance()
            if k == 1 and self.rules.sample_centers:
                self.live = self.support_for(self.allowed)
                self.history[-1]["label"] += " · sample cell centers"
            return
        cycle,direction = divmod(k-2,4)
        self.cost = self.pass_cost(self.messages,direction,self.rules)
        new = self.cost <= self.rules.margin+1e-9
        reopened = int((new & ~self.allowed).sum())
        dropped = int((~new & self.allowed).sum())
        self.allowed[:] = new
        self.totals[self.active] = np.add.reduceat(new,self.starts,dtype=int)
        self.live = self.support_for(new)
        label = f"Round {cycle+1} · {self.directions[direction][0]} line cost"
        if direction==3:
            stable = np.allclose(self.messages,self.previous,rtol=0,atol=1e-7)
            if stable or cycle+1>=self.policy.cycles:
                self.done = True
                label += " · stable" if stable else " · round limit"
            self.previous[:] = self.messages
        self.trace.append(self.totals.copy())
        self.history.append(dict(label=label,removed=dropped-reopened,reopened=reopened,
                                 dropped=dropped,added=0,rollback=0))

    def describe(self,r,ids):
        result = super().describe(r,ids)
        block = slice(self.offset[r],self.offset[r+1])
        costs = self.cost[block]
        if len(costs):
            order_ids = ids[self.start[r]:self.start[r+1]]
            rank = costs.argsort(kind="stable")
            result.update(options=order_ids[self.permutations(r)[rank]].tolist(),
                          costs=costs[rank].tolist(),margin=self.rules.margin,
                          row_cost=self.relative(self.messages[:2].sum(0))[block][rank].tolist(),
                          trace=[int(x[r]) for x in self.trace])
        return result
