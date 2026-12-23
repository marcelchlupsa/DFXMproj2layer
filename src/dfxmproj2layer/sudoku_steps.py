"""Exploratory inclined-ray constraints. No access to parent labels or layer scans."""
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import maximum_filter1d


@dataclass(frozen=True)
class Policy:
    seed_um: float = 20.
    continuation: str = "gradual"
    drift_um: float = 2.
    length: bool = True
    tolerance: float = .12
    cycles: int = 3


class Sudoku:
    """Each bit is a local observation's possible support at one sampled depth.

    Only inputs to this stage are observed peaks, accepted face links, sampled
    material masks, pitch and policy. No synthetic identity is needed.
    """
    def __init__(self, shape, beta, envelope, step_um, ray, angle, amount, edges,
                 policy=Policy(), slab=False):
        self.shape, self.beta, self.ray = shape, beta, ray
        self.angle, self.amount, self.policy = angle, amount, policy
        self.step_um = step_um
        self.n = len(beta)
        self.count = np.bincount(ray, minlength=self.n)
        self.start = np.r_[0, self.count.cumsum()]
        self.initial = beta[ray]
        self.history = []
        a,b = edges
        linked = np.zeros(len(ray),bool)
        linked[a] = linked[b] = True
        runs = (beta & ~np.pad(beta[:,:-1], ((0,0),(1,0)))).sum(1)
        depth = beta.sum(1)
        span = envelope.sum(1)
        short = span*step_um <= policy.seed_um
        restricted = (depth < span) & (depth*step_um <= policy.seed_um)
        # Slabs have no short envelope. Only the explicitly labeled field ends
        # can initialize the slab control, and only from linked singletons.
        if slab:
            short = np.isin(np.arange(self.n) % shape[1], [0,shape[1]-1])
        self.seed = linked & ((self.count==1) & (depth>=2) & (runs==1) & (short | restricted))[ray]
        self.sources = ("field ends" if slab else "short paths and interior restrictions")
        self.directions = []
        for axis, name in enumerate(("U","v")):
            active = (ray[b]-ray[a] == (1 if axis==0 else shape[1]))
            for sign in (1,-1):
                i,j = (a[active],b[active]) if sign==1 else (b[active],a[active])
                coord = ray[j] % shape[1] if axis == 0 else ray[j] // shape[1]
                order = np.argsort(coord*sign, kind="stable")
                groups = np.split(order, np.flatnonzero(np.diff(coord[order]))+1)
                self.directions.append((("+" if sign==1 else "−")+name,
                                        [(i[z],j[z]) for z in groups if len(z)]))
        self.reset()

    def reset(self):
        self.live = self.initial.copy()
        self.reached = np.zeros(len(self.ray), bool)
        self.blocked = np.zeros(self.n, bool)
        self.provenance = np.zeros(len(self.ray), "u1")
        self.history.clear()
        self.done = False
        self.changed = False
        self.orders = None

    def _lengths(self):
        # Two observed, separated peaks. Keep both possible orders. Place a
        # boundary in cumulative beta length, skipping any intervening alpha.
        rays = np.flatnonzero(self.count == 2)
        a = self.start[rays]
        use = ((np.linalg.norm(self.angle[a]-self.angle[a+1], axis=1) > .4)
               & (self.amount[a] > 0) & (self.amount[a+1] > 0))
        use &= self.beta[rays].sum(1) >= 2
        r, i = rays[use], a[use]
        mask = self.beta[r]
        n = mask.sum(1)[:,None]
        x = mask.cumsum(1, dtype="i2")
        frac = (self.amount[i]/(self.amount[i]+self.amount[i+1]))[:,None]
        # Quantize the length bounds outwards by up to one cell.
        low = np.clip(np.floor((frac-self.policy.tolerance)*n),1,n-1)
        high = np.clip(np.ceil((frac+self.policy.tolerance)*n),1,n-1)
        self.orders = (i, x, n, low, high)
        self._prune_orders()
        return len(i)

    def _prune_orders(self):
        """Enumerate both orders implicitly using feasible intervals of cut ranks."""
        if self.orders is None:
            return
        i,x,n,low,high = self.orders
        first, second = self.live[i], self.live[i+1]
        beta = self.initial[i]
        def order(rank):
            # Every excluded first-peak cell must occur after the cut.
            # Every excluded second-peak cell must occur before or at it.
            hi = np.minimum(high, np.where(beta & ~first,rank-1,n).min(1,keepdims=True))
            lo = np.maximum(low, np.where(beta & ~second,rank,0).max(1,keepdims=True))
            return (rank <= hi) & (lo <= hi), (rank > lo) & (lo <= hi)
        front, back = order(x)
        reverse_front, reverse_back = order(n-x+1)
        self.live[i] &= front | reverse_front
        self.live[i+1] &= back | reverse_back

    def _sweep(self, direction):
        mode = self.policy.continuation
        radius = int(np.ceil(self.policy.drift_um/self.step_um))
        for source, target in self.directions[direction][1]:
            use = (self.reached[source] & ~self.blocked[self.ray[target]]
                   & ~self.blocked[self.ray[source]])
            i,j = source[use],target[use]
            if not len(i):
                continue
            incoming = self.live[i]
            if mode == "gradual" and radius:
                incoming = maximum_filter1d(incoming, 2*radius+1, axis=1, mode="constant")
            valid = self.live[j] & incoming
            if mode == "overlap":
                # Any intersection admits the whole connected material interval.
                mat = self.initial[j]
                start = mat & ~np.pad(mat[:,:-1], ((0,0),(1,0)))
                runs = start.ravel().cumsum().reshape(mat.shape)
                valid = np.isin(runs, runs[valid]) & self.live[j]
            if mode == "relaxed":
                valid = self.live[j]
            # A target may have competing tied links. Union their alternatives.
            unique, inverse = np.unique(j, return_inverse=True)
            allowed = np.zeros_like(self.live[unique])
            np.logical_or.at(allowed, inverse, valid)
            self.live[unique] = allowed
            self.reached[unique] = True
            self.provenance[unique] |= 1 << direction

    def counts(self):
        # Sorted catalog enables reduction without a dense ray x peak x D cube.
        out = np.zeros(self.beta.shape, "u2")
        use = self.count > 0
        if use.any():
            out[use] = np.add.reduceat(self.live, self.start[:-1][use], axis=0, dtype="u2")
        return out

    def _conflicts(self):
        lost = np.bincount(self.ray[~self.live.any(1)], minlength=self.n) > 0
        uncovered = (self.beta & (self.count[:,None] > 0) & (self.counts()==0)).any(1)
        return (lost | uncovered) & ~self.blocked

    def advance(self):
        if self.done:
            return
        k = len(self.history)
        before = int(self.live.sum())
        reach = int(self.reached.sum())
        restored = 0
        if k == 0:
            self.reached[:] = self.seed
            label = "Seed " + self.sources
        elif k == 1:
            label = (f"Length bands · {self._lengths()} separated pairs, both orders"
                     if self.policy.length else "Support only · no intensity limits")
        else:
            cycle, direction = divmod(k-2,4)
            label = f"Round {cycle+1} · {self.directions[direction][0]} sweep"
            # Keep the pre-sweep state. If a contradiction occurs, roll back
            # all descendants of this pass and replay with failed rays relaxed.
            prior = self.live.copy(),self.reached.copy(),self.provenance.copy()
            for attempt in range(3):
                self._sweep(direction)
                self._prune_orders()
                conflict = self._conflicts()
                if not conflict.any():
                    break
                self.blocked |= conflict
                restored += int(conflict.sum())
                self.live[:],self.reached[:],self.provenance[:] = prior
                if attempt == 2:
                    label += " · pass deferred"
            self.changed |= (before != self.live.sum() or reach != self.reached.sum() or restored > 0)
            if direction == 3:
                if not self.changed or cycle+1 >= self.policy.cycles:
                    label += " · stable" if not self.changed else " · round limit"
                    self.done = True
                self.changed = False
        self.history.append(dict(label=label, removed=before-int(self.live.sum()),
                                 added=int(self.reached.sum())-reach, rollback=restored))

    def seek(self, cursor):
        if cursor < len(self.history):
            self.reset()
        while len(self.history) < cursor and not self.done:
            self.advance()

    def maps(self, depth):
        counts = self.counts()
        multiple = ((counts[self.ray] > 1) & self.live).any(1)
        unresolved = multiple | ~self.reached | self.blocked[self.ray]
        anchored = self.reached & ~self.blocked[self.ray]
        unique = (self.live[anchored] & (counts[self.ray[anchored]] == 1)).sum(1)
        return dict(placements=counts.sum(1), candidates=counts[:,depth],
                    provisional=np.bincount(self.ray[anchored],weights=unique,minlength=self.n),
                    unobserved=self.beta.sum(1)*(self.count == 0),
                    unresolved=np.bincount(self.ray[unresolved], minlength=self.n),
                    reached=np.bincount(self.ray[self.reached], minlength=self.n),
                    conflict=self.blocked.astype(int))
