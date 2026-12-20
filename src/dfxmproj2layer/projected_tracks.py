"""Projection-only track construction. No file handles or scorer state."""
from dataclasses import dataclass
import numpy as np
from scipy import sparse

from .populations import candidates, segment


@dataclass(frozen=True, slots=True)
class Projection:
    shape: tuple   # v, U
    ray: np.ndarray
    angle: np.ndarray   # phi, mu in degrees
    eligible: np.ndarray
    integral: np.ndarray
    profiles: sparse.csr_matrix
    grid: np.ndarray

    def graph(self):
        sites = np.column_stack((self.ray % self.shape[1], self.ray // self.shape[1]))
        if not len(sites):
            return {k: np.empty(0, t) for k, t in
                    zip(("left","right","distance","cosine","reciprocal"), (int,int,float,float,bool))}
        return candidates(sites, self.angle, self.profiles, self.eligible)[1]

    def dominant(self):
        ids = np.flatnonzero(self.eligible)
        order = ids[np.argsort(-self.integral[ids], kind="stable")]
        keep = np.zeros_like(self.eligible)
        keep[order[np.unique(self.ray[order], return_index=True)[1]]] = True
        return keep


@dataclass(frozen=True)
class Rule:
    gap: float = .10
    cosine: float = .30
    corroborate: bool = False
    reciprocal: bool = True


def evidence(obs, graph):
    """Symmetric face features. Persistence means an additional collinear step."""
    a, b = graph["left"], graph["right"]
    axis = (obs.ray[b]-obs.ray[a] != 1).astype(int)
    grid = obs.grid.reshape(2, -1).T
    variance = (obs.profiles @ (grid**2).sum(1))/obs.integral-(obs.angle**2).sum(1)
    width = np.sqrt(np.maximum(0, variance))
    change = abs(np.log(obs.integral[b]/obs.integral[a]))
    delta = obs.angle[b]-obs.angle[a]
    base = graph["reciprocal"] & (graph["distance"] <= .10) & (graph["cosine"] >= .30)
    # Keep the smallest angular acceleration over all compatible continuations.
    acceleration = np.full(len(a), np.inf)
    for start, end in ((a, b), (b, a)):
        key = 2*start+axis
        lookup = np.flatnonzero(base)
        lookup = lookup[key[lookup].argsort()]
        keys = key[lookup]
        target = 2*end+axis
        pos = np.searchsorted(keys, target)
        n = np.searchsorted(keys, target, side="right")-pos
        ii = np.repeat(np.arange(len(a)), n)
        jj = lookup[np.repeat(pos-n.cumsum()+n, n)+np.arange(len(ii))]
        np.minimum.at(acceleration, ii, np.linalg.norm(delta[ii]-delta[jj], axis=1))
    return dict(axis=axis, change=change, width=abs(width[b]-width[a]),
                acceleration=acceleration, dphi=abs(delta[:, 0]), dmu=abs(delta[:, 1]))


def infer(obs, graph, rule=Rule(), features=None):
    """Same union policy as 4B, optionally require support for larger jumps."""
    if type(obs) is not Projection or set(graph) != {"left","right","distance","cosine","reciprocal"}:
        raise ValueError("Use projection observations and face candidates only")
    mutual = graph["reciprocal"].copy()
    if not rule.reciprocal:
        mutual[:] = True
    if rule.corroborate:
        if features is None:
            features = evidence(obs, graph)
        mutual &= ((graph["distance"] <= .10) |
                   ((features["acceleration"] <= .08) & (features["width"] <= .06)))
    return segment(obs.ray, dict(graph, reciprocal=mutual), obs.eligible,
                   angle=rule.gap, min_cos=rule.cosine)
