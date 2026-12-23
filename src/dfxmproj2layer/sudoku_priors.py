"""Soft depth evidence from explicitly selected, registered angular observations."""
import numpy as np


def layer_costs(solver, rays, depth, angles, gate=.10):
    """One bounded contribution per mapped (ray,depth), pooling alternatives."""
    result = np.zeros(len(solver.owner))
    if not len(rays):
        return result
    n = solver.beta.shape[1]
    code = rays*n+depth
    order = np.argsort(code)
    for group in np.split(order,np.flatnonzero(np.diff(code[order]))+1):
        r,d = divmod(int(code[group[0]]),n)
        if r not in solver.bounds or not solver.material[r,d]:
            continue
        start,end = solver.start[r:r+2]
        distance = np.linalg.norm(solver.angle[None,start:end]-angles[group,None],axis=2)
        matched = np.any(distance<=gate,axis=0)
        if not matched.any():
            continue
        lo,hi = solver.bounds[r]
        center = (d+.5)*solver.step_um
        delta = np.maximum(0.,np.maximum(lo[:,matched]-center,center-hi[:,matched])).min(1)
        # A one-bin width allows for the coarse registration and layer footprint.
        loss = 1.-np.exp(-.5*(delta/solver.step_um)**2)
        result[solver.offset[r]:solver.offset[r+1]] += loss-loss.min()
    return result


def solve_with_cost(solver, unary):
    """Each run starts with zero messages, independent of previous selections."""
    if unary.shape!=solver.cost.shape or not np.isfinite(unary).all() or np.any(unary<0):
        raise ValueError("Expected one finite nonnegative cost per order")
    messages = np.zeros_like(solver.messages)
    for cycle in range(solver.policy.cycles):
        previous = messages.copy()
        for direction in range(4):
            cost = solver.pass_cost(messages,direction,solver.rules,unary)
        if np.allclose(messages,previous,rtol=0,atol=1e-7):
            break
    return cost
