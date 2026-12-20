"""Score-only intersection of saved hybrid outcomes and projected identities."""
from pathlib import Path
import sys
import h5py
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

sys.path.insert(0, str(Path(__file__).resolve().parent))
from review_projected import BASE, RUNS, example, local, TOL
from observation_audit import write


def check(h, out):
    for noise in ("clean","empirical"):
        for cut in (3,6):
            key = f"/4x/{noise}/cut{cut}/hybrid/assignment"
            np.testing.assert_array_equal(h["evaluation/inclined"+key][:], h["evaluation/mirrored"+key][:])
    g, obs, cat, length, centers, identity, aligned, projected, hit = example(h,4,6)
    t = h["truth/tiltAlt/4x"]
    truth = t["truth"][:]
    r, d = np.nonzero(truth >= 0)
    k = t["piece_parent"][:][truth[r,d]]
    solution = h["evaluation/tiltAlt/4x/empirical/cut6/hybrid/assignment"][:][r,d]
    good = (solution >= 0) & (np.linalg.norm(obs.angle[solution]-centers[k],axis=1) <= .10)
    available = np.zeros_like(hit)
    for i, c in enumerate(centers):
        use = obs.eligible & (np.linalg.norm(obs.angle-c,axis=1) <= .10)
        available[obs.ray[use],i] = True
    available &= length > TOL
    assert np.all(~hit | available)
    rows = []
    for name, sel in (("missing",~available[r,k]), ("lost",available[r,k] & ~hit[r,k]),
                      ("tracked",hit[r,k])):
        rows.append(dict(condition=name, samples=sel.sum(), correct=good[sel].sum(),
                         incorrect=((solution >= 0) & ~good & sel).sum(),
                         competing=(solution[sel] == -2).sum(), unresolved=(solution[sel] == -1).sum()))
        assert sum(list(rows[-1].values())[2:]) == sel.sum()
    write(out,"hybrid_overlap",rows)

    e = cat["edges"]
    use = e["status"][:] == 1
    a,b = e["left"][:][use], e["right"][:][use]
    graph = csr_matrix((np.ones(len(a)),(a,b)),shape=(len(identity),len(identity)))
    dist, prev, _ = dijkstra(graph, directed=False, indices=np.flatnonzero(identity == 0),
                             min_only=True, return_predecessors=True)
    target = np.argmin(np.where(identity == 9,dist,np.inf))
    assert np.isfinite(dist[target])
    path = [target]
    while identity[path[-1]] != 0:
        path.append(prev[path[-1]])
    rows = []
    for j in reversed(path):
        y,x = divmod(obs.ray[j],obs.shape[1])
        rows.append(dict(observation=j, parent=identity[j], track=cat["group"][j], U=g["U"][x], v=g["V"][y],
                         phi=obs.angle[j,0], mu=obs.angle[j,1], integral=obs.integral[j]))
    write(out,"bridge",rows)
    bridge_figure(g, obs, centers, rows, out)


def bridge_figure(g, obs, centers, rows, out):
    import matplotlib.pyplot as plt
    from review_projected import emit, COLORS
    fig, axes = plt.subplots(2, len(rows), figsize=(13,5), layout="constrained",
                             gridspec_kw={"height_ratios":[1.4,1]})
    fig.suptitle("Accepted G0 to G9 path at fixed U   |   4 × 4, empirical 6σ", fontsize=15)
    grid = obs.grid
    images = g["empirical/signed_counts"][np.sort([obs.ray[j["observation"]] for j in rows])]
    images = images[::-1].reshape(len(rows),*grid.shape[1:])
    for ax, bx, row, image in zip(*axes, rows, images):
        im = ax.pcolormesh(grid[1], grid[0], image, shading="nearest", vmin=0, vmax=100,
                           cmap="inferno")
        for k in (0,9):
            ax.scatter(*centers[k,::-1], marker="+", color=COLORS[k], s=120)
        ax.scatter(row["mu"],row["phi"], facecolors="none",edgecolors="white",s=85)
        ax.set(xlim=(12.28,13.28),ylim=(3,4),xlabel="µ (°)",title=f"v = {row['v']:.2f} µm")
        bx.plot(grid[1,0],image.sum(0),color=".25")
        for k in (0,9):
            bx.axvline(centers[k,1], color=COLORS[k], ls="--")
        bx.axvline(row["mu"],color="black")
        bx.set(xlim=(12.28,13.28),ylim=(-60,450),xlabel="µ (°)")
    axes[0,0].set_ylabel("φ (°)")
    axes[1,0].set_ylabel("Signed sum over φ")
    fig.colorbar(im, ax=axes[0], label="Counts", extend="both", shrink=.75)
    fig.supxlabel("Blue G0   /   orange G9   /   ring and black line show measured center   /   middle three have no match within 0.10°")
    emit(fig, out, "bridge")


if __name__ == "__main__":
    with h5py.File(local(BASE/"study.h5")) as h:
        check(h, local(RUNS/sys.argv[1]))
