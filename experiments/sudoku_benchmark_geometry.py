"""Work Package B fixtures. No reconstruction or experimental reprocessing."""
from dataclasses import dataclass
import numpy as np
from scipy.ndimage import label

from cylinder_challenge import build
from lamella_challenge import CASES
from dfxmproj2layer.grain_cube import raster
from dfxmproj2layer.lamella import Plates,topology,sample
from dfxmproj2layer.cylinder import solid_bounds
from dfxmproj2layer.benchmark_geometry import (
    beta_lengths,boundary_paths,footprints,parent_paths,plate_intervals,sphere_intervals,
    sphere_placement
)

VOLUME = np.pi*50**2*100
BOUNDARY_SLOPE = 1.65


@dataclass
class Fixture:
    name: str
    cells: tuple
    angular_centers: np.ndarray
    piece_parent: np.ndarray
    part_volume: np.ndarray
    alpha: float
    plate: Plates | None = None
    lookup: np.ndarray | None = None
    spheres: np.ndarray | None = None
    radius: float = 0.
    placement: dict | None = None
    mirror: bool = False
    boundary: bool = False

    def paths(self,u,v,beta):
        if self.boundary:
            return boundary_paths(u,BOUNDARY_SLOPE,self.mirror)
        return parent_paths(self.cells,u,v,beta)

    def gaps(self,u,v,c):
        if self.plate:
            yield from plate_intervals(u,v,c,self.plate)
        if self.spheres is not None:
            for center in self.spheres:
                yield sphere_intervals(u,v,c,center,self.radius)

    def sampled(self,det):
        u,v = det.uv
        truth = np.full((len(u),len(det.depth)),-1,"i2")
        envelope = np.zeros(truth.shape,bool)
        near_alpha = envelope.copy()
        center_lengths = np.empty((len(u),len(self.angular_centers)))
        max_error = []
        for left in range(0,len(u),2048):
            idx = slice(left,left+2048)
            x,y = u[idx],v[idx]
            paths = self.paths(x,y,det.beta)
            gaps = list(self.gaps(x,y,det.c))
            center_lengths[idx] = beta_lengths(paths,gaps,det.c)
            depth = det.depth
            grain = np.full((len(x),len(depth)),-1,"i2")
            for k,(lo,hi) in enumerate(paths.transpose(1,2,0)):
                active = (depth>=lo[:,None])&(depth<hi[:,None])
                grain[active] = k
            envelope[idx] = grain>=0
            for lo,hi in gaps:
                hit = hi>lo
                grain[(depth>=lo[:,None])&(depth<hi[:,None])&hit[:,None]] = -1
                near_alpha[idx] |= (hit[:,None]&
                    (np.minimum(abs(depth-lo[:,None]),abs(depth-hi[:,None]))<=2*det.c))
            if self.plate:
                h = y[:,None]/det.c+depth*det.tangent
                xyz = np.array(np.broadcast_arrays(depth,x[:,None],h))
                pieces,local = sample(self.plate,self.lookup,grain,xyz)
            else:
                pieces = grain
            truth[idx] = pieces
            represented = np.zeros_like(center_lengths[idx])
            for k in range(len(self.angular_centers)):
                represented[:,k] = ((pieces>=0)&(self.piece_parent[pieces]==k)).sum(1)*.625/det.c
            max_error.append(np.max(abs(represented.sum(1)-center_lengths[idx].sum(1))))
        assert (truth>=0).any() and np.all(envelope[truth>=0])
        return truth,envelope,center_lengths,near_alpha,max(max_error)

    def forward(self,det,sub):
        total = np.zeros((len(det.u)*len(det.v),len(self.angular_centers)))
        for u,v in footprints(det,sub):
            # Batch expensive sphere paths to keep temporary arrays bounded.
            for start in range(0,len(u),8192):
                idx = slice(start,start+8192)
                x,y = u[idx],v[idx]
                total[idx] += beta_lengths(self.paths(x,y,det.beta),self.gaps(x,y,det.c),det.c)
        return total/(sub**2)


def sphere_volume(cells,xyz,r,step):
    """Independent voxel volume and connectivity control at two lattice pitches."""
    grid,grain = raster(np.stack([c.seed for c in cells]),100.,step)
    material = np.broadcast_to(grid[:,None]**2+grid**2<=2500,grain.shape).copy()
    full = material.sum()*step**3
    alpha = np.zeros_like(material)
    for d,u,h in xyz:
        indices = [np.flatnonzero(abs(grid-q)<r) for q in [h,u,d]]
        k,j,i = indices
        rr = (grid[k,None,None]-h)**2+(grid[j,None]-u)**2+(grid[i]-d)**2
        select = np.ix_(*indices)
        assert not (alpha[select]&(rr<r**2)).any()
        alpha[select] = rr<r**2
    assert np.all(material[alpha])
    material &= ~alpha
    vox = np.bincount(grain[material],minlength=len(cells))*step**3
    n = label(material)[1]
    counts = np.zeros(len(cells),int)
    # Ignore tiny, isolated lattice artifacts for this comparison and report both counts.
    big = counts.copy()
    for k in range(len(cells)):
        connected,m = label(material&(grain==k))
        counts[k] = m
        big[k] = (np.bincount(connected.ravel())[1:]*step**3>1.).sum()
    return vox,float(alpha.sum()*step**3),float(full),int(n),counts,big


def sphere_parent_volumes(cells,spheres,radius,seed):
    """Independent scrambled quadrature avoids exact ties on parent raster faces."""
    from scipy.spatial import cKDTree
    from scipy.stats import qmc
    sites = cKDTree(np.stack([cell.seed for cell in cells]))
    particles = cKDTree(spheres)
    sampler = qmc.Sobol(3,scramble=True,seed=seed)
    counts = np.zeros(len(cells),int)
    alpha = total = 0
    for _ in range(16):
        pts = 100*sampler.random(65536)-50
        pts = pts[np.sum(pts[:,:2]**2,axis=1)<2500]
        total += len(pts)
        keep = particles.query(pts)[0]>=radius
        alpha += (~keep).sum()
        counts += np.bincount(sites.query(pts[keep])[1],minlength=len(cells))
    scale = 100**3/(16*65536)
    return counts*scale,alpha*scale,total*scale


def fixtures(centers,pilot=False):
    _,cells = build()
    low,_,_ = solid_bounds(cells,512,False)
    high,_,_ = solid_bounds(cells,512,True)
    volume = (low+high)/2
    yield Fixture("cylinder",cells,centers,np.arange(15),volume,0)
    if pilot:
        return
    for name,spec in [("fullD",Plates()),("tiltAlt",CASES["tiltAlt"])]:
        parts,lookup,bounds,n = topology(spec,cells)
        yield Fixture(name,cells,centers,parts["parent"],(parts["lower"]+parts["upper"])/2,
                      .5 if name=="fullD" else bounds.mean(),spec,lookup)
    for name,r,n,seed in [("spheres10",10.,23,462510),("spheres8",8.,93,462508)]:
        xyz,rejected,unused = sphere_placement(r,n,seed)
        a,b = [sphere_volume(cells,xyz,r,step) for step in (1.,.5)]
        expected = len(xyz)*4/3*np.pi*r**3
        for values in [a,b]:
            assert abs(values[1]/expected-1)<.01
            assert abs(values[2]/VOLUME-1)<.002
            assert abs(values[0].sum()+values[1]-values[2])<1e-8
            assert values[3]==1
        assert (b[5]==1).all()
        # The centered rasters hit exact parent bisectors. Independently
        # estimate the surviving volumes with two scrambled point sets.
        first,second = [sphere_parent_volumes(cells,xyz,r,seed+k) for k in (1,2)]
        for volumes,ap,all_phase in (first,second):
            assert abs(ap/expected-1)<.01 and abs(all_phase/VOLUME-1)<.002
            np.testing.assert_allclose(volumes.sum()+ap,all_phase,atol=1e-8,rtol=0)
        assert np.max(abs(first[0]/second[0]-1))<.02
        combined = (first[0]+second[0])/2
        yield Fixture(name,cells,centers,np.arange(15),combined,expected/VOLUME,
            spheres=xyz,radius=r,placement=dict(seed=seed,rejected=rejected,unused=unused,
            raster_steps=[1.,.5],vol_alpha=[a[1],b[1]],vol_total=[a[2],b[2]],
            beta_components=[a[3],b[3]],parent_components=[a[4],b[4]],
            parent_components_gt_1um3=[a[5],b[5]],parent_raster_um3=[a[0],b[0]],
            parent_after_um3=combined,parent_quadrature_um3=[first[0],second[0]],
            rule="Seeded subset of jittered cubic lattice, no parent labels in placement"))
