"""Analytic and discrete geometry checks for the synthetic 15-grain fixture."""
import unittest

import numpy as np

from src.dfxmproj2layer.grain_cube import build, contacts, raster, section, sites, trace


class GrainCubeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.shell, cls.cube = build()

    def test_regular_shell_and_center(self):
        for cell in self.shell:
            self.assertEqual(sorted(map(len,cell.faces)), [4]*6+[6]*8)
            self.assertAlmostEqual(cell.volume,13500.)
        np.testing.assert_array_equal(self.shell[0].vertices,self.cube[0].vertices)
        area,_ = contacts(self.cube)
        square = 30**2/8
        np.testing.assert_allclose(area[0,1:7],square)
        np.testing.assert_allclose(area[0,7:],square*3*np.sqrt(3)/2)

    def test_containment_and_contacts(self):
        a,_ = contacts(self.shell)
        b,walls = contacts(self.cube)
        np.testing.assert_array_equal(a>0,b>0)
        self.assertEqual(np.count_nonzero(b),100)
        self.assertAlmostEqual(sum(w[1] for w in walls.values()),60000.)
        self.assertAlmostEqual(sum(c.volume for c in self.cube),1e6)
        for inner,outer in zip(self.shell,self.cube):
            eq = outer.equations
            self.assertLess((inner.vertices@eq[:,:3].T+eq[:,3]).max(),1e-9)

    def test_sections(self):
        for axis,offset in [(2,5.),(1,8.),(0,-33.)]:
            area = 0.
            for cell in self.cube:
                p = section(cell,axis,offset)
                np.testing.assert_allclose(p[:,axis],offset)
                area += np.cross(p,np.roll(p,-1,axis=0)).sum(0)[axis]/2
            self.assertAlmostEqual(area,10000.)
        self.assertEqual(section(self.cube[0],2,16).shape,(0,3))

    def test_raster_axes_and_ties(self):
        seeds = sites(30)
        # A 5 µm grid includes (7.5, 7.5, 7.5), midway between sites 0 and 14.
        x,labels = raster(seeds,100,5)
        h,u,d = np.meshgrid(x,x,x,indexing="ij")
        xyz = np.stack((d,u,h),axis=-1)
        distances = np.linalg.norm(xyz[...,None,:]-seeds,axis=-1)
        np.testing.assert_array_equal(labels,distances.argmin(-1))
        self.assertTrue(np.any((distances==distances.min(-1,keepdims=True)).sum(-1)>1))

    def test_ray_lengths_and_order(self):
        straight = trace(self.cube,0,0,0)
        self.assertEqual([g for g,_,_ in straight],[4,0,1])
        np.testing.assert_allclose([b-a for _,a,b in straight],[35,30,35])
        tilted = trace(self.cube,8,0,18.01727)
        self.assertEqual([g for g,_,_ in tilted],[4,9,0,14,1])
        length = np.array([b-a for _,a,b in tilted])
        np.testing.assert_allclose(length,length[::-1])
        self.assertAlmostEqual(length.sum(),100/np.cos(np.deg2rad(18.01727)))
        self.assertEqual(trace(self.cube,51,0,0),[])

    def test_boundary_ray_uses_lower_id(self):
        pieces = trace(self.cube,15,0,0)
        self.assertEqual([g for g,a,b in pieces if a<0<b],[0])
        self.assertAlmostEqual(sum(b-a for _,a,b in pieces),100.)

    def test_invalid_parameters(self):
        for fn,args in [(build,(30,89)),(sites,(0,)),(raster,(sites(30),100,3)),
                        (trace,(self.cube,0,0,np.nan))]:
            with self.assertRaises(ValueError):
                fn(*args)
