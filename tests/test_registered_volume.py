"""Small controls for frame inversion, validity and Darfix color lookup."""
import unittest
import numpy as np

from src.dfxmproj2layer.registered_volume import Registration, masked_zsum, colorize


class RegisteredVolumeTests(unittest.TestCase):
    def test_measured_layers_and_correction_once(self):
        matrix = np.eye(4)
        matrix[:3,:3] = [[1.2,.1,0],[-.2,1.1,0],[0,0,1.3]]
        matrix[3,:3] = [3.,2.,-5.]
        reg = Registration(matrix,[.5,1.5],[4.,9.,15.],[[2.,-4.],[3.,0.],[5.,4.]])
        col = np.array([449.,450.,451.])
        row = np.array([649.,650.,651.])
        k = np.array([0.,1.,2.])
        pos = reg.to_pct(col,row,k)
        corrected = np.c_[pos+[1,1,-348],np.ones(3)]@matrix
        np.testing.assert_allclose(corrected[0,:3],
            [251+2/.5,325-4/.5,261.5+(4-np.mean(reg.height))/.5])
        x,y,nearest,dist,valid = reg.from_pct(pos,(1024,1024))
        np.testing.assert_allclose(x,col)
        np.testing.assert_allclose(y,row)
        np.testing.assert_allclose(dist,0,atol=1e-12)
        np.testing.assert_array_equal(nearest,k)
        self.assertTrue(valid.all())
        outside = pos[2].copy()
        outside[2] += .1
        self.assertFalse(reg.from_pct(outside,(1024,1024))[-1])

    def test_support_gated_positive_and_zero(self):
        z = np.array([[[2,0],[6,0]],[[20,0],[60,0]]])
        r = np.array([.25,.25,.25])
        c = np.array([.4,.6,.4])
        zsum,beta = masked_zsum(z,np.array([0,0,1]),r,c)
        np.testing.assert_allclose(zsum,[3,0,30])
        np.testing.assert_array_equal(beta,[True,False,True])

    def test_key_axis_order_and_invalid(self):
        key = np.arange(18).reshape(2,3,3)
        result = colorize(np.array([5.,8.,np.nan]),np.array([2.5,1.5,np.nan]),
                          np.array([True,True,False]),key,np.array([5.,8.]),
                          np.array([1.,2.,3.]))
        np.testing.assert_array_equal(result,[key[0,1],key[1,0],[0,0,0]])
