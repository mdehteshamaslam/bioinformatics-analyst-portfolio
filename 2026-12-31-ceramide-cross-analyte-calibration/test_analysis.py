"""Unit checks on simulated synthetic arrays, not study results."""
import unittest
import numpy as np
from analysis import evaluate

class TestTransfer(unittest.TestCase):
    def setUp(self):
        # Four matrices, four analytes. True concentrations vary by each.
        self.base=np.array([[1,2,4,8],[2,3,5,9],[3,4,6,10],[4,5,7,11]],float)
        self.a=np.array([self.base*s for s in [0.7,0.9,1.,1.3,1.8]])

    def test_shared_multiplicative_error(self):
        r,c,s,f=evaluate(self.a)
        self.assertGreater(r.mean(),0)
        np.testing.assert_allclose(c,0,atol=1e-12)
        np.testing.assert_allclose(s,0,atol=1e-12)

    def test_target_reference_withheld(self):
        a=self.a.copy()
        # Ensure one changed input is the median for another target.
        a[0,0,2]*=0.5
        a[0,0,3]*=2
        _,_,_,f=evaluate(a)
        b=a.copy(); b[0,0,1]*=100
        _,_,_,g=evaluate(b)
        # Target 1 SRM cannot change its own correction at any lab
        np.testing.assert_allclose(f[:,1],g[:,1])
        self.assertFalse(np.allclose(f[:,0],g[:,0]))

    def test_heldout_matrix_cannot_change_factor(self):
        _,_,_,f=evaluate(self.a)
        b=self.a.copy();b[:,1:]*=7
        _,_,_,g=evaluate(b)
        np.testing.assert_array_equal(f,g)

    def test_peer_median_excludes_focal_lab(self):
        r,_,_,_=evaluate(self.a)
        expected=abs(np.log2(self.a[0,1:]/np.median(self.a[1:,1:],axis=0)))
        np.testing.assert_allclose(r[0],expected)

    def test_reject_invalid_panel(self):
        b=self.a.copy();b[0,0,0]=0
        with self.assertRaises(ValueError):evaluate(b)

if __name__=='__main__':unittest.main(verbosity=2)
