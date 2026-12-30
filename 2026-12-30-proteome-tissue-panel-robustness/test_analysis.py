import unittest
import numpy as np
import pandas as pd
from analysis import TISSUES,GI,OTHER,CONTROLS,margins,new_calls,brute,numeric_positive,strip_id
class OmissionTests(unittest.TestCase):
    def v(self,target=4.0,colon=0.,duodenum=0.,stomach=0.,heart=0.):
        a=np.zeros((1,len(TISSUES)))
        for k,v in [('colon',colon),('duodenum',duodenum),('stomach',stomach),('heart',heart)]:
            a[0,TISSUES.index(k)]=v
        a[0,TISSUES.index('colon')]=target
        return a
    def test_at_boundary(self):
        a=self.v(target=4.,duodenum=3.,heart=2.)
        self.assertTrue(new_calls(margins(a,'colon'),margins(a,'colon',('duodenum','stomach')),2.)[0])
    def test_already_enriched(self):
        a=self.v(target=4.)
        self.assertFalse(new_calls(margins(a,'colon'),margins(a,'colon',('duodenum','stomach')),2.)[0])
    def test_unremoved_blocker(self):
        a=self.v(target=4.,duodenum=3.,heart=3.)
        self.assertFalse(new_calls(margins(a,'colon'),margins(a,'colon',('duodenum','stomach')),2.)[0])
    def test_removed_two_blockers(self):
        a=self.v(target=4.,duodenum=3.5,stomach=3.)
        self.assertTrue(new_calls(margins(a,'colon'),margins(a,'colon',('duodenum','stomach')),2.)[0])
    def test_positive_only(self):
        a=numeric_positive(pd.DataFrame({'v':[0,-1,'bad',None,np.inf,12]}))
        self.assertEqual(a.v.notna().sum(),1)
        self.assertEqual(a.v.iloc[-1],12)
    def test_ids(self):
        self.assertEqual(strip_id(pd.Series([' ENSG00000123456.2 '])).iloc[0],'ENSG00000123456')
    def test_all_controls(self):
        self.assertEqual(len(CONTROLS),45)
        self.assertEqual(len(set(CONTROLS)),45)
        self.assertTrue(all(len(set(c))==2 and not set(c).intersection(GI) for c in CONTROLS))
    def test_independent_random_blocker_predicate(self):
        rng=np.random.default_rng(123)
        a=rng.integers(-4,10,size=(100,len(TISSUES))).astype(float)
        for t in GI:
            for mask in [tuple(v for v in GI if v!=t)]+CONTROLS:
                actual=new_calls(margins(a,t),margins(a,t,mask),2)
                expected=[brute(a,i,t,mask,2) for i in range(len(a))]
                np.testing.assert_array_equal(actual,expected)
if __name__=='__main__':unittest.main()
