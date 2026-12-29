import unittest
import numpy as np
from analysis import SYMBOLS, PAIR_NAMES, patient_score, independent_score, wilson, summarize, covered_sample
def matrix(*sets):
    return np.array([[g in set(s) for g in SYMBOLS] for s in sets],bool)
class AuditTests(unittest.TestCase):
    def test_disjoint_specimens(self):
        u,s,d=patient_score(matrix(['TP53'],['PIK3CA']))
        self.assertEqual((u.sum(),s.sum(),d.sum()),(1,0,1))
    def test_same_specimen(self):
        u,s,d=patient_score(matrix(['PIK3CA','TP53'],['PIK3CA']))
        self.assertEqual((u.sum(),s.sum(),d.sum()),(1,1,0))
    def test_partial_overlap(self):
        u,s,d=patient_score(matrix(['PIK3CA','TP53'],['ESR1','TP53']))
        self.assertEqual((u.sum(),s.sum(),d.sum()),(3,2,1))
        self.assertTrue(d[PAIR_NAMES.index(('ESR1','PIK3CA'))])
    def test_zero_and_duplicate(self):
        self.assertEqual(tuple(x.sum() for x in patient_score(matrix([],[]))),(0,0,0))
        self.assertEqual(tuple(x.sum() for x in patient_score(matrix(['TP53','TP53'],['TP53','TP53']))),(0,0,0))
    def test_several_biopsies(self):
        m=matrix(['TP53','CDH1'],['PIK3CA'],['TP53','PIK3CA'],['ESR1'])
        self.assertTrue(all(np.array_equal(a,b) for a,b in zip(patient_score(m),independent_score(m))))
    def test_random_independent_comparison(self):
        r=np.random.default_rng(20261229)
        for n in range(2,8):
            for _ in range(50):
                m=r.random((n,len(SYMBOLS)))<.25
                self.assertTrue(all(np.array_equal(a,b) for a,b in zip(patient_score(m),independent_score(m))))
    def test_profile_coverage(self):
        s={'t':{'sequenced':True}};p={'t':{'profiled':True,'genePanelId':'a'}};seq={'t'}
        self.assertTrue(covered_sample('breast_msk_2018','t',s,p,seq,{'a':True},{'description':'IMPACT'}))
        self.assertFalse(covered_sample('breast_msk_2018','t',s,p,seq,{'a':False},{'description':'IMPACT'}))
        self.assertFalse(covered_sample('breast_msk_2018','t',s,{},seq,{'a':True},{'description':'IMPACT'}))
        self.assertFalse(covered_sample('breast_msk_2018','t',s,p,set(),{'a':True},{'description':'IMPACT'}))
        self.assertTrue(covered_sample('brca_mbcproject_2022','t',s,{'t':{'profiled':True}},seq,{}, {'description':'whole-exome sequencing'}))
        self.assertFalse(covered_sample('breast_msk_2018','t',s,{'t':{'profiled':True}},seq,{}, {'description':'IMPACT'}))
    def test_wilson_and_suppression(self):
        self.assertAlmostEqual(wilson(0,100)[0],0,places=10)
        self.assertGreater(wilson(0,100)[1],0)
        self.assertEqual(wilson(0,0),(None,None))
        self.assertTrue(summarize('test','small',[{}]*9)['suppressed'])
if __name__=='__main__':unittest.main()
