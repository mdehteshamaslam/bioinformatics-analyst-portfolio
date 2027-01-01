"""Synthetic tests verify mechanics, not scientific outcomes."""
import unittest
import pandas as pd
import numpy as np
from analysis import rank_panel, match_events, outcomes, summary

class AnalysisTest(unittest.TestCase):
    def test_rank_paired_ties_and_range(self):
        ps=pd.DataFrame({'drug':['a']*12,'lineage':['x']*12,'model':[str(i) for i in range(12)],
                         'auc1':[.1,.1]+list(np.linspace(.2,1,10)),'auc2':np.ones(12)})
        x=rank_panel(ps)
        self.assertAlmostEqual(x.p1.iloc[0],10.5/11)
        self.assertTrue((x.p2==.5).all())
        self.assertEqual(len(rank_panel(ps,discovery=2)),0)
        self.assertEqual(len(rank_panel(ps.iloc[:11])),0)
    def test_control_lexical_tie_and_validation_holdout(self):
        p=pd.DataFrame({'model':['m']*5,'lineage':['l']*5,'drug':['b','d','a','e','c'],
          'target':['t','q','t','t','q'],'pathway':['p','r','p','other','r'],
          'p1':[.2,.21,.8,.21,.21],'p2':[.15,.1,.8,.05,.65]})
        a,n=match_events(p)
        self.assertEqual(n,1)
        self.assertEqual(a[['anchor','same','control']].iloc[0].tolist(),['a','b','c'])
        self.assertAlmostEqual(a.d_same.iloc[0],.6)
        self.assertTrue(outcomes(a).r_same.iloc[0])
        self.assertFalse(outcomes(a).r_control.iloc[0])
        self.assertFalse(summary(a,primary=True)['estimable'])
        p['p2']=p.p2.sample(frac=1,random_state=5).to_numpy()
        b,_=match_events(p)
        pd.testing.assert_frame_equal(a.iloc[:,:8],b.iloc[:,:8])
    def test_wrong_sign_and_tie(self):
        e=pd.DataFrame({'d_same':[.7,-.7,.7],'d_control':[.7,-.7,.7],
                        'v_same':[.26,-.25,0.],'v_control':[-.7,.7,.24]})
        o=outcomes(e)
        self.assertEqual(o.r_same.tolist(),[True,True,False])
        self.assertEqual(o.r_control.tolist(),[False,False,False])
        self.assertFalse(outcomes(e,cutoff=0).r_same.iloc[2])
    def test_equal_model_weight(self):
        # One model has many events but equal model weighting is explicit.
        e=pd.DataFrame({'model':['m1']*9+['m2'],'d_same':[.5]*10,
              'd_control':[.5]*10,'v_same':[.5]*9+[0.], 'v_control':[0.]*9+[.5]})
        o=outcomes(e)
        self.assertAlmostEqual(o.groupby('model').difference.mean().mean(),0)
        self.assertAlmostEqual(o.difference.mean(),.8)
if __name__=='__main__':
    unittest.main()
