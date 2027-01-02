"""Unit tests and independent frozen-panel endpoint audit."""
import json, unittest
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from analysis import bh, ranks, select_panel, exact_perm, contrast, pairs_discovery, pairs_validation, read_geo

ROOT=Path(__file__).resolve().parent
class TestMethods(unittest.TestCase):
    def test_bh(self):
        np.testing.assert_allclose(bh([.04,.001,.03,.2]),[.0533333333,.004,.0533333333,.2])
    def test_ranks_ties(self):
        df=pd.DataFrame({'a':[1,1,3,4],'b':[4,3,2,1]})
        r=ranks(df)
        np.testing.assert_allclose(r.a,[-1/3,-1/3,1/6,.5])
        np.testing.assert_allclose(r.mean(),0,atol=1e-15)
    def test_primary_welch(self):
        x=np.array([1,3,4,5,9]);y=np.array([2,3,5,6,9])
        d=contrast(x,y); ax=x.var(ddof=1)/len(x);by=y.var(ddof=1)/len(y)
        se=(ax+by)**.5; df=(ax+by)**2/(ax**2/(len(x)-1)+by**2/(len(y)-1))
        half=stats.t.ppf(.975,df)*se
        self.assertAlmostEqual(d['ci_high'],x.mean()-y.mean()+half)
        self.assertAlmostEqual(d['p'],2*stats.t.sf(abs((x.mean()-y.mean())/se),df))
    def test_permutation(self):
        p,n=exact_perm(np.array([3.,4.]),np.array([1.,2.]))
        self.assertEqual(n,6); self.assertAlmostEqual(p,1/3)
    def test_disjoint_global_union(self):
        genes=[str(i) for i in range(80)]
        # Two partly overlapping pathways: A drivers also occur in B.
        x=pd.DataFrame(np.tile(np.linspace(.5,-.10,80)[:,None],(1,6))+np.arange(6)*.002,index=genes)
        paths={'A':('A',set(genes[:40])), 'B':('B',set(genes[28:68]))}
        panel,allp,union,_=select_panel(x,paths,jaccard=.25)
        self.assertEqual(len(panel),2)
        for p in panel: self.assertFalse(p['reserve']&union)
        self.assertTrue(set(allp[0]['drivers'])<=union)
    def test_saved_panel(self):
        p=pd.read_csv(ROOT/'frozen_panel.csv'); p=p[p.retained]
        full=pd.read_csv(ROOT/'frozen_panel.csv')
        drivers=set().union(*(set(z.split(';')) for z in full.driver_genes))
        reserve=set().union(*(set(z.split(';')) for z in p.reserve_genes))
        actual=json.loads((ROOT/'primary.json').read_text())
        self.assertFalse(drivers&reserve)
        self.assertEqual((len(drivers),len(reserve)),(actual['n_driver_union'],actual['n_reserve_union']))
        self.assertEqual(len(p),actual['n_retained'])
        self.assertTrue((p.n_reserve>=10).all())
    def test_group_means_audit(self):
        g=pd.read_csv(ROOT/'group_means.csv').query("panel=='reserve'").set_index('group')
        a,b=g.loc['S'],g.loc['C']; d=json.loads((ROOT/'primary.json').read_text())
        # Independent formula based on aggregate group summary, no analysis function.
        ax=a.sd**2/a.n; by=b.sd**2/b.n; delta=a['mean']-b['mean']
        df=(ax+by)**2/(ax**2/(a.n-1)+by**2/(b.n-1))
        half=stats.t.ppf(.975,df)*np.sqrt(ax+by)
        self.assertAlmostEqual(delta,d['difference'],places=13)
        self.assertAlmostEqual(delta-half,d['ci_low'],places=13)
        self.assertAlmostEqual(delta+half,d['ci_high'],places=13)
        self.assertAlmostEqual(2*stats.t.sf(abs(delta/np.sqrt(ax+by)),df),d['p'],places=13)
if __name__=='__main__':unittest.main(verbosity=2)
