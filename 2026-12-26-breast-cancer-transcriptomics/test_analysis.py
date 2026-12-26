"""Fast unit tests plus tests on generated aggregate artifacts."""
import json
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from analysis import compare

class TestAnalysis(unittest.TestCase):
    def test_welch_matches_scipy_and_constant_removed(self):
        ids = pd.Index(["1","2","3"])
        genes = pd.DataFrame([[5,6,7,1,2,3],[3,4,3,5,7,6],[1,1,1,1,1,1]],index=ids)
        labels = pd.Series(["Tumor"]*3+["Normal"]*3)
        counts = pd.Series([1,1,1],index=ids)
        symbols = pd.Series(["A","B","C"],index=ids)
        result=compare(genes,labels,counts,symbols).set_index("gene_id")
        self.assertEqual(len(result),2)
        p=stats.ttest_ind([5,6,7],[1,2,3],equal_var=False).pvalue
        self.assertAlmostEqual(result.loc["1","p_value"],p)
        self.assertAlmostEqual(result.loc["1","log2_fold_change"],4)
        self.assertAlmostEqual(result.loc["1","min_abs_loo_log2fc"],3.5)
        self.assertGreaterEqual(result.loc["1","bh_q"],result.loc["1","p_value"])
        self.assertLess(result.loc["2","log2_fold_change"],0)

    def test_generated_artifacts_and_counts(self):
        root=Path(__file__).parent
        q=json.loads((root/"summary.json").read_text())
        d=pd.read_csv(root/"differential_expression.csv")
        self.assertEqual(q["samples"],121)
        self.assertEqual(q["group_counts"],{"Tumor":104,"Normal":17})
        self.assertEqual(len(d),q["tested_genes"])
        self.assertEqual(d.gene_id.nunique(),len(d))
        self.assertTrue(d.bh_q.is_monotonic_increasing)
        self.assertTrue(d.bh_q.between(0,1).all())
        hits=(d.bh_q<=.05)&(d.log2_fold_change.abs()>=1)
        self.assertEqual(int(hits.sum()),q["screened"])
        self.assertEqual(q["higher"]+q["lower"],q["screened"])
        self.assertTrue((root/"analysis_overview.png").stat().st_size>1000)
        self.assertIn("Explore the top 200", (root/"report.html").read_text())

if __name__=="__main__":
    unittest.main()
