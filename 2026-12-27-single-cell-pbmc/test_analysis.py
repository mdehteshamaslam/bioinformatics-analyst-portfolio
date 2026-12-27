import json
import unittest
from pathlib import Path
from html.parser import HTMLParser
import numpy as np
import pandas as pd
from scipy import sparse
from analysis import normalize,quality,keep_cells,cluster,PANELS

ROOT=Path(__file__).parent
class Tests(unittest.TestCase):
    def test_normalization_size_factors(self):
        raw=sparse.csr_matrix([[2,0,8],[0,1,4]],dtype=np.float32)
        cp, log=normalize(raw)
        np.testing.assert_allclose(cp.sum(axis=1).A.ravel(),[10000,10000],rtol=1e-6)
        np.testing.assert_allclose(log.toarray(),np.log1p(cp.toarray()))
        self.assertEqual(cp.nnz,raw.nnz)

    def test_qc_thresholds(self):
        q=pd.DataFrame({"umis":[500,499,501,600,600],"detected_genes":[200,200,199,2501,2500],
                        "mito_percent":[5,0,0,0,5.1]})
        self.assertEqual(keep_cells(q).tolist(),[True,False,False,False,False])
        self.assertEqual(keep_cells(q,3000,10).tolist(),[True,False,False,True,True])
        x=sparse.csr_matrix([[1,2],[0,4]],dtype=float)
        z=quality(x,pd.DataFrame({"symbol":["MT-X","GENE"]}))
        np.testing.assert_allclose(z.mito_percent,[100/3,0])

    def test_graph_partition_seed(self):
        rng=np.random.default_rng(42)
        z=np.vstack([rng.normal(0,.2,(40,3)),rng.normal(8,.2,(40,3))])
        labels=cluster(z,k=8)
        np.testing.assert_array_equal(labels,cluster(z,k=8))
        self.assertEqual(len(labels),80);self.assertTrue((labels>0).all())
        self.assertTrue(set(labels[:40]).isdisjoint(set(labels[40:])))

    def test_real_summary(self):
        s=json.loads((ROOT/"summary.json").read_text());c=pd.read_csv(ROOT/"cluster_summary.csv")
        self.assertEqual(s["raw_cells"],2700)
        self.assertEqual(s["excluded_cells"]+s["retained_cells"],s["raw_cells"])
        self.assertEqual(c.cells.sum(),s["retained_cells"])
        self.assertEqual(c.cluster.nunique(),s["n_clusters"])
        self.assertEqual(c.loc[c.putative_label.ne("Unresolved"),"cells"].sum(),s["annotated_cells"])
        self.assertAlmostEqual(c.percent.sum(),100,places=3)
        v=pd.read_csv(ROOT/"composition_sensitivity.csv")
        for name,g in v.groupby("variant"):
            self.assertAlmostEqual(g.percent.sum(),100,places=3)
            self.assertEqual(len(g),len(PANELS)+1)
        self.assertTrue(-1<=s["alt_neighbor_ari"]<=1)
        self.assertTrue(0<=s["relaxed_label_agreement"]<=1)
        self.assertTrue(s["relaxed_cells"]>=s["retained_cells"])
        m=pd.read_csv(ROOT/"top_cluster_markers.csv")
        self.assertTrue(m.log2_ratio.gt(0).all());self.assertTrue(m.detected_cluster.ge(.2-1e-6).all())
        self.assertTrue(m.groupby("cluster").size().le(15).all())

    def test_report_artifacts(self):
        for filename in ["overview.png","marker_evidence.png","report.html"]:
            self.assertGreater((ROOT/filename).stat().st_size,1000)
        class Parser(HTMLParser):
            def __init__(self):super().__init__();self.rows=0
            def handle_starttag(self,tag,attrs):
                if tag=="tr" and any(k=="data-cluster" for k,v in attrs):self.rows+=1
        p=Parser();p.feed((ROOT/"report.html").read_text())
        self.assertEqual(p.rows,len(pd.read_csv(ROOT/"cluster_summary.csv"))+len(pd.read_csv(ROOT/"top_cluster_markers.csv")))

if __name__=="__main__":unittest.main()
