"""Small artificial fixtures exercise code paths only, not the study data."""
import unittest
import duckdb
from analysis import benchmark, class_sql, bootstrap, summarize
class BenchmarkTests(unittest.TestCase):
    def setUp(self):
        self.c=duckdb.connect()
        for t in ('s','t'):
            self.c.execute(f'CREATE TABLE {t}(chr INT,pos INT,vid BIGINT,aid BIGINT,ref VARCHAR,alt VARCHAR,rs BIGINT,cls VARCHAR,highreview BOOL,kind VARCHAR)')
        s=[(1,1,1,11,'A','C',100,'B',True,'SNV'),(1,1,2,12,'A','G',100,'P',True,'SNV'),
          (2,2,3,13,'A','T',200,'U',False,'SNV'),(2,3,4,14,'A','G',None,'B',False,'SNV'),
          (3,4,5,15,'G','A',300,'P',True,'SNV'),(3,5,7,17,'A','C',400,'B',False,'SNV')]
        t=[(1,11,1,11,'A','C',100,'B',True,'SNV'),(1,11,2,12,'A','G',100,'P',True,'SNV'),
          (2,12,3,13,'G','A',200,'U',False,'SNV'),(2,13,4,14,'A','G',None,'B',False,'SNV'),
          (3,14,5,15,'G','A',301,'P',True,'SNV'),(3,14,6,16,'G','C',300,'B',True,'SNV'),
          (3,15,7,17,'A','C',400,'B',False,'SNV'),(3,15,8,18,'A','G',400,'O',False,'SNV')]
        for tab,rows in [('s',s),('t',t)]:
            self.c.executemany(f'INSERT INTO {tab} VALUES (?,?,?,?,?,?,?,?,?,?)',rows)
        self.r=benchmark(self.c,'s','t',True).set_index('vid')
    def tearDown(self): self.c.close()
    def test_many_to_many_wrong_and_discordant(self):
        self.assertEqual(self.r.loc[1,'naive_rs_correct'],1)
        self.assertEqual(self.r.loc[1,'naive_rs_discordant'],1)
        self.assertEqual(self.r.loc[1,'naive_rs_opposite'],1)
        self.assertEqual(self.r.loc[1,'unique_rs_returned'],0)
        self.assertEqual(self.r.loc[1,'unique_rs_alleles_correct'],1)
        self.assertEqual(self.r.loc[1,'unique_rs_alleles_discordant'],0)
    def test_missing_not_equal(self):
        for m in ('naive_rs','unique_rs','unique_rs_alleles'):
            self.assertEqual(self.r.loc[4,f'{m}_returned'],0)
    def test_literal_guard_can_lose_true_match(self):
        self.assertEqual(self.r.loc[3,'unique_rs_correct'],1)
        self.assertTrue(self.r.loc[3,'unique_rs_alleles_abstain'])
    def test_wrong_unique_rs(self):
        self.assertEqual(self.r.loc[5,'unique_rs_wrong'],1)
        self.assertEqual(self.r.loc[5,'unique_rs_discordant'],1)
        self.assertEqual(self.r.loc[5,'unique_rs_alleles_returned'],0)
    def test_unknown_not_counted_as_disagreement(self):
        self.assertEqual(self.r.loc[7,'naive_rs_wrong'],1)
        self.assertEqual(self.r.loc[7,'naive_rs_unknown_alt'],1)
        self.assertEqual(self.r.loc[7,'naive_rs_discordant'],0)
    def test_category_mapping(self):
        values=['Benign/Likely_benign','Pathogenic|Likely_pathogenic','Uncertain_significance',
                'Benign|Pathogenic','Conflicting_classifications_of_pathogenicity','Pathogenic,_low_penetrance','']
        result=self.c.execute(f'SELECT {class_sql()} FROM unnest(?) t(sig)',[values]).fetchall()
        self.assertEqual([x[0] for x in result],['B','P','U','O','O','O','O'])
    def test_group_aggregation_and_reproducibility(self):
        g=benchmark(self.c,'s','t')
        m={x['method']:x for x in summarize(g)}
        self.assertEqual(m['naive_rs']['n'],6)
        self.assertEqual(m['naive_rs']['discordant'],3)
        self.assertEqual(m['unique_rs_alleles']['discordant'],0)
        self.assertEqual(bootstrap(g),bootstrap(g))
if __name__=='__main__':
    unittest.main()
