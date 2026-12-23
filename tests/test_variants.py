import sys, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
import pandas as pd
from variants import bh,validate,frequency,analyze
class VariantTests(unittest.TestCase):
    def setUp(self):
        self.g=pd.DataFrame({'sample_id':['s1','s2','s3','s4'],'v':[0,1,2,np.nan]})
        self.m=pd.DataFrame({'sample_id':['s1','s2','s3','s4'],'group':['A','A','B','B']})
        self.a=pd.DataFrame({'variant_id':['v'],'gene':['g'],'annotation':['example']})
    def test_frequency(self):
        f=frequency(pd.Series([0,1,2,np.nan])); self.assertEqual(f['called'],3); self.assertEqual(f['alt_alleles'],3); self.assertEqual(f['alt_frequency'],.5)
    def test_all_missing(self):
        self.assertTrue(np.isnan(frequency(pd.Series([np.nan]))['alt_frequency']))
    def test_duplicate(self):
        self.g.loc[1,'sample_id']='s1'
        with self.assertRaises(ValueError): validate(self.g,self.m,self.a)
    def test_mismatch(self):
        with self.assertRaises(ValueError): validate(self.g,self.m.iloc[:-1],self.a)
    def test_annotations(self):
        self.a['variant_id']='x'
        with self.assertRaises(ValueError): validate(self.g,self.m,self.a)
    def test_dosage(self):
        for val in [-1,1.5,3,np.inf]:
            self.g.loc[0,'v']=val
            with self.assertRaises(ValueError): validate(self.g,self.m,self.a)
    def test_reorder(self):
        g,m,a=validate(self.g,self.m.iloc[::-1],self.a); self.assertEqual(list(g.index),list(m.index))
    def test_call_rate(self):
        q,f,r=analyze(*validate(self.g,self.m,self.a),min_called=1)
        self.assertFalse(q.passed.iloc[0]); self.assertEqual(len(r),0)
    def test_carrier_table(self):
        q,f,r=analyze(*validate(self.g,self.m,self.a),min_call_rate=.5,min_called=1)
        self.assertEqual(list(r.iloc[0][['carriers_A','noncarriers_A','carriers_B','noncarriers_B']]),[1,1,1,0])
    def test_maf(self):
        self.g['v']=0
        q,f,r=analyze(*validate(self.g,self.m,self.a),min_called=1); self.assertEqual(len(r),0)
    def test_bh(self):
        np.testing.assert_allclose(bh([.01,.04,.03]),[.03,.04,.04])
    def test_bad_p(self):
        with self.assertRaises(ValueError): bh([1.1])
    def test_group_minimum(self):
        q,f,r=analyze(*validate(self.g,self.m,self.a),min_call_rate=.5,min_called=2); self.assertEqual(len(r),0)
if __name__=='__main__': unittest.main()
