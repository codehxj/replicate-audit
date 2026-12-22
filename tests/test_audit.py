import unittest,tempfile,json,hashlib,itertools
from pathlib import Path
from importlib.resources import files
import numpy as np, pandas as pd
from replicate_audit import audit,assignment,block_patterns,read_csv,profile_losses,export,compact
from replicate_audit.cli import entry


def sample():
    a=[['a','x','base',1,4,4,1],['a','x','test',2,2,2,2],['b','x','base',1,4,4,1],['b','x','test',2,2,2,2]]
    return pd.DataFrame(a,columns='drug block method m11 m12 m21 m22'.split())


def score(x,**kw):
    return audit(x,candidate='test',reference='base',**kw)


class TestAudit(unittest.TestCase):
    def test_boundary(self):
        s=score(sample())['summary']
        self.assertEqual((s['same'],s['cross'],s['shift'],s['uniform']),(-1,2,3,.5))
        self.assertAlmostEqual(s['same_weight_at_tie'],2/3)
        self.assertTrue(s['global_reversal'])
    def test_planted_tie(self):
        a=sample();a.loc[a.method=='base','m11']=3
        s=score(a)['summary']
        self.assertFalse(s['reversal'])
        self.assertIsNone(s['same_weight_at_tie'])
    def test_order(self):
        a=sample()
        self.assertEqual(score(a)['summary'],score(compact(a).sample(frac=1,random_state=9))['summary'])
    def test_unequal_blocks(self):
        a=sample();b=a.iloc[:2].copy();b['block']='y';b.loc[b.method=='base',['m11','m22']]=5
        r=score(pd.concat([a,b]))
        self.assertAlmostEqual(r['summary']['same'],0)
        self.assertAlmostEqual(r['blocks'].same.sum(),0)
    def test_block_bounds(self):
        a=sample();b=a.copy();b['block']='y'
        b[['m11','m12','m21','m22']]=b[['m12','m11','m22','m21']].to_numpy()
        r=score(pd.concat([a,b]))
        self.assertFalse(r['summary']['global_reversal'])
        self.assertTrue(r['summary']['block_reversal'])
        self.assertEqual((r['patterns'].gain.min(),r['patterns'].gain.max()),(-1,2))
    def test_three(self):
        y=np.eye(3)[None,:,:]
        f=profile_losses({'base':0*y,'test':np.roll(y,-1,axis=1)*1.5},y,units=['d'],blocks=['b'],labels=list('abc'),genes=list('xyz'),target_genes=list('xyz'))
        r=score(f);s=r['summary']
        self.assertFalse(s['reversal']);self.assertTrue(s['global_reversal'])
        self.assertEqual(s['global_argmax_labels'],list('bca'))
        self.assertEqual(s['effective_draws'],0)
        self.assertIsNone(r['patterns'])
    def test_assignment(self):
        rng=np.random.default_rng(933)
        for k in range(2,7):
            m=rng.normal(size=(k,k));l,il,h,ih=assignment(m)
            x=[m[range(k),p].mean() for p in itertools.permutations(range(k))]
            np.testing.assert_allclose([l,h],[min(x),max(x)])
            np.testing.assert_allclose([l,h],[m[range(k),il].mean(),m[range(k),ih].mean()])
    def test_shape(self):
        with self.assertRaises(ValueError):assignment(np.ones((2,3)))
    def test_grid(self):
        with self.assertRaisesRegex(ValueError,'incomplete'):score(compact(sample()).iloc[1:])
    def test_method_coverage(self):
        with self.assertRaisesRegex(ValueError,'coverage'):score(sample().iloc[1:])
    def test_duplicate(self):
        with self.assertRaisesRegex(ValueError,'duplicate'):score(pd.concat([sample(),sample()]))
    def test_feature_order(self):
        y=np.ones((1,2,2))
        with self.assertRaisesRegex(ValueError,'feature'):
            profile_losses({'base':y},y,units=['a'],blocks=['x'],labels=['1','2'],genes=['u','v'],target_genes=['v','u'])
    def test_invalid_losses(self):
        for v in [-1.,np.inf,np.nan]:
            a=sample().astype({'m11':float});a.loc[0,'m11']=v
            with self.assertRaises(ValueError):score(a)
    def test_repeat_labels(self):
        a=compact(sample());a.loc[a.source=='1','source']='5'
        with self.assertRaisesRegex(ValueError,'label'):score(a)
    def test_bad_ids(self):
        for name in ['',' drug','x ',None]:
            a=sample();a.loc[0,'drug']=name
            with self.assertRaises(ValueError):score(a)
    def test_large_blocks(self):
        a=pd.concat([sample().assign(block='b'+str(i)) for i in range(17)])
        r=score(a,draws=0)
        self.assertIsNone(r['patterns']);self.assertAlmostEqual(r['summary']['block_min'],-1)
        with self.assertRaises(ValueError):block_patterns(np.zeros((17,2)))
    def test_seed_and_disabled(self):
        a=sample();a.loc[0,'m11']=20
        self.assertEqual(score(a,draws=31)['summary'],score(a,draws=31)['summary'])
        self.assertEqual(score(a,draws=0)['summary']['same_ci'],[None,None])
    def test_methods(self):
        with self.assertRaises(ValueError):audit(sample(),candidate='test',reference='test')
    def test_csv_and_files(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);a=sample();a['drug']=['001','001','NA','NA'];a['block']='</script><p>test</p>'
            a.to_csv(root/'scores.csv',index=False)
            entry(['run',str(root/'scores.csv'),'--candidate','test','--reference','base','--out',str(root/'out')])
            dest=root/'out'
            self.assertNotIn('</script><p>test', (dest/'report.html').read_text())
            info=json.loads((dest/'manifest.json').read_text())
            self.assertEqual(len(info['files']),7)
            for fn,v in info['files'].items():
                self.assertEqual(hashlib.sha256((dest/fn).read_bytes()).hexdigest(),v)
            with self.assertRaises(FileExistsError):export(score(sample()),dest)
    def test_exact_budgets(self):
        rng=np.random.default_rng(14)
        seq=[]
        for n in range(9):
            f=sample().assign(block='b'+str(n))
            f[['m11','m12','m21','m22']]=rng.uniform(size=(4,4))
            seq.append(f)
        r=score(pd.concat(seq))
        t=r['patterns'].groupby('switched').gain.agg(['min','max'])
        np.testing.assert_allclose(t,r['budgets'][['minimum','maximum']],atol=1e-14)
        for col,key in [('min_order','minimum'),('max_order','maximum')]:
            changes=r['blocks'].sort_values(col)['shift']
            np.testing.assert_allclose(r['summary']['same']+changes.cumsum(),r['budgets'][key][1:],atol=1e-14)
    def test_large_budget(self):
        r=score(pd.concat([sample().assign(block=str(i)) for i in range(60)]))
        self.assertIsNone(r['patterns'])
        self.assertEqual(r['summary']['first_opposite_count'],21)
    def test_sciplex(self):
        f=read_csv(files('replicate_audit')/'demo.csv')
        for ref,n in [('source_residual',10),('x_centered_split',0)]:
            s=audit(f,candidate='gene2vec_split',reference=ref)['summary']
            self.assertEqual(s['patterns'],512);self.assertEqual(s['candidate_patterns'],n)
            self.assertEqual(s['first_opposite_count'],8 if n else None)
            if n:self.assertAlmostEqual(s['same_weight_at_tie'],.1520228350)

if __name__=='__main__':
    unittest.main()
