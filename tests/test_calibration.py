import unittest, tempfile, itertools
from pathlib import Path
import numpy as np
from replicate_audit import Calibration, from_profiles, fit, evaluate, read_moments, minimax, shrink
from importlib.resources import files
from replicate_audit.cli import entry

def data(k=3,constant=False):
    rng=np.random.default_rng(k)
    p=rng.normal(size=(6,k,7))
    if constant:p[:]=0
    y=p*.77+rng.normal(size=p.shape)
    return from_profiles(p,y,drug=['1','2','3','1','2','3'],block=['a']*3+['b']*3,
                         labels=range(k),genes=range(7),target_genes=range(7)),p,y

class TestCalibration(unittest.TestCase):
    def test_bounds(self):
        for k in range(2,5):
            ds,p,y=data(k)
            orders=list(itertools.permutations(range(k)))
            for budget in (0,1,2):
                m=fit(ds,budget=budget)
                vals=[]
                out=m.transform(p,labels=range(k),genes=range(7))
                for i,j in itertools.product(orders,repeat=2):
                    if int(i!=orders[0])+int(j!=orders[0])>budget:continue
                    target=np.concatenate((y[:3,i,:],y[3:,j,:]))
                    vals.append(np.mean((out-target)**2))
                np.testing.assert_allclose([min(vals),max(vals)],[m.metrics()['best_mse'],m.metrics()['worst_mse']])
    def test_spread(self):
        d,p,y=data()
        f=fit(d)
        out=f.transform(p,labels=range(3),genes=range(7))
        np.testing.assert_allclose(out.mean(1),p.mean(1),atol=1e-12)
        np.testing.assert_allclose(out.var(1),p.var(1)*f.retention**2,atol=1e-12)
    def test_fixed(self):
        d,p,y=data(2,True);m=fit(d)
        self.assertEqual(m.retention,0)
        self.assertEqual(m.metrics()['max_regret'],0)
    def test_loss_only(self):
        with self.assertRaisesRegex(ValueError,'pred_spread'):read_moments(files('replicate_audit')/'demo.csv','source_residual')
    def test_analytic(self):
        self.assertAlmostEqual(minimax(1,-1,1),.125)
        self.assertAlmostEqual(minimax(1,-4,4),.375)
        self.assertAlmostEqual(minimax(1,1,1),.5)
        self.assertAlmostEqual(minimax(1,3,4),1.)
        self.assertAlmostEqual(minimax(1,-4,-1),0.)
        self.assertAlmostEqual(minimax(1,1,3),.875)
        self.assertRaises(ValueError,minimax,1,3,2)
    def test_metadata(self):
        d,p,y=data()
        f=fit(d)
        self.assertRaises(ValueError,f.transform,p,labels=range(3),genes=reversed(range(7)))
        self.assertRaises(ValueError,fit,d,scope={'a':'T'})
        self.assertRaises(ValueError,fit,d,budget=3)
        self.assertRaises(ValueError,shrink,p,-.03)
        self.assertRaises(ValueError,shrink,p[:,0],.5)
    def test_disjoint(self):
        d,p,y=data()
        f=fit(d.subset(['1','2']))
        self.assertRaises(ValueError,evaluate,f,d)
        r=evaluate(f,d.subset(['3']))
        self.assertEqual(f.retention,r['calibrated']['retention'])
    def test_linked(self):
        d,p,y=data()
        a=fit(d,scope={'a':'X','b':'X'});b=fit(d,scope='global')
        self.assertEqual(a.retention,b.retention)
        self.assertLessEqual(fit(d).low,a.low+1.e-13)
        self.assertAlmostEqual(fit(d,budget=0).retention,b.metrics()['aligned_weight'])
    def test_cli(self):
        with tempfile.TemporaryDirectory() as td:
            d=Path(td)
            entry(['calibrate-demo','--out',td+'/fit'])
            m=Calibration.load(d/'fit/fit.json')
            self.assertAlmostEqual(m.retention,.21357157226473)
            self.assertTrue((d/'fit/report.html').exists())
            self.assertRaises(FileExistsError,m.save,d/'fit/fit.json')
    def test_identical(self):
        d,p,y=data()
        np.testing.assert_array_equal(p,shrink(p,1))
        np.testing.assert_allclose(shrink(p,0),np.broadcast_to(p.mean(1,keepdims=True),p.shape))
    def test_units(self):
        from replicate_audit import Moments
        self.assertRaises(ValueError,Moments,['a'],['b'],['0','1'],np.ones((1,2,2)),np.array([2.]),'m')
    def test_solver(self):
        rng=np.random.default_rng(123)
        for _ in range(100):
            a=rng.uniform(.1,2.)
            lo,hi=sorted(rng.uniform(-2,5,2))
            w=minimax(a,lo,hi)
            x=np.r_[np.linspace(0,1,1001),w]
            def gap(b):
                z=np.clip(b/(2*a),0,1)
                return a*x*x-b*x-(a*z*z-b*z)
            g=np.maximum(gap(lo),gap(hi))
            self.assertLessEqual(g[-1],g.min()+1.e-10)
