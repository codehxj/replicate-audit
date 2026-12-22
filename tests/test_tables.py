import unittest,tempfile
from pathlib import Path
import numpy as np
from replicate_audit.tables import pack,unpack
from replicate_audit import from_profiles,fit
from replicate_audit.cli import entry

class Tables(unittest.TestCase):
    def setUp(self):
        work=tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root=Path(work.name)
        self.p=self.root/'p.csv'
        self.y=self.root/'y.csv'
        self.p.write_text('drug,block,repeat,X,Y\n01,A,z,1,2\n01,A,a,5,6\n')
        self.y.write_text('drug,block,repeat,Y,X\n01,A,a,5,4\n01,A,z,3,2\n')
    def test_alignment(self):
        m=pack(self.p,self.y)
        self.assertEqual(m['drug'].tolist(),['01'])
        np.testing.assert_array_equal(m['truth'],[[[4,5],[2,3]]])
        self.assertAlmostEqual(fit(from_profiles(**m)).retention,.125)
    def test_roundtrip(self):
        folder=self.root/'pack'
        entry(['pack',str(self.p),'--out',str(folder)])
        out=self.root/'export'
        entry(['unpack',str(folder/'profiles.npz'),'--out',str(out)])
        for k,v in pack(self.p).items():
            np.testing.assert_array_equal(pack(out/'profiles.csv')[k],v)
        self.assertRaises(FileExistsError,unpack,folder/'profiles.npz',out/'profiles.csv')
    def test_reject_duplicate(self):
        self.p.write_text(self.p.read_text()+'01,A,z,1,2\n')
        self.assertRaises(ValueError,pack,self.p)
    def test_missing_repeat(self):
        self.p.write_text(self.p.read_text()+'02,A,z,1,2\n')
        self.assertRaises(ValueError,pack,self.p)
    def test_wrong_target(self):
        for old,new in [('01','99'),('Y,X','Y,Z'),('Y,X','X,X'),('5,4','5,nan')]:
            initial=self.y.read_text()
            self.y.write_text(initial.replace(old,new))
            self.assertRaises(ValueError,pack,self.p,self.y)
            self.y.write_text(initial)
