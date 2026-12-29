import unittest
import numpy as np
from drift import FS, circuit, detect, match, scene, train

class Checks(unittest.TestCase):
    def test_invalid_rate(self):
        for fs in (0,-1,np.nan,np.inf):
            with self.assertRaises(ValueError):
                circuit([1.],[10000.],fs)

    def test_duplicates(self):
        self.assertEqual(match([.1,.1],[.101]),[.1-.101])
        self.assertEqual(match([.1,.102],[.099,.101]),[.1-.099,.102-.101])
        self.assertEqual(match([.1],[]),[])
        self.assertEqual(match([.1],[.0989]),[])

    def test_ties(self):
        x=np.zeros(200)
        x[[2,3,12,40,120]]=-1
        self.assertEqual(detect(x,1),[2/FS,40/FS,120/FS])

    def test_causal(self):
        x=np.random.default_rng(42).normal(size=50000)
        y=x.copy()
        y[10501:]*=1e4
        for adapt in [False,True]:
            def prefix(z):
                return [p for p in detect(z,3,adapt) if p<10500/FS]
            self.assertTrue(prefix(x))
            self.assertEqual(prefix(x),prefix(y))

    def test_step(self):
        # ≤ 2e-13 relative to plateau voltage for the exact ZOH update
        n=2000
        r=500000
        k=1/(1+r/1e7)
        expected=k*(1-np.exp(-np.arange(1,n+1)/(FS*r*k*1e-9)))
        np.testing.assert_allclose(circuit(np.ones(n),np.full(n,r)),expected,atol=2e-13,rtol=0)

    def test_rate(self):
        t=train('step')[1]
        self.assertEqual([sum((t>=i)&(t<i+1)) for i in range(5)],[20,20,40,40,0])

    def test_repeat(self):
        np.testing.assert_array_equal(scene('up',120),scene('up',120))

    def test_bad(self):
        for r in ([0],[-1],[np.inf],[1,2]):
            with self.assertRaises(ValueError):
                circuit([1],r)

    def test_spectrum(self):
        from exchange import check_rc
        self.assertLess(check_rc(),1e-6)

    def test_wrong_units(self):
        from exchange import read
        from pathlib import Path
        with self.assertRaises(ValueError):
            read(Path('source/waveform.csv'),dict(time_s='ms',extracellular_v='V'))

    def test_quiet(self):
        from drift import score
        self.assertEqual(score([.2],[],1),[0,1,0,1,'',1])

    def test_static_control(self):
        from drift import score
        self.assertEqual(score([.1,.2,.3],[.1,.3,.4],1),[2,1,1,1,2/3,1])
