from core import analyze,demo
import unittest
class TestCore(unittest.TestCase):
    def test_demo(self):
        r,e,s=analyze(demo()); self.assertEqual([x['components'] for x in r],[1,2,3,2]); self.assertEqual(len(e),3); self.assertEqual(r[0]['backbone_retention'],1); self.assertAlmostEqual(r[2]['backbone_retention'],5/7)
    def test_invalid(self):
        d=demo(); d['times_ps']=[0,0,2,3]
        with self.assertRaises(ValueError): analyze(d)
    def test_unannotated(self):
        d=demo(); del d['backbone_bonds']; self.assertIsNone(analyze(d)[0][0]['backbone_retention'])
if __name__=='__main__': unittest.main()
