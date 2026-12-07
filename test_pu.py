import unittest
from core import demo
from pu import graph_metrics,pu_model,rdf
class TestPU(unittest.TestCase):
 def test_persistence(self):
  r,e=graph_metrics(demo(),confirm=2); self.assertEqual(len(e),2); self.assertEqual(e[0]['confirmed_time_ps'],2); self.assertAlmostEqual(r[0]['total_mass_u'],r[-1]['total_mass_u'])
 def test_model(self):
  m,d=pu_model(1); self.assertIn('N',d['symbols']); self.assertEqual(len(graph_metrics(d)[0]),1)
 def test_rdf(self):
  d={'symbols':['C','O'],'times_ps':[0],'coords_angstrom':[[[0,0,0],[2,0,0]]],'cell_angstrom':[20,20,20]}; a=rdf(d); self.assertTrue(any(a['g_r'])); self.assertRaises(ValueError,rdf,d,rmax=11)
