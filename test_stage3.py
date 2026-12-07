import unittest,numpy as np
from ams_import import decode_bonds,convert
from specialty import track
class Reader:
    def __contains__(self,k): return False
    def read(self,s,k):
        if k=='nEntries': return 2
        if k.startswith('Bonds.Index'): return [1,2,2]
        if k.startswith('Bonds.Atoms'): return 2
        if k.startswith('Bonds.Orders'): return 1. if '(1)' in k else .1
        if k.startswith('Coords'): return [0,0,0,2,0,0]
        raise KeyError(k)
class Stage3(unittest.TestCase):
    def test_decode(self): self.assertEqual(decode_bonds([1,2,2],2,1.,2)[1,0],1)
    def test_bad_index(self):
        with self.assertRaises(ValueError): decode_bonds([0,1,1],2,1.,2)
    def test_convert(self):
        d=convert(Reader(),[0.,1.],['C','O'],source='mock',storage_floor=.1)
        self.assertAlmostEqual(d['coords_angstrom'][0][1][0],1.058354421806); self.assertEqual(d['bond_orders'][1][0][1],.1)
    def test_motif(self):
        b=np.zeros((3,5,5));
        for i,j,v in [(0,1,2),(0,2,1),(0,3,1),(2,4,1)]: b[:,i,j]=b[:,j,i]=v
        b[1:,0,3]=b[1:,3,0]=0
        d=dict(symbols=['C','O','O','N','C'],times_ps=[0,1,2],bond_orders=b.tolist())
        r,e,m=track(d); self.assertEqual(len(m),1); self.assertEqual(r[-1]['connected_fraction'],0); self.assertEqual(e[0]['urethane_role'],'nitrogen')
    def test_floor(self):
        with self.assertRaises(ValueError): track({'storage_floor':.4})
