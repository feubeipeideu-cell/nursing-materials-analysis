import unittest, json
from pathlib import Path
import numpy as np
from peu_analysis import track_ethers
class PEU(unittest.TestCase):
    def test_reference(self):
        m=json.loads(Path('peu_reference/topology.json').read_text()); n=m['atoms']; b=np.zeros((n,n))
        for i,j,v in m['bonds']: b[i,j]=b[j,i]=v
        d=dict(symbols=m['symbols'],times_ps=[0,1],bond_orders=[b.tolist(),b.tolist()]); rows,g=track_ethers(d)
        self.assertGreaterEqual(len(g),3); self.assertEqual(rows[0]['fraction'],1)
        a,o,c=g[0]; b[a,o]=b[o,a]=0; d['bond_orders'][1]=b.tolist(); self.assertEqual(track_ethers(d)[0][1]['connected_ether_sites'],len(g)-1)
    def test_ester_excluded(self):
        b=np.zeros((4,4)); b[0,1]=b[1,0]=2; b[0,2]=b[2,0]=b[2,3]=b[3,2]=1
        self.assertEqual(track_ethers(dict(symbols=['C','O','O','C'],times_ps=[0],bond_orders=[b.tolist()]))[1],[])
