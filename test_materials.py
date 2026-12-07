import json, unittest, copy
from pathlib import Path
from validation import report
from materials import build_reference
from core import demo

class TestMaterials(unittest.TestCase):
    def load(self,key):
        return json.loads(Path(__file__).with_name(key+'_reference.json').read_text())
    def test_pvc_static(self):
        d=self.load('pvc'); r=report(d)
        self.assertEqual(r['species'][0]['formula'],'C9H16Cl4')
        self.assertEqual(r['ccl_series'][0]['initial_target_bonds'],4)
        self.assertEqual(r['ccl_series'][0]['fraction'],1)
        self.assertIsNone(r['sio_series'][0]['fraction'])
    def test_pdms_static(self):
        d=self.load('pdms'); r=report(d)
        self.assertEqual(r['species'][0]['formula'],'C10H30O3Si4')
        self.assertEqual(r['sio_series'][0]['initial_target_bonds'],6)
        self.assertEqual(r['sio_series'][0]['fraction'],1)
        self.assertEqual(r['summary'][0]['backbone_retention'],1)
    def changed(self,key,field):
        d=self.load(key); r=report(d); i,j=r[field+'_sites'][0]
        first=d['bond_orders'][0]; broken=copy.deepcopy(first); broken[i][j]=broken[j][i]=0
        d['times_ps']=[0,1,2,3]; d['bond_orders']=[first,broken,broken,first]; d.pop('coords_angstrom')
        r=report(d,.3,2); rows=r[field+'_series']; n=rows[0]['initial_target_bonds']
        self.assertEqual([x['retained_target_bonds'] for x in rows],[n,n-1,n-1,n])
        self.assertEqual(len(r['confirmed_events']),1)
        self.assertEqual(r['confirmed_events'][0]['event'],'断裂')
        self.assertEqual(r['confirmed_events'][0]['confirmed_time_ps'],2)
    def test_pvc_break_restore(self): self.changed('pvc','ccl')
    def test_pdms_break_restore(self): self.changed('pdms','sio')
    def test_absent_pairs(self):
        r=report(demo()); self.assertIsNone(r['ccl_series'][0]['fraction']); self.assertIsNone(r['sio_series'][0]['fraction'])
    def test_build_models(self):
        for key in ('pvc','pdms'):
            _,d=build_reference(key); self.assertEqual(d['formula'],self.load(key)['formula']); self.assertEqual(d['uff_status'],0)
    def test_new_http_routes(self):
        import threading, urllib.request
        from http.server import ThreadingHTTPServer
        from local_web import Handler
        with ThreadingHTTPServer(('127.0.0.1',0),Handler) as server:
            t=threading.Thread(target=server.serve_forever,daemon=True); t.start()
            base=f'http://127.0.0.1:{server.server_port}'
            try:
                for key,field,n in [('pvc','ccl_series',4),('pdms','sio_series',6)]:
                    with urllib.request.urlopen(base+'/'+key+'?test=1') as response: d=json.load(response)
                    req=urllib.request.Request(base+'/analyze',data=json.dumps(dict(data=d,cutoff=.3,confirm=2)).encode(),headers={'Content-Type':'application/json'})
                    with urllib.request.urlopen(req) as response: r=json.load(response)
                    self.assertEqual(r[field][0]['initial_target_bonds'],n)
            finally: server.shutdown();t.join()
