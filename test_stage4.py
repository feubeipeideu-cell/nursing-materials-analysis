import json,threading,unittest,urllib.request,urllib.error
from http.server import ThreadingHTTPServer
from core import demo
from validation import report
from local_web import Handler
class Stage4(unittest.TestCase):
    def test_provenance(self):
        d=demo();d['synthetic']=False
        self.assertEqual(report(d)['data_status'],'用户导入，未独立验证')
    def test_digest(self): self.assertEqual(report(demo())['input_sha256'],report(demo())['input_sha256'])
    def test_bad_diagonal(self):
        d=demo();d['bond_orders'][0][0][0]=1
        with self.assertRaises(ValueError): report(d)
    def test_nan_floor(self):
        d=demo();d['storage_floor']=float('nan')
        with self.assertRaises(ValueError): report(d)
    def test_http(self):
        with ThreadingHTTPServer(('127.0.0.1',0),Handler) as server:
            thread=threading.Thread(target=server.serve_forever,daemon=True);thread.start()
            base='http://127.0.0.1:'+str(server.server_port)
            try:
                with urllib.request.urlopen(base+'/') as r: self.assertIn('V1.0',r.read().decode())
                with urllib.request.urlopen(base+'/demo') as r: d=json.load(r)
                req=urllib.request.Request(base+'/analyze',data=json.dumps(dict(data=d,cutoff=.3,confirm=2)).encode(),headers={'Content-Type':'application/json'})
                with urllib.request.urlopen(req) as r: self.assertEqual(len(json.load(r)['summary']),4)
                req=urllib.request.Request(base+'/analyze',data=b'{}',headers={'Content-Type':'application/json'})
                with self.assertRaises(urllib.error.HTTPError) as e: urllib.request.urlopen(req)
                self.assertEqual(e.exception.code,400)
            finally: server.shutdown();thread.join()
