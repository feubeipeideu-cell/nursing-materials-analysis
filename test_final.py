import unittest,json,threading,urllib.request
from http.server import ThreadingHTTPServer
from local_web import Handler
from validation import report
from core import demo
from pathlib import Path
class FinalTests(unittest.TestCase):
    def test_query_route(self):
        with ThreadingHTTPServer(('127.0.0.1',0),Handler) as server:
            t=threading.Thread(target=server.serve_forever,daemon=True);t.start()
            try:
                base='http://127.0.0.1:'+str(server.server_port)
                with urllib.request.urlopen(base+'/?utm_source=chatgpt.com') as r: self.assertIn('V1.0',r.read().decode())
                with urllib.request.urlopen(base+'/demo?x=1') as r: self.assertEqual(len(json.load(r)['times_ps']),4)
            finally: server.shutdown();t.join()
    def test_invalid_threshold(self):
        with self.assertRaisesRegex(ValueError,'大于0'): report(demo(),-1)
    def test_invalid_confirm(self):
        for c in [True,0,101,1.5]:
            with self.assertRaises(ValueError): report(demo(),.3,c)
    def test_static_limits(self):
        r=report(json.loads(Path('peu_trajectory.json').read_text()))
        self.assertIsNone(r['summary'][0]['backbone_retention']);self.assertTrue(any('单帧' in s for s in r['warnings']));self.assertTrue(any('主链拓扑' in s for s in r['warnings']))
    def test_user_report_parameters(self):
        r=report(demo(),.5,3);self.assertEqual(r['confirmed_events'],[]);self.assertEqual(len(r['raw_events']),3)
